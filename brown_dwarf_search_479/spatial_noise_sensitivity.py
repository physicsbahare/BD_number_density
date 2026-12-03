"""Independent spatial expansion and aperture-level source variance stress test.

512 positions by default: original 128 + 384 disjoint uniform common centers.
No full mosaics, no survey downloads. New stamp caches keyed by file and xy.
First 128 baseline response decisions must reproduce the saved metallicity grid.
Added variance inferred from 49 real-source contrasts is a sensitivity only:
fixed detection/quality/aperture, no calibrated electron gain or source PSF noise.
"""
import argparse, hashlib, json, os, warnings
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy import ndimage
from astropy.io import fits
from astropy import units as u
from dust_extinction.parameter_averages import G23
import injection_pilot as ip
from metallicity_grid import aperture_response,make_weights,TEFF_DENSITY_2024
from bds_selection import measured_selection
from depth_pilot_fast import clean_json

MAPS=[b+'_'+t for b in ip.BANDS for t in ('SCI','ERR')]+['WHT','BKG']
SCENARIOS=['baseline','median_variance_uncorrected_fluctuation','p84_variance_corrected_fluctuation']
SEED=20261203481

def write_json(path,obj):
    tmp=path.with_suffix('.tmp')
    with tmp.open('w') as f:json.dump(clean_json(obj),f,indent=2,allow_nan=False,default=str)
    os.replace(tmp,path)

def atomic_npz(path,**kwargs):
    tmp=path.with_suffix('.tmp')
    with tmp.open('wb') as f:np.savez_compressed(f,**kwargs)
    os.replace(tmp,path)

def map_path(zk,name):
    if name=='WHT':return zk/'F444W_psf_matched_F444W_WHT_v13.fits',0
    if name=='BKG':return zk/'F444W_psf_matched_F444W_SCI_v13_bkgsub.fits',0
    b,t=name.split('_')
    return zk/f'{b}_psf_matched_F444W_{t}_v13.fits',int(b=='F444W' and t=='SCI')

def read_stamps(path,ext,xy,cache):
    st=path.stat()
    key=hashlib.sha256(xy.tobytes()+repr((str(path),st.st_size,st.st_mtime_ns,ext)).encode()).hexdigest()
    if cache.exists():
        with np.load(cache,allow_pickle=False) as z:
            if str(z['key'].item())!=key:raise ValueError('stale stamp cache '+str(cache))
            return z['stamps']
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        with fits.open(path,memmap=True,lazy_load_hdus=True) as h:
            z=h[ext];hdr=z.header;offset=int(z.fileinfo()['datLoc'])
            ny,nx=int(hdr['NAXIS2']),int(hdr['NAXIS1'])
            if (ny,nx)!=ip.SHAPE or hdr['BITPIX']!=-32 or hdr.get('BSCALE',1)!=1 or hdr.get('BZERO',0)!=0:raise ValueError('unsupported FITS layout')
    if st.st_size<offset+4*ny*nx:raise IOError('truncated FITS scientific payload')
    arr=np.full((len(xy),201,201),np.nan,np.float32)
    print('READ NEW STAMPS',path.name,flush=True)
    fd=os.open(path,os.O_RDONLY)
    try:
        if hasattr(os,'posix_fadvise'):
            try:os.posix_fadvise(fd,0,0,os.POSIX_FADV_RANDOM)
            except OSError:pass
        order=np.argsort(xy[:,1],kind='stable')
        for j,i in enumerate(order):
            x,y=map(int,xy[i])
            x0=max(0,x-100);x1=min(nx,x+101)
            y0=max(0,y-100);y1=min(ny,y+101)
            for v in range(y0,y1):
                raw=os.pread(fd,4*(x1-x0),offset+4*(v*nx+x0))
                if len(raw)!=4*(x1-x0):raise IOError('short stamp row')
                arr[i,v-y+100,x0-x+100:x1-x+100]=np.frombuffer(raw,dtype='>f4')
            if (j+1)%32==0 or j+1==len(xy):print(path.name,j+1,'/',len(xy),flush=True)
    finally:os.close(fd)
    atomic_npz(cache,key=key,stamps=arr)
    return arr

def expand_bank(a,old):
    p=json.loads((a.pilot/'depth_pilot.json').read_text())
    N=p['sampled_coverage']['n_points']
    x,y,coords,ebv=ip.reconstruct_centers(a.zk,a.pilot,N)
    oi=old['indices']
    if not np.array_equal(np.column_stack([x[oi],y[oi]]),old['xy']):raise ValueError('original center RNG replay failed')
    center={}
    for name in MAPS[:-1]:
        with np.load(a.pilot/'map_cache'/f'{name}.npz',allow_pickle=False) as z:center[name]=z['center']
        if not np.array_equal(center[name][oi],old[name][:,100,100],equal_nan=True):raise ValueError('original bank center mismatch '+name)
    common=np.isfinite(center['WHT'])&(center['WHT']>0)
    for b in ip.BANDS:common&=np.isfinite(center[b+'_SCI'])&np.isfinite(center[b+'_ERR'])&(center[b+'_ERR']>0)
    if common.sum()!=p['sampled_coverage']['fourband_intersection']['n']:raise ValueError('coverage count mismatch')
    common[oi]=False
    rng=np.random.default_rng(SEED)
    ix=rng.choice(np.flatnonzero(common),a.new_positions,replace=False)
    xy=np.column_stack([x[ix],y[ix]])
    if len(np.unique(np.vstack([old['xy'],xy]),axis=0))!=len(oi)+len(ix):raise ValueError('duplicate center; no resampling done')
    dist,nearest=cKDTree(coords).query(xy,k=1)
    E=ebv[nearest];del coords,ebv
    if not np.isfinite(E).all():raise ValueError('EBV unavailable')
    ext=G23(Rv=3.1);dered=np.column_stack([1/ext.extinguish(w*u.AA,Ebv=E) for w in ip.WAVE])
    cache=a.out/'new_stamp_cache';cache.mkdir(exist_ok=True)
    new={}
    for name in MAPS:
        path,hdu=map_path(a.zk,name)
        z=read_stamps(path,hdu,xy,cache/f'{name}.npz')
        if name in center and not np.array_equal(z[:,100,100],center[name][ix],equal_nan=True):raise ValueError('new bank center mismatch '+name)
        new[name]=z
    return np.vstack([old['xy'],xy]),np.vstack([old['dered'],dered]),{k:np.concatenate([old[k],new[k]],axis=0) for k in MAPS},np.concatenate([oi,ix]),p

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['bank','pilot','metal','audit','zk','out']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--new-positions',type=int,default=384)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    if (a.out/'spatial_noise_sensitivity.json').exists():raise FileExistsError('completed output already exists')
    if a.new_positions<=0:raise ValueError('positive independent expansion required')
    with np.load(a.bank,allow_pickle=False) as z:old={k:z[k] for k in z.files}
    with np.load(a.metal/'metallicity_vectors.npz',allow_pickle=False) as z:met={k:z[k] for k in z.files}
    mj=json.loads((a.metal/'metallicity_sensitivity.json').read_text())
    if not np.array_equal(met['xy'],old['xy']):raise ValueError('old positions mismatch')
    n0=len(old['xy']);grid=met['magnitudes'];reach=met['d25'];ib=met['model_bin'];groups=met['metallicity_group']
    if n0!=128 or met['passed'].shape!=(n0,19820,len(grid)):raise ValueError('unexpected original grid')
    with np.load(a.audit/'variance_contrast.npz',allow_pickle=False) as z:var=z['records']
    if var.shape!=(49,15):raise ValueError('unexpected real-source contrast input')
    flux=var[:,2:6];v=(var[:,6:10]-var[:,10:14])/flux
    if not np.isfinite(v).all() or not (flux>0).all():raise ValueError('invalid contrast samples')
    alpha=np.maximum(np.percentile(v,[50,84],axis=0),0)
    with np.load(a.audit/'bright_star_mask.npz',allow_pickle=False) as z:
        star=z['mask'];sx=int(z['x0']);sy=int(z['y0'])
    if star.shape!=(3000,3000):raise ValueError('unexpected bright-star mask')
    xy,dered,bank,indices,pilot=expand_bank(a,old)
    n=len(xy);M=len(grid);B=len(reach)
    area=pilot['sampled_coverage']['fourband_intersection']['area_deg2']
    # Uniform full common-center sample: masked detection response contributes
    # zero where appropriate. Do not also subtract star-mask area.
    rho0=np.array([TEFF_DENSITY_2024[(300+k*150,450+k*150)][0] for k in range(13)])
    rhoerr=np.array([TEFF_DENSITY_2024[(300+k*150,450+k*150)][1] or 0 for k in range(13)])
    ratio=(reach/reach[:,3,None])**2
    W={}
    for lim in (27.,27.5):
        w=np.empty((B,M))
        for g in range(3):
            s=groups==g;bins=ib[s];rho=rho0[bins]/np.bincount(bins,minlength=13)[bins]
            w[s]=make_weights(reach[s,3],rho,grid,area,lim)[:,:,g]
        W[str(lim)]=w
    ps,ee=ip.ee_model(a.zk)
    ip.sep.set_extract_pixstack(50000000)
    if hasattr(ip.sep,'set_sub_object_limit'):ip.sep.set_sub_object_limit(10000)
    rng=np.random.default_rng(ip.SEED+1)
    noise_rng=np.random.default_rng(SEED+1)
    pos=np.zeros((n,2,4,13,3)) # limit, baseline/noise two variants/8-draw diagnostic
    baseline=np.zeros((n,B,M),bool);near0=np.zeros(n,bool)
    mismatch=0;masked_centers=0;unsupported=0;unmatched=np.zeros(M,int)
    # 8 independent Gaussian draws and antithetic pairs, shared over all
    # models at one position/magnitude. First 4 pairs convergence diagnostic.
    for i,(X,Y) in enumerate(xy):
        sci=np.array([bank[b+'_SCI'][i] for b in ip.BANDS]);err=np.array([bank[b+'_ERR'][i] for b in ip.BANDS])
        wht=bank['WHT'][i];bkg=bank['BKG'][i]
        if not np.isfinite(wht[100,100]+bkg[100,100]) or wht[100,100]<=0:
            unsupported+=1
            if i<n0:raise ValueError('old support changed')
            continue
        dx,dy=rng.uniform(-.5,.5,2);x0=100+dx;y0=100+dy
        model=ndimage.shift(ps,(dy,dx),order=3,mode='constant',cval=0.,prefilter=True)
        yy,xx=np.mgrid[Y-100:Y+101,X-100:X+101]
        ins=(xx>=sx)&(xx<sx+3000)&(yy>=sy)&(yy<sy+3000)
        sm=np.zeros((201,201),bool);sm[ins]=star[yy[ins]-sy,xx[ins]-sx]
        masked_centers+=int(sm[100,100])
        avg,var,sn,mask=ip.det_image(bkg,wht);sn[sm]=0
        base,_=ip.extract(sn);near0[i]=ip.near(base,x0,y0) is not None
        for mi,m in enumerate(grid):
            f444=10**((31.4-m)/2.5);truth=f444*ratio
            injected=np.where(np.isfinite(wht)&(wht>0),bkg+model*f444/(ip.FAC*dered[i,3]),bkg)
            avg,var,sn,mask=ip.det_image(injected,wht);sn[sm]=0
            obj,seg=ip.extract(sn);jj=ip.near(obj,x0,y0)
            if jj is None:
                unmatched[mi]+=1
                if i<n0:mismatch+=int(met['passed'][i,:,mi].sum())
                continue
            x,y,df,de,cor,blend,iso,low,artifact=ip.det_phot(obj,seg,jj,avg,var,mask,ee)
            f,e=ip.aperture_all(sci,err,model,truth[-1]/(ip.FAC*dered[i]),x,y,dered[i])
            with np.errstate(divide='ignore',invalid='ignore'):
                bp=bool(np.isfinite(f[2,3]) and f[2,3]>10**((31.4-26)/2.5) and 0<f[2,3]/f[0,3]<1.14)
            quality=not(low or artifact or bp);ap=0
            for h,d in enumerate(ip.DIAM):
                if quality and 2*np.sqrt(iso/np.pi)/(1.2 if blend[h] else 1)>d:ap=h
            f0,slope,e0=aperture_response(sci,err,model,x,y,dered[i])
            measured=f0[ap]+truth*slope[ap];measured[:,3]=f[ap,3]
            error=e0[ap].copy();error[3]=e[ap,3]
            C=cor[ap];R=ip.CORR[ap]
            q=np.full(B,quality,bool)
            good=measured_selection(measured*C,error[None,:]*np.ones_like(measured)*C*R,q)
            baseline[i,:,mi]=good
            if i<n0:mismatch+=int(np.count_nonzero(good!=met['passed'][i,:,mi]))
            # Per-model source aperture signal, not measured noisy flux.
            # .32 empirical coefficient extended to other apertures as stress assumption.
            sig=np.maximum(truth*slope[ap],0)
            draws=noise_rng.normal(size=(8,4))
            probs=[good.astype(float)]
            half=None
            for j in range(2):
                extra=alpha[j]*sig
                newerr=np.sqrt(error[None,:]**2+extra)*C*R
                fluct=np.sqrt(extra)*(1. if j==0 else R)
                pp=np.zeros(B,float);ph=np.zeros(B,float)
                for k,z in enumerate(draws):
                    for sign in (1.,-1.):
                        passed=measured_selection((measured+sign*z*fluct)*C,newerr,q)
                        pp+=passed
                        if k<4:ph+=passed
                probs.append(pp/16)
                if j==1:half=ph/8
            probs.append(half)
            for li,lim in enumerate(('27.0','27.5')):
                weights=W[lim][:,mi]
                for si,pp in enumerate(probs):
                    for g in range(3):
                        s=groups==g
                        pos[i,li,si,:,g]+=np.bincount(ib[s],weights=weights[s]*pp[s],minlength=13)
        if (i+1)%8==0 or i+1==n:print('RECOVERY',i+1,'/',n,'old mismatch',mismatch,flush=True)
        if i+1==n0:
            if mismatch or not np.array_equal(baseline[:n0],met['passed']) or not np.array_equal(near0[:n0],met['baseline_match']):
                raise RuntimeError('original metallicity replay failed')
            expected=mj['results']['27.0']['thin0_thick_minus05_halo_minus10']['total']
            if abs(pos[:n0,0,0].mean(0).sum()-expected)>1e-7:raise RuntimeError('original integrated result mismatch')
            print('PASS all original decisions and integrated total',flush=True)
    result={'status':'EXPANDED_SPATIAL_AND_EMPIRICAL_VARIANCE_STRESS_NOT_FINAL','positions_old':n0,'positions_new':n-n0,'old_decision_mismatches':mismatch,'area_deg2':area,'alpha_njy_p50_p84':alpha.tolist(),'alpha_source':'49 real-source raw aperture variance contrasts; not calibrated gain; coefficients applied to other apertures as sensitivity','noise_scenarios':SCENARIOS,'noise_draws':16,'noise_limitations':'Gaussian aperture-level perturbations with fixed detection, segmentation, aperture and quality; denominator increased by raw extra variance; median fluctuation uncorrected versus p84 multiplied by aperture noise correction; not physical electron-level simulation or confidence bounds','masked_centers':masked_centers,'unsupported_centers':unsupported,'no_blind_match_by_magnitude':unmatched.tolist(),'grid':grid.tolist(),'results':{}}
    for li,lim in enumerate(('27.0','27.5')):
        result['results'][lim]={}
        for label,ix in [('original128',np.arange(n0)),('new_independent',np.arange(n0,n)),('first256',np.arange(min(256,n))),('all',np.arange(n))]:
            draw=np.random.default_rng(SEED+2).integers(0,len(ix),(10000,len(ix)))
            result['results'][lim][label]={}
            vals=pos[ix,li].sum((2,3))
            for si,name in enumerate(SCENARIOS):
                v=pos[ix,li,si];bv=v.mean(0).sum(1);vv=vals[:,si]
                d=vv-vals[:,0];boot=vv[draw].mean(1)
                result['results'][lim][label][name]={'total':float(vv.mean()),'components':v.mean(0).sum(0).tolist(),'by_bin':bv.tolist(),'bootstrap_sd':float(boot.std(ddof=1)),'density_stat_sd':float(np.linalg.norm(bv*rhoerr/rho0)),'delta_vs_baseline':float(d.mean()),'paired_delta_p16_p84':np.percentile(d[draw].mean(1),[16,84]).tolist(),'exclude_baseline_match_total':float(np.mean(np.where(near0[ix],0,vv)))}
            result['results'][lim][label]['p84_8_vs_16_draw_delta']=float((vals[:,3]-vals[:,2]).mean())
    atomic_npz(a.out/'expanded_population_vectors.npz',xy=xy,indices=indices,per_position_counts=pos,baseline_pass=baseline,baseline_match=near0,grid=grid,metallicity_group=groups,model_bin=ib,d25=reach,scenario_names=np.array(SCENARIOS+['p84_eight_draws']))
    write_json(a.out/'spatial_noise_sensitivity.json',result)
    print('DONE',a.out,flush=True)

if __name__=='__main__':main()
