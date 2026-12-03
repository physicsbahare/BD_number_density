"""Area-sampled real-image injection pilot, distinct from final completeness.
Native SEP detection on cutouts, baseline association control, native adaptive
aperture/correction approximation. No calibrated source shot noise yet.
"""
import argparse,json,hashlib,os,warnings,csv
from pathlib import Path
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree
from astropy.io import fits,ascii
from astropy import units as u
from astropy.convolution import Gaussian2DKernel
from scipy.interpolate import interp1d
from photutils.profiles import CurveOfGrowth
from dust_extinction.parameter_averages import G23
import sep_pjw as sep
from catalog_audit import BANDS,rules
from bds_selection import measured_selection
from depth_pilot_fast import clean_json,CORR_BY_APER

SHAPE=(115593,109890)
HALF=100
DIAM=np.array([.32,.48,.70,1.,1.4])
RAD=DIAM/.06
FAC=2.11539874851881e-14*1e15
WAVE=np.array([11542.608442048,15007.438586148,27617.398037931,44043.150837738])
KERNEL=Gaussian2DKernel(2.05253).array.astype('float32')
CORR=np.asarray(CORR_BY_APER)
MAG=np.array([24.,25.,26.,26.5,27.,27.5])
MATCH=2.
SEED=20261203480

def write_json(path,data):
    with path.open('x') as f:json.dump(clean_json(data),f,indent=2,allow_nan=False,default=str)

def reconstruct_centers(zk,pilot,n):
    # Replay only catalog RNG draws of depth_pilot_fast; verify cache centers
    # against actual image pixels after stamp extraction.
    rng=np.random.default_rng(20261203479)
    coord=[];ebv=[]
    with fits.open(zk/'F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits',memmap=True) as h:
        t=h[1].data
        if len(t)!=3280023:raise ValueError('wrong catalog')
        for start in range(0,len(t),100000):
            z=t[start:start+100000];f=np.column_stack([z['f_'+b] for b in BANDS]);e=np.column_stack([z['new_e_'+b] for b in BANDS])
            with np.errstate(divide='ignore',invalid='ignore'):sn=f/e
            xy=np.column_stack([z['x'],z['y']]);valid=np.isfinite(xy).all(1);coord.append(xy[valid]);ebv.append(np.asarray(z['EBV'][valid],float))
            good=valid&(z['use_phot']==1)&(sn[:,3]>8)&np.isclose(z['use_aper'],.32)&np.isfinite(f).all(1)&np.isfinite(e).all(1)&(e>0).all(1)
            ix=np.flatnonzero(good)
            if len(ix):rng.choice(ix,min(35,len(ix)),replace=False)
    ny,nx=SHAPE
    x=rng.integers(0,nx,n);y=rng.integers(0,ny,n)
    return x,y,np.concatenate(coord),np.concatenate(ebv)

def stamps(path,ext,xy):
    """Merge overlapping row intervals; read each needed row once per image."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        with fits.open(path,memmap=True,lazy_load_hdus=True) as h:
            z=h[ext];head=z.header;off=int(z.fileinfo()['datLoc'])
            if (head['NAXIS2'],head['NAXIS1'])!=SHAPE or head['BITPIX']!=-32 or head.get('BSCALE',1)!=1 or head.get('BZERO',0)!=0:raise ValueError(path)
    ny,nx=SHAPE
    if path.stat().st_size<off+4*ny*nx:raise IOError('short FITS payload')
    out=np.full((len(xy),201,201),np.nan,np.float32)
    # Group by fixed 256-row core with halo; one full stripe, never full map.
    groups={}
    for j,(x,y) in enumerate(xy):
        if HALF<=x<nx-HALF and HALF<=y<ny-HALF:groups.setdefault(int(y)//256,[]).append(j)
    with path.open('rb',buffering=0) as f:
        for k,(g,ix) in enumerate(sorted(groups.items())):
            lo=max(0,g*256-HALF);hi=min(ny,(g+1)*256+HALF)
            f.seek(off+lo*nx*4);a=np.fromfile(f,dtype='>f4',count=(hi-lo)*nx).reshape(hi-lo,nx)
            for j in ix:
                x,y=xy[j];out[j]=a[y-lo-HALF:y-lo+HALF+1,x-HALF:x+HALF+1]
            if (k+1)%20==0:print(path.name,k+1,'/',len(groups),flush=True)
    return out

def build_bank(zk,pilot,out,n):
    p=json.loads((pilot/'depth_pilot.json').read_text());N=p['sampled_coverage']['n_points']
    x,y,coord,ebv=reconstruct_centers(zk,pilot,N)
    data={}
    for b in BANDS:
        for kind in ('SCI','ERR'):
            name=f'{b}_{kind}'
            with np.load(pilot/'map_cache'/f'{name}.npz',allow_pickle=False) as z:data[name]=z['center']
    with np.load(pilot/'map_cache/WHT.npz',allow_pickle=False) as z:data['WHT']=z['center']
    common=np.isfinite(data['WHT'])&(data['WHT']>0)
    for b in BANDS:common&=np.isfinite(data[b+'_SCI'])&np.isfinite(data[b+'_ERR'])&(data[b+'_ERR']>0)
    if common.sum()!=p['sampled_coverage']['fourband_intersection']['n']:raise ValueError('cache coverage mismatch')
    rng=np.random.default_rng(SEED);ix=rng.choice(np.flatnonzero(common),min(n,int(common.sum())),replace=False)
    xy=np.column_stack([x[ix],y[ix]])
    tree=cKDTree(coord);dist,nearest=tree.query(xy,k=1);E=ebv[nearest]
    if not np.isfinite(E).all():raise ValueError('missing nearest catalog EBV')
    ext=G23(Rv=3.1);dered=np.column_stack([1/ext.extinguish(w*u.AA,Ebv=E) for w in WAVE])
    del tree,coord,ebv
    arrays={}
    for b in BANDS:
        for kind in ('SCI','ERR'):
            name=f'{b}_{kind}';path=zk/f'{b}_psf_matched_F444W_{kind}_v13.fits'
            z=stamps(path,1 if name=='F444W_SCI' else 0,xy)
            edge=(xy[:,0]>=HALF)&(xy[:,0]<SHAPE[1]-HALF)&(xy[:,1]>=HALF)&(xy[:,1]<SHAPE[0]-HALF)
            if not np.array_equal(z[edge,HALF,HALF],data[name][ix][edge],equal_nan=True):raise ValueError('RNG/cache center replay mismatch '+name)
            arrays[name]=z;print('BANK',name,flush=True)
    for name,filename in [('WHT','F444W_psf_matched_F444W_WHT_v13.fits'),('BKG','F444W_psf_matched_F444W_SCI_v13_bkgsub.fits')]:
        z=stamps(zk/filename,0,xy);arrays[name]=z
        if name=='WHT' and not np.array_equal(z[edge,HALF,HALF],data[name][ix][edge],equal_nan=True):raise ValueError('WHT replay mismatch')
        print('BANK',name,flush=True)
    np.savez_compressed(out/'image_bank.npz',xy=xy,indices=ix,dist=dist,dered=dered,**arrays)
    return xy,dist,dered,arrays

def ee_model(zk):
    ps=np.asarray(fits.getdata(zk/'F444W_catalog_update/psf_F444W_003.fits'),float)
    if ps.shape!=(201,201):raise ValueError('unexpected PSF shape')
    ee=ascii.read(zk/'F444W_catalog_update/Encircled_Energy_LW_ETCv2.txt')
    r=np.asarray(ee['aper_radius'],float);e=np.asarray(ee['F444W'],float)
    rp=np.arange(1,max(ps.shape)/2,.1);cog=CurveOfGrowth(ps,(100,100),rp).profile
    rp*=.03;ok=rp<1;rp=rp[ok];cog=cog[ok];scale=e[np.argmin(abs(r-1))]/cog[-1];cog*=scale
    fun=interp1d(np.hstack([rp,r[r>1]]),np.hstack([cog,e[r>1]]),fill_value='extrapolate')
    return ps*scale,fun

def circ(data,var,mask,x,y):
    f,e,flag=sep.sum_circle(np.ascontiguousarray(data,np.float32),np.full(5,x),np.full(5,y),RAD,var=np.ascontiguousarray(var,np.float32),mask=np.ascontiguousarray(mask,bool),subpix=0)
    f=np.asarray(f,float);e=np.asarray(e,float)
    bad=~np.isfinite(f)|~np.isfinite(e)|(f==0)|(e<0)|(flag>0)
    f[bad]=np.nan;e[bad]=np.nan
    return f,e

def det_image(bkg,wht):
    good=np.isfinite(bkg)&np.isfinite(wht)&(wht>0)
    avg=np.where(good,bkg,0).astype('float32')
    var=np.zeros_like(avg);var[good]=1/wht[good]
    sn=np.zeros_like(avg);sn[good]=avg[good]*np.sqrt(wht[good])
    return avg,var,sn,~good|(avg==0)

def extract(sn):
    return sep.extract(np.ascontiguousarray(sn,np.float32),1.2,minarea=5,filter_kernel=KERNEL,deblend_nthresh=32,deblend_cont=.0001,clean=False,segmentation_map=True)

def near(obj,x,y):
    if not len(obj):return None
    d=np.hypot(obj['x']-x,obj['y']-y);j=int(np.argmin(d))
    return j if d[j]<=MATCH else None

def artifact_local(mask,x,y):
    labels,num=ndimage.label(mask)
    if not num:return False
    counts=np.bincount(labels.ravel())
    edge=np.unique(np.r_[labels[0],labels[-1],labels[:,0],labels[:,-1]])
    ids=np.flatnonzero((counts>10)&(counts<1000));ids=ids[~np.isin(ids,edge)]
    if not len(ids):return False
    centers=np.asarray(ndimage.center_of_mass(mask,labels,ids))
    return bool(np.any(np.hypot(centers[:,1]-x,centers[:,0]-y)<100))

def det_phot(obj,seg,j,avg,var,mask,ee):
    z=obj[j];x=float(z['x']);y=float(z['y']);aa=float(z['a']);bb=float(z['b']);theta=float(np.clip(z['theta'],-np.pi/2,np.pi/2))
    ids=np.array([j+1]);X=np.array([x]);Y=np.array([y]);A=np.array([aa]);B=np.array([bb]);T=np.array([theta])
    f,e=circ(avg,var,mask,x,y)
    rk,kflag=sep.kron_radius(avg,X,Y,A,B,T,6.,mask=mask,segmap=seg,seg_id=ids)
    kron=float(np.nan_to_num(rk[0],nan=0))*2.5
    if kron>0:kron=max(kron,3.5)
    rc=kron*np.sqrt(aa*bb)*.03
    fa,ea,af=sep.sum_ellipse(avg,X,Y,A,B,T,np.array([kron]),var=var,mask=mask,subpix=0,segmap=seg,seg_id=ids)
    fa=float(fa[0]);ea=float(ea[0]);flags=int(af[0])|int(kflag[0])
    if not np.isfinite(fa+ea) or fa==0 or ea<0:fa=ea=np.nan
    if rc<=0:rc=np.nan
    # Original flag_bad_kron logic: dominant source in connected segmentation group.
    groups,_=ndimage.label(seg.astype(bool));group=groups[int(z['ypeak']),int(z['xpeak'])]
    pix=(groups==group)&(seg>0)
    totals=np.bincount(seg[pix],weights=avg[pix],minlength=len(obj)+1)
    ids_group=np.unique(seg[pix]);dominant=(j+1)==ids_group[np.argmax(totals[ids_group])] if len(ids_group) else False
    iso=float(z['tnpix'])*.03**2
    area=np.pi*rc**2
    bad=(not np.isfinite(fa+ea)) or fa<=0 or ea<=0 or int(z['flag'])>0
    bad=bad and not(area<iso) and not(dominant and area<1.5*iso)
    corr=[];blend=[]
    for k,r in enumerate(DIAM/2):
        ap=f[k]
        if not np.isfinite(ap) or ap<=0 or not np.isfinite(e[k]) or e[k]<0:ap=np.nan
        circle=(rc<r) or (fa<=ap) or bad
        rr=r if circle else rc;ff=ap if circle else fa
        frac=min(float(ee(rr)),1.) if np.isfinite(rr) else np.nan
        c=(ff/frac/ap) if np.isfinite(ff+frac+ap) and frac>0 and ap>0 else np.nan
        minimum=1/min(float(ee(r)),1.)
        if circle or not np.isfinite(c) or c<minimum:c=minimum
        bad=bad or not np.isfinite(c);corr.append(c);blend.append(bad)
    low=not(np.isfinite(f[0]) and np.isfinite(e[0]) and e[0]>0 and f[0]/e[0]>=3)
    return x,y,f,e,np.asarray(corr),np.asarray(blend),iso,low,artifact_local(mask,x,y)

def aperture_all(sci,err,ps,amplitude,x,y,dered):
    f=np.empty((5,4));e=f.copy()
    for b in range(4):
        base=sci[b];E=err[b];good=np.isfinite(base)&np.isfinite(E)&(E>0)&(base!=0)
        data=np.where(good,base+ps*amplitude[b],0).astype('float32')
        var=np.where(good,E**2,0).astype('float32')
        q,s=circ(data,var,~good,x,y);f[:,b]=q*FAC*dered[b];e[:,b]=s*FAC*dered[b]
    return f,e

def select(f,e,quality):
    return bool(measured_selection(f,e,bool(quality)))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pilot',type=Path,required=True);p.add_argument('--native',type=Path,required=True);p.add_argument('--zk',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--positions',type=int,default=128)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    n=json.loads((a.native/'native_validation.json').read_text())
    if n['sep_pjw_version']!='1.3.8':raise ValueError('native validation version changed')
    sep.set_extract_pixstack(50000000)
    if hasattr(sep,'set_sub_object_limit'):sep.set_sub_object_limit(10000)
    ps,ee=ee_model(a.zk)
    if not np.allclose(1/np.minimum(ee(DIAM/2),1),n['native_min_total_correction'],rtol=1e-8):raise ValueError('EE validation mismatch')
    xy,dist,dered,bank=build_bank(a.zk,a.pilot,a.out,a.positions)
    reach=Path(__file__).resolve().parents[1]/'data/elfowl_fiveband_bin_reach.csv'
    models=np.genfromtxt(reach,delimiter=',',names=True)
    D=np.column_stack([models[f'd25_{b}_pc'] for b in BANDS])
    ratios=(D/D[:,3,None])**2
    rng=np.random.default_rng(SEED+1);records=[]
    for i,(X,Y) in enumerate(xy):
        sci=np.array([bank[b+'_SCI'][i] for b in BANDS]);err=np.array([bank[b+'_ERR'][i] for b in BANDS]);wht=bank['WHT'][i];bkg=bank['BKG'][i]
        # Bright-star mask reproduction is pending. Entire affected original
        # patch is marked unsupported, not silently treated as recovered.
        star=(16500-HALF<=X<19500+HALF and 66000-HALF<=Y<69000+HALF)
        if star or not np.isfinite(wht[HALF,HALF]+bkg[HALF,HALF]) or wht[HALF,HALF]<=0:
            for k in range(len(D)):
                for m in MAG:records.append([i,k,m,0,0,0,0,0,0,0,-1,np.nan,np.nan])
            continue
        dx,dy=rng.uniform(-.5,.5,2);x0=HALF+dx;y0=HALF+dy
        model=ndimage.shift(ps,(dy,dx),order=3,mode='constant',cval=0.,prefilter=True)
        avg,var,sn,mask=det_image(bkg,wht);base,_=extract(sn)
        pre=near(base,x0,y0) is not None
        for m in MAG:
            f444=10**((31.4-m)/2.5)
            amp444=f444/(FAC*dered[i,3])
            injected=np.where(np.isfinite(wht)&(wht>0),bkg+model*amp444,bkg)
            avg,var,sn,mask=det_image(injected,wht);obj,seg=extract(sn);j=near(obj,x0,y0)
            dp=None
            if j is not None:dp=det_phot(obj,seg,j,avg,var,mask,ee)
            for k,rat in enumerate(ratios):
                truth=f444*rat;amp=truth/(FAC*dered[i])
                ff,fe=aperture_all(sci,err,model,amp,x0,y0,dered[i]);minimum=1/min(float(ee(.16)),1.)
                forced=select(ff[0]*minimum,fe[0]*minimum*CORR[0],True)
                passed=False;quality=False;ap=-1;meas=np.nan;snr=np.nan
                if dp is not None:
                    x,y,df,de,cor,blend,iso,low,artifact=dp
                    f,e=aperture_all(sci,err,model,amp,x,y,dered[i])
                    with np.errstate(divide='ignore',invalid='ignore'):
                        bp=bool(np.isfinite(f[2,3]) and f[2,3]>10**((31.4-26)/2.5) and 0<f[2,3]/f[0,3]<1.14)
                    quality=not(low or artifact or bp)
                    ap=0
                    for h,d in enumerate(DIAM):
                        if quality and 2*np.sqrt(iso/np.pi)/(1.2 if blend[h] else 1)>d:ap=h
                    ftotal=f[ap]*cor[ap];etotal=e[ap]*cor[ap]*CORR[ap]
                    passed=select(ftotal,etotal,quality);meas=float(ftotal[3]);snr=float(ftotal[3]/etotal[3]) if etotal[3]>0 else np.nan
                records.append([i,k,m,1,int(pre),int(j is not None),int(quality),int(forced),int(passed),int(passed and not pre),ap,meas,snr])
        print('RECOVERY',i+1,'/',len(xy),flush=True)
    arr=np.asarray(records,float)
    cols=['position','model_bin','m444_true','supported','baseline_match','blind_match','quality_proxy','forced_pass','blind_pass','blind_pass_no_baseline','aperture_index','recovered_f444_njy','recovered_snr444']
    np.savez_compressed(a.out/'recovery_vectors.npz',records=arr,columns=cols,xy=xy,nearest_catalog_pix=dist,ratios=ratios,magnitudes=MAG)
    rows=[]
    for k in range(len(D)):
        for m in MAG:
            q=arr[(arr[:,1]==k)&(arr[:,2]==m)];s=q[q[:,3]==1]
            rows.append({'teff_lo_K':int(models['teff_lo_K'][k]),'m444_true':float(m),'n_all':len(q),'n_supported':len(s),'baseline_matches':int(s[:,4].sum()),'blind_matches':int(s[:,5].sum()),'quality_proxy_pass':int(s[:,6].sum()),'forced_pass':int(s[:,7].sum()),'blind_pass':int(s[:,8].sum()),'blind_pass_no_baseline':int(s[:,9].sum())})
    write_json(a.out/'injection_pilot.json',{'status':'REAL_IMAGE_PILOT_NOT_FINAL_COMPLETENESS','positions':len(xy),'trials':len(arr),'native_version':getattr(sep,'__version__','unknown'),'model':'pinned bin-median solar ELFOWL reach ratios, not individual atmosphere spectra','area_sampling':'uniform random common-center sample; no isolation rejection','shot_noise':'not added; signed PSF unsuitable as Poisson intensity; calibrate exposure-dependent source term before final counts','bright_star':'original mask region plus cutout margin flagged unsupported, not final mask','artifact':'local contained mask components only, boundary/global components unresolved','association':'2-pixel tolerance; baseline match separately reported; cannot distinguish pre-existing blends by position alone','depth':'native catalog aperture ERR + corr factor; no full depth calibration','detection':'original settings on local cutouts; no full-field segmentation equivalence yet','rows':rows})
    print('DONE',a.out,flush=True)

if __name__=='__main__':main()
