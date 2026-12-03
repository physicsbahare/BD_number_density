"""Replay validated 512 real-image response for cold physical populations.
No survey mosaic reads: require the existing complete stamp cache.
Reference brightness range m20–27; m12–27 is an unsaturated sensitivity,
with explicit all-pass bound for omitted brighter sources. No extrapolation.
"""
import argparse,json,hashlib,sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from scipy import ndimage,sparse
import injection_pilot as ip
from spatial_noise_sensitivity import MAPS,expand_bank
from metallicity_grid import aperture_response
from bds_selection import measured_selection
from cold_physical_volumes import GRID,AREA,F27

def build(a):
    with np.load(a.expanded/'expanded_population_vectors.npz',allow_pickle=False) as z:
        warm={k:z[k] for k in ['xy','indices','grid','d25','baseline_match','baseline_pass']}
    with np.load(a.bank,allow_pickle=False) as z:old={k:z[k] for k in z.files}
    cache=a.expanded/'new_stamp_cache'
    if not all((cache/(k+'.npz')).is_file() for k in MAPS):raise FileNotFoundError('required complete 384-position cached stamps missing; no mosaic reread authorized')
    # expand_bank validates file metadata and exact cached centers. Existing
    # cache guaranteed above; no newly requested mosaic stamps.
    args=SimpleNamespace(pilot=a.pilot,zk=a.zk,new_positions=384,out=a.expanded)
    xy,dered,bank,indices,p=expand_bank(args,old)
    if not np.array_equal(xy,warm['xy']) or not np.array_equal(indices,warm['indices']):raise ValueError('expanded bank identity mismatch')
    if p['sampled_coverage']['fourband_intersection']['area_deg2']!=AREA:raise ValueError('area mismatch')
    with np.load(a.audit/'bright_star_mask.npz',allow_pickle=False) as z:star=z['mask'];sx=int(z['x0']);sy=int(z['y0'])
    ps,ee=ip.ee_model(a.zk);ip.sep.set_extract_pixstack(50000000)
    if hasattr(ip.sep,'set_sub_object_limit'):ip.sep.set_sub_object_limit(10000)
    rng=np.random.default_rng(ip.SEED+1)
    n=len(xy);m=len(GRID)
    f0=np.full((n,m,4),np.nan);slope=f0.copy();err=f0.copy()
    cor=np.full((n,m),np.nan);corr=f0.copy();f444=np.full((n,m),np.nan)
    matched=np.zeros((n,m),bool);quality=matched.copy();near0=np.zeros(n,bool)
    ratio=(warm['d25']/warm['d25'][:,3,None])**2
    mismatches=0
    for i,(X,Y) in enumerate(xy):
        sci=np.array([bank[b+'_SCI'][i] for b in ip.BANDS]);e=np.array([bank[b+'_ERR'][i] for b in ip.BANDS]);wht=bank['WHT'][i];bkg=bank['BKG'][i]
        if not np.isfinite(wht[100,100]+bkg[100,100]) or wht[100,100]<=0:raise ValueError('unexpected unsupported original center')
        dx,dy=rng.uniform(-.5,.5,2);x0=100+dx;y0=100+dy
        model=ndimage.shift(ps,(dy,dx),order=3,mode='constant',cval=0.,prefilter=True)
        yy,xx=np.mgrid[Y-100:Y+101,X-100:X+101];inside=(xx>=sx)&(xx<sx+3000)&(yy>=sy)&(yy<sy+3000)
        sm=np.zeros((201,201),bool);sm[inside]=star[yy[inside]-sy,xx[inside]-sx]
        avg,var,sn,mask=ip.det_image(bkg,wht);sn[sm]=0;base,_=ip.extract(sn);near0[i]=ip.near(base,x0,y0) is not None
        for mi,mag in enumerate(GRID):
            F=10**((31.4-mag)/2.5)
            inj=np.where(np.isfinite(wht)&(wht>0),bkg+model*F/(ip.FAC*dered[i,3]),bkg)
            avg,var,sn,mask=ip.det_image(inj,wht);sn[sm]=0;obj,seg=ip.extract(sn);jj=ip.near(obj,x0,y0)
            mi0=np.flatnonzero(warm['grid']==mag)
            if jj is None:
                if len(mi0):mismatches+=int(warm['baseline_pass'][i,:,mi0[0]].sum())
                continue
            matched[i,mi]=True
            x,y,df,de,C,blend,iso,low,artifact=ip.det_phot(obj,seg,jj,avg,var,mask,ee)
            f,e0=ip.aperture_all(sci,e,model,np.array([0.,0.,0.,F])/(ip.FAC*dered[i]),x,y,dered[i])
            with np.errstate(divide='ignore',invalid='ignore'):
                bp=bool(np.isfinite(f[2,3]) and f[2,3]>10**((31.4-26)/2.5) and 0<f[2,3]/f[0,3]<1.14)
            q=not(low or artifact or bp);ap=0
            for k,d in enumerate(ip.DIAM):
                if q and 2*np.sqrt(iso/np.pi)/(1.2 if blend[k] else 1)>d:ap=k
            fb,s,er=aperture_response(sci,e,model,x,y,dered[i])
            f0[i,mi]=fb[ap];slope[i,mi]=s[ap];err[i,mi]=er[ap];err[i,mi,3]=e0[ap,3]
            cor[i,mi]=C[ap];corr[i,mi]=ip.CORR[ap];f444[i,mi]=f[ap,3];quality[i,mi]=q
            if len(mi0):
                measured=fb[ap]+F*ratio*s[ap];measured[:,3]=f[ap,3]
                E=np.broadcast_to(err[i,mi]*C[ap]*ip.CORR[ap],measured.shape)
                good=measured_selection(measured*C[ap],E,np.full(len(ratio),q,bool))
                mismatches+=int(np.count_nonzero(good!=warm['baseline_pass'][i,:,mi0[0]]))
        if (i+1)%16==0:print('RESPONSE',i+1,'/',n,'warm mismatches',mismatches,flush=True)
    validation={'warm_decisions':int(warm['baseline_pass'].size),'warm_mismatches':mismatches,'baseline_associations_exact':bool(np.array_equal(near0,warm['baseline_match'])),'positions':n,'magnitudes':GRID.tolist()}
    (a.out/'cold_response_validation.json').write_text(json.dumps(validation,indent=2))
    if mismatches or not validation['baseline_associations_exact']:raise ValueError('warm replay failed; no cold count adopted')
    data=dict(xy=xy,grid=GRID,f0=f0,slope=slope,err=err,cor=cor,corr=corr,f444=f444,matched=matched,quality=quality,baseline_match=near0)
    np.savez_compressed(a.out/'cold_response_library.npz',**data)
    return data,validation

def count_file(path,r):
    with np.load(path,allow_pickle=False) as z:
        names=z['scenario_names'].tolist();rat=z['ratios'];W=z['weights'];bounds=z['bright_bounds'];rho=z['density']
        if not np.array_equal(z['magnitudes'],GRID):raise ValueError('magnitude mismatch')
    n=len(r['xy']);B=len(rat);M=len(GRID)
    # Model-colour response at each real-image position and F444W node.
    P=np.zeros((n,B,M),bool);Pzero=P.copy()
    det=r['matched'];qual=r['quality']
    with np.errstate(divide='ignore',invalid='ignore'):
        fl=r['f444']*r['cor'];er=r['err'][:,:,3]*r['cor']*r['corr'][:,:,3]
        fgate=det&qual&np.isfinite(fl)&np.isfinite(er)&(er>0)&(fl>F27)&(fl/er>5)
    for i in range(n):
        for m,mag in enumerate(GRID):
            if not fgate[i,m]:continue
            F=10**((31.4-mag)/2.5);base=r['f0'][i,m];s=r['slope'][i,m];C=r['cor'][i,m]
            f=base+F*rat*s;f[:,3]=r['f444'][i,m]
            e=np.broadcast_to(r['err'][i,m]*C*r['corr'][i,m],f.shape)
            q=np.ones(B,bool)
            P[i,:,m]=measured_selection(f*C,e,q)
            # Counterfactual F115W=0 but identical red fluxes, noise and
            # detection; this is a background-assisted selection diagnostic.
            f[:,0]=base[0]
            Pzero[i,:,m]=measured_selection(f*C,e,q)
    # Shape S x domain x bin x node x mag x component.
    # Sparse weight matrix preserves exact physical-cell volume integration.
    S=len(names);A=W.transpose(0,1,2,5,3,4).reshape(S*3*5*3,B*M)
    A=sparse.csr_matrix(A)
    def project(p):return (A@p.reshape(n,B*M).T.astype(float)).T.reshape(n,S,3,5,3)
    selected=project(P);zero=project(Pzero)
    D=W.sum(3) # S,domain,bin,mag,component
    detected=np.einsum('nm,sdbmc->nsdbc',det,D)
    fgate_count=np.einsum('nm,sdbmc->nsdbc',fgate,D)
    if np.any(selected>fgate_count+1e-8) or np.any(fgate_count>detected+1e-8):raise ValueError('selection nesting failed')
    result={}
    for s,name in enumerate(names):
        res={}
        for d,label in enumerate(['m12_27','m20_27','m12_27p5']):
            v=selected[:,s,d];vv=v.sum((1,2));z=zero[:,s,d].sum((1,2));seed=np.random.default_rng(20261203)
            draw=seed.integers(0,n,(2000,n));boot=vv[draw].mean(1)
            bound=bounds[s,1 if d==1 else 0]
            parent=W[s,d].sum((1,2))+bound
            mean=v.mean(0);eff=np.divide(mean.sum(1),rho[s],out=np.zeros(5),where=rho[s]>0)
            res[label]={'selected_total':float(vv.mean()),'selected_by_bin_component':mean.tolist(),'position_bootstrap_sd':float(boot.std(ddof=1)),'f444_detection_total':float(detected[:,s,d].mean(0).sum()),'f444_quality_snr_mag_total':float(fgate_count[:,s,d].mean(0).sum()),'zero_true_f115w_selected_total':float(z.mean()),'exclude_baseline_selected_total':float(np.mean(np.where(r['baseline_match'],0,vv))),'parent_total_including_bright':float(parent.sum()),'omitted_bright_allpass_bound':float(bound.sum()),'selected_effective_volume_pc3_by_bin':eff.tolist(),'selected_fraction_of_parent':float(vv.mean()/parent.sum()) if parent.sum()>0 else None,'bright_bound_by_bin_component':bound.tolist()}
        result[name]=res
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['weights','expanded','bank','pilot','audit','zk','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    r,val=build(a)
    result={'status':'COLD_CONDITIONAL_REAL_IMAGE_RESPONSE','validation':val,'limitations':'No new photon noise; cutout extraction and no detector saturation model as warm approximation. m20–27 is reference response brightness range; m<20 bounded by all-pass geometric volume, m12–27 unsaturated sensitivity. Kzz/chemistry/metallicity separate, no physically inferred mixture; same Galactic model as warm. Missing evolutionary and atmosphere support not renormalized. Zero true F115W is counterfactual, not false-positive probability or guaranteed source identification. No morphology prediction.','families':{}}
    for path in sorted(a.weights.glob('*/*_weights.npz')):
        fam=path.parent.name;key=path.name.removesuffix('_weights.npz')
        result['families'].setdefault(fam,{})[key]=count_file(path,r)
        (a.out/'cold_selected_checkpoint.json').write_text(json.dumps(result,indent=2,allow_nan=False))
        print('COMPLETE',fam,key,flush=True)
    if len(result['families'])!=6:raise ValueError('missing family weights')
    (a.out/'cold_selected_counts.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print('DONE',a.out,flush=True)
if __name__=='__main__':main()
