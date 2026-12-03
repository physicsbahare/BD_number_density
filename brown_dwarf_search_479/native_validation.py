"""Compact-cache diagnostics and targeted native aperture validation, no full-field scan."""
import argparse, json, hashlib
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from astropy.io import fits, ascii
from astropy import units as u
from dust_extinction.parameter_averages import G23
import sep_pjw as sep
from scipy.interpolate import interp1d
from photutils.profiles import CurveOfGrowth
from depth_pilot_fast import clean_json, CORR_BY_APER
from catalog_audit import BANDS, stats

FAC=2.11539874851881e-14*1e15
DIAM=np.array([.32,.48,.70,1.,1.4])
WAVE=np.array([11542.608442048,15007.438586148,27617.398037931,44043.150837738])
SHAPE=(115593,109890)
HALF=27

def robust(x):
    med=np.median(x,axis=0)
    return med,1.4826*np.median(np.abs(x-med),axis=0)

def diag(raw,local,err):
    out={}
    for name,values in [('raw',raw),('local',local)]:
        norm=values/err; m,s=robust(norm)
        ok=np.all(np.abs(norm-m)<=5*np.maximum(s,1e-10),axis=1)
        out[name]={'n':len(norm),'median_njy':robust(values)[0].tolist(),'sigma_njy':robust(values)[1].tolist(),
                   'median_over_err':m.tolist(),'sigma_over_err':s.tolist(),
                   'pearson':np.corrcoef(norm,rowvar=False).tolist() if len(norm)>1 else [],
                   'n_trimmed':int(ok.sum()),'pearson_trimmed':np.corrcoef(norm[ok],rowvar=False).tolist() if ok.sum()>1 else []}
    return out

def measure(data,err,x,y):
    data=np.ascontiguousarray(data,dtype=np.float32)
    err=np.ascontiguousarray(err,dtype=np.float32)
    mask=(data==0)|~np.isfinite(data)|~np.isfinite(err)|(err<=0)
    data[mask]=0;err[mask]=0
    f,e,flag=sep.sum_circle(data,np.full(5,x),np.full(5,y),DIAM/.06,var=err**2,mask=mask,subpix=0)
    return np.asarray(f)*FAC,np.asarray(e)*FAC,np.asarray(flag)

def read_stamps(path,ext,xy):
    """Read contiguous rows only for target stamps, one map at a time."""
    with fits.open(path,memmap=True,lazy_load_hdus=True) as h:
        z=h[ext];head=z.header;offset=int(z.fileinfo()['datLoc'])
        if (head['NAXIS2'],head['NAXIS1'])!=SHAPE or head['BITPIX']!=-32 or head.get('BSCALE',1)!=1 or head.get('BZERO',0)!=0:raise ValueError(path)
    ny,nx=SHAPE
    if path.stat().st_size<offset+ny*nx*4:raise IOError(path)
    xx=np.rint(xy[:,0]).astype(int);yy=np.rint(xy[:,1]).astype(int)
    out=np.full((len(xy),2*HALF+1,2*HALF+1),np.nan,np.float32)
    order=np.argsort(yy)
    with path.open('rb',buffering=0) as f:
        for i,j in enumerate(order):
            x,y=xx[j],yy[j]
            if not(HALF<=x<nx-HALF and HALF<=y<ny-HALF):continue
            f.seek(offset+(y-HALF)*nx*4)
            a=np.fromfile(f,dtype='>f4',count=(2*HALF+1)*nx).reshape(2*HALF+1,nx)
            out[j]=a[:,x-HALF:x+HALF+1]
            if (i+1)%32==0:print(path.name,i+1,'/',len(order),flush=True)
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pilot',type=Path,required=True);p.add_argument('--zk',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    pilot=json.loads((a.pilot/'depth_pilot.json').read_text())
    if pilot['stage_diagnostic']['counts'][1:]!=[2765,1505,479,42]:raise ValueError('selection gate failed')
    with np.load(a.pilot/'blank_vectors.npz') as z: blank=z['records']
    with np.load(a.pilot/'catalog_controls.npz') as z: controls=z['records']
    report={'status':'NATIVE_APERTURE_VALIDATION_AND_CACHE_DIAGNOSTICS_NOT_COMPLETENESS','sep_pjw_version':getattr(sep,'__version__','unknown'),'pilot_sha256':hashlib.sha256((a.pilot/'depth_pilot.json').read_bytes()).hexdigest(),'cached_blank_n':len(blank),'cached_control_n':len(controls),'cache_noise':{}}
    # Raw versus local residuals, spatially independent tile parity and depth strata.
    tile=(blank[:,0].astype(int)//4000+blank[:,1].astype(int)//4000)%2
    for off,diam in [(4,'032'),(16,'048')]:
        raw=blank[:,off:off+4];local=blank[:,off+4:off+8];err=blank[:,off+8:off+12]
        cuts=np.quantile(err[:,3],[0,1/3,2/3,1]); depth=np.searchsorted(cuts[1:-1],err[:,3])
        result={'all':diag(raw,local,err),'depth_edges_njy':cuts.tolist(),'by_depth':{},'by_spatial_parity':{}}
        for k in range(3):
            q=depth==k;result['by_depth'][str(k)]=diag(raw[q],local[q],err[q])
        for k in range(2):
            q=tile==k;result['by_spatial_parity'][str(k)]=diag(raw[q],local[q],err[q])
        report['cache_noise'][diam]=result
    # Native EE curve exactly as notebook, with both copies hashed.
    ee_path=a.zk/'F444W_catalog_update/Encircled_Energy_LW_ETCv2.txt'
    ps_path=a.zk/'F444W_catalog_update/psf_F444W_003.fits'
    ee=ascii.read(ee_path);r=np.asarray(ee['aper_radius'],float);e=np.asarray(ee['F444W'],float)
    ps=np.asarray(fits.getdata(ps_path),float);rp=np.arange(1,max(ps.shape)/2,.1)
    cog=CurveOfGrowth(ps,((ps.shape[1]-1)/2,(ps.shape[0]-1)/2),rp).profile
    rp*=.03;ok=rp<1;rp=rp[ok];cog=cog[ok];cog*=e[np.argmin(abs(r-1))]/cog[-1]
    frac=interp1d(np.hstack([rp,r[r>1]]),np.hstack([cog,e[r>1]]),fill_value='extrapolate')
    report['native_min_total_correction']=(1/np.minimum(frac(DIAM/2),1)).tolist()
    report['EE_sha256']=hashlib.sha256(ee_path.read_bytes()).hexdigest()
    # Random controls and blanks drawn from existing cache, not selected 479.
    rng=np.random.default_rng(479)
    ci=rng.choice(len(controls),min(48,len(controls)),replace=False)
    bi=rng.choice(len(blank),min(96,len(blank)),replace=False)
    chosen=controls[ci];xy=np.vstack([chosen[:,1:3],blank[bi,:2]])
    n=len(chosen)
    # Recover matching parent catalog fields by exact ID; use sorted ID search only if verified.
    cat=a.zk/'F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits'
    with fits.open(cat,memmap=True) as h:
        t=h[1].data;ids=np.asarray(t['ID'],dtype=np.int64);wanted=chosen[:,0].astype(np.int64)
        order=np.argsort(ids);ix=order[np.searchsorted(ids[order],wanted)]
        if not np.array_equal(ids[ix],wanted):raise ValueError('control IDs missing')
        ebv=np.asarray(t['EBV'][ix],float)
        cf=np.stack([np.column_stack([t[f'FLUX_APER_{round(d*100):03d}_{b}'][ix] for b in BANDS]) for d in DIAM],axis=1)
        ce=np.stack([np.column_stack([t[f'FLUXERR_APER_{round(d*100):03d}_{b}'][ix] for b in BANDS]) for d in DIAM],axis=1)
        q=np.asarray(t['use_phot'][ix]);flag_sum=t['low_snr_flag'][ix]+t['bad_pixel_lw_flag'][ix]+t['artifacts_near_badpixels_flag'][ix]
        if not np.array_equal(q,(flag_sum==0).astype(q.dtype)):raise ValueError('control use_phot inconsistency')
    ext=G23(Rv=3.1)
    # G23 scalar wavelength per band with per-source E(B-V).
    dered=np.column_stack([1/ext.extinguish(w*u.AA,Ebv=ebv) for w in WAVE])
    flux=np.full((len(xy),5,4),np.nan);error=flux.copy();flag=np.full(flux.shape,-1,int)
    for i,b in enumerate(BANDS):
        sci=read_stamps(a.zk/f'{b}_psf_matched_F444W_SCI_v13.fits',1 if b=='F444W' else 0,xy)
        err=read_stamps(a.zk/f'{b}_psf_matched_F444W_ERR_v13.fits',0,xy)
        for j,(x,y) in enumerate(xy):
            flux[j,:,i],error[j,:,i],flag[j,:,i]=measure(sci[j],err[j],HALF+x-round(x),HALF+y-round(y))
        print('MEASURED',b,flush=True)
    # Only flag-zero valid measurements; require nonzero catalog flux.
    report['native_controls']={'n':n,'dered_factor':{b:stats(dered[:,i]) for i,b in enumerate(BANDS)},'by_aperture':{}}
    for k,d in enumerate(DIAM):
        result={}
        for i,b in enumerate(BANDS):
            valid=(flag[:n,k,i]==0)&np.isfinite(cf[:,k,i])&(cf[:,k,i]!=0)&np.isfinite(ce[:,k,i])&(ce[:,k,i]>0)
            result[b]={'flux_ratio_dered_over_catalog':stats(flux[:n,k,i][valid]*dered[:,i][valid]/cf[:,k,i][valid]),'err_ratio_dered_over_catalog':stats(error[:n,k,i][valid]*dered[:,i][valid]/ce[:,k,i][valid])}
        report['native_controls']['by_aperture'][str(d)]=result
    report['native_blank']={}
    for k,d in enumerate(DIAM):
        good=(flag[n:,k,:]==0).all(1)&(error[n:,k,:]>0).all(1)&np.isfinite(flux[n:,k,:]).all(1)
        if good.sum()>2:
            v=flux[n:,k,:][good]/error[n:,k,:][good]
            med,s=robust(v)
            report['native_blank'][str(d)]={'n':int(good.sum()),'median_over_raw_err':med.tolist(),'robust_sigma_over_raw_err':s.tolist(),'robust_sigma_over_corrected_err':(s/np.array(CORR_BY_APER[k])).tolist(),'pearson':np.corrcoef(v,rowvar=False).tolist()}
    np.savez_compressed(a.out/'native_vectors.npz',xy=xy,flux=flux,error=error,flag=flag,n_controls=n,control_ids=chosen[:,0].astype(np.int64),dered=dered,cat_flux=cf,cat_error=ce)
    with (a.out/'native_validation.json').open('x') as f:json.dump(clean_json(report),f,indent=2,allow_nan=False)
    print('DONE',a.out,flush=True)

if __name__=='__main__':main()
