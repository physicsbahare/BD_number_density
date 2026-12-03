"""Next real-data gate: extraction provenance and preliminary spatial/noise audit.
All images read-only. Area is a sampled diagnostic, not a final footprint.
No selection completeness or population prediction is produced here.
"""
import argparse, json, hashlib, warnings
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.wcs import WCS
from photutils.aperture import CircularAperture
from catalog_audit import rules, stats, BANDS

SCALE=.03
FAC=2.11539874851881e-14*1e15
CORR=np.array([1.48,1.49,2.74,2.42])

def json_write(p,obj):
    with p.open('x') as f: json.dump(obj,f,indent=2,default=str,allow_nan=False)

def aperture_weights(diam,half=24):
    return CircularAperture((half,half),diam/(2*SCALE)).to_mask(method='exact').to_image((2*half+1,2*half+1))

def sample_points(arr,x,y):
    # Sorted indexing in bounded groups; no dense mosaic copies.
    out=np.empty(len(x),float)
    order=np.argsort(y.astype(np.int64)*arr.shape[1]+x)
    for j in range(0,len(x),4096):
        idx=order[j:j+4096];out[idx]=arr[y[idx],x[idx]]
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--zk',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--points',type=int,default=80000)
    p.add_argument('--blank',type=int,default=2400)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    rng=np.random.default_rng(20261203479)
    nbpath=a.zk/'F444W_catalog_update/JWST_photometry_v13_F444W_detection_NTHU.ipynb'
    nb=json.loads(nbpath.read_text())
    cells=[{'cell':i,'type':c.get('cell_type'),'source':''.join(c.get('source',[]))} for i,c in enumerate(nb.get('cells',[]))]
    json_write(a.out/'notebook_sources.json',{'sha256':hashlib.sha256(nbpath.read_bytes()).hexdigest(),'cells':cells})
    print('Notebook sources exported',flush=True)
    report={'status':'PRELIMINARY_GEOMETRY_AND_NOISE_DIAGNOSTIC','notebook_sha256':hashlib.sha256(nbpath.read_bytes()).hexdigest(),'seed':20261203479,'aperture_assumption':'diameters .32 and .48 arcsec; integer centers, exact fractional aperture; annulus 15-23 pixels; not native pipeline until notebook inspected','unit_assumption':'SCI nJy/pixel from PIXAR_SR; F444W ERR provisional same conversion, unverified','correction_factors':CORR.tolist()}
    cat=a.zk/'F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits'
    coords=[]; counts=np.zeros(5,dtype=np.int64); controls=[]
    with fits.open(cat,memmap=True) as h:
        t=h[1].data
        for start in range(0,len(t),100000):
            z=t[start:start+100000]
            f=np.column_stack([z['f_'+b] for b in BANDS]);e=np.column_stack([z['new_e_'+b] for b in BANDS]);m=np.column_stack([z['mag_'+b] for b in BANDS])
            stages,sn=rules(f,e,m,z['use_phot']==1); color,mag,final=stages['use_phot_only']
            det=np.isfinite(e[:,3])&(e[:,3]>0)&(sn[:,3]>5)
            counts+=np.array([det.sum(),(det&color).sum(),(det&mag).sum(),final.sum(),(final&(sn[:,2]<2)).sum()])
            xy=np.column_stack([z['x'],z['y']]);valid=np.isfinite(xy).all(1);coords.append(xy[valid])
            # Catalog controls to compare against recovered aperture flux/errors; avoid using roster as calibration.
            good=valid&(z['use_phot']==1)&(sn[:,3]>8)&np.isclose(z['use_aper'],.32)&np.isfinite(f).all(1)&np.isfinite(e).all(1)&(e>0).all(1)
            ix=np.flatnonzero(good)
            if len(ix):
                for j in rng.choice(ix,min(35,len(ix)),replace=False):
                    controls.append([int(z['ID'][j]),*xy[j],*f[j],*e[j],*[float(z['FLUX_APER_032_'+b][j]) for b in BANDS],*[float(z['FLUXERR_APER_032_'+b][j]) for b in BANDS],*[float(z['FLUX_APER_032_TOTAL_'+b][j]) for b in BANDS]])
    report['stage_diagnostic']={'labels':['F444W_snr_gt5_before_quality','use_phot_color_F444W_snr_gt5','plus_mag_lt27','plus_F115W_ge2','weak_F277W_in_final'],'counts':counts.tolist()}
    tree=cKDTree(np.concatenate(coords));del coords
    print('Catalog stage and isolation tree complete',flush=True)
    with ExitStack() as es:
        sci=[];err=[]; wcs=None
        for b in BANDS:
            for kind,ls in [('SCI',sci),('ERR',err)]:
                h=es.enter_context(fits.open(a.zk/f'{b}_psf_matched_F444W_{kind}_v13.fits',memmap=True))
                ext=1 if (b=='F444W' and kind=='SCI') else 0
                ls.append(h[ext].data)
                if b=='F444W' and kind=='SCI': wcs=WCS(h[ext].header).celestial
        wht=es.enter_context(fits.open(a.zk/'F444W_psf_matched_F444W_WHT_v13.fits',memmap=True))[0].data
        ny,nx=sci[-1].shape
        # Uniform independent random pixels, common actual array index (audit supports this).
        x=rng.integers(0,nx,a.points);y=rng.integers(0,ny,a.points)
        sc=np.column_stack([sample_points(im,x,y) for im in sci]);er=np.column_stack([sample_points(im,x,y) for im in err]);wt=sample_points(wht,x,y)
        valid=np.isfinite(sc)&np.isfinite(er)&(er>0)
        validw=np.isfinite(wt)&(wt>0)
        common=valid.all(1)&validw
        area=nx*ny*(SCALE/3600)**2
        def area_row(mask):
            q=float(mask.mean());return {'n':int(mask.sum()),'area_deg2':area*q,'mc_se_deg2':area*np.sqrt(q*(1-q)/len(mask))}
        report['sampled_coverage']={'n_points':a.points,'bounding_rectangle_deg2':area,'per_band':{b:area_row(valid[:,i]) for i,b in enumerate(BANDS)},'F444W_WHT':area_row(validw),'fourband_intersection':area_row(common),'fourband_without_WHT':area_row(valid.all(1)),'science_zero_but_valid':{b:int((valid[:,i]&(sc[:,i]==0)).sum()) for i,b in enumerate(BANDS)},'definition':'finite SCI including zeros, finite positive ERR in each band and positive F444W WHT; point centers only, no masks or aperture support; sampled equal pixel area'}
        print('Sampled coverage',report['sampled_coverage']['fourband_intersection'],flush=True)
        distance,_=tree.query(np.column_stack([x,y]),k=1,workers=4)
        ix=np.flatnonzero(common&(distance>1/SCALE)&(x>=24)&(y>=24)&(x<nx-24)&(y<ny-24))
        ix=rng.choice(ix,min(a.blank,len(ix)),replace=False)
        ix=ix[np.argsort(y[ix])]
        weights=[aperture_weights(.32),aperture_weights(.48)]
        yy,xx=np.mgrid[-24:25,-24:25];ann=(xx*xx+yy*yy>=15**2)&(xx*xx+yy*yy<=23**2)
        records=[]; rejected=0
        for j in ix:
            u,v=int(x[j]),int(y[j]);ss=np.array([np.asarray(im[v-24:v+25,u-24:u+25],float) for im in sci]);ee=np.array([np.asarray(im[v-24:v+25,u-24:u+25],float) for im in err]);ww=wht[v-24:v+25,u-24:u+25]
            if not (np.isfinite(ss).all() and np.isfinite(ee).all() and (ee>0).all() and np.isfinite(ww).all() and (ww>0).all()):
                rejected+=1;continue
            bg=np.median(ss[:,ann],axis=1)
            row=[u,v,float(wt[j]),float(distance[j])]
            for w in weights:
                raw=np.sum(ss*w,axis=(1,2))*FAC
                local=np.sum((ss-bg[:,None,None])*w,axis=(1,2))*FAC
                sigma=np.sqrt(np.sum((ee*w)**2,axis=(1,2)))*FAC
                row.extend([*raw,*local,*sigma])
            records.append(row)
        arr=np.asarray(records,float).reshape(-1,28)
        np.savez_compressed(a.out/'blank_vectors.npz',records=arr,columns=np.array(['x','y','wht','nearest_catalog_pix']+[f'{diam}_{kind}_{b}' for diam in ('032','048') for kind in ('raw','local','err_quadrature') for b in BANDS]))
        report['blank_pilot']={'n':len(arr),'rejected_stamp_support':rejected,'nearest_catalog_min_arcsec':1.,'apertures':{}}
        if len(arr)>10:
            for offset,diam in [(4,'032'),(16,'048')]:
                raw=arr[:,offset:offset+4];local=arr[:,offset+4:offset+8];sigma=arr[:,offset+8:offset+12]
                med=np.median(local,axis=0);mad=1.4826*np.median(np.abs(local-med),axis=0)
                norm=local/sigma
                # Raw covariance and normalized residual covariance, not assumed Gaussian.
                report['blank_pilot']['apertures'][diam]={'local_flux_median_njy':med.tolist(),'robust_sigma_njy':mad.tolist(),'raw_flux_median_njy':np.median(raw,axis=0).tolist(),'median_err_quadrature_njy':np.median(sigma,axis=0).tolist(),'robust_sigma_of_local_over_err':(1.4826*np.median(np.abs(norm-np.median(norm,axis=0)),axis=0)).tolist(),'correlation_local_over_err':np.corrcoef(norm,rowvar=False).tolist(),'correlation_local_flux':np.corrcoef(local,rowvar=False).tolist()}
        print('Blank vectors',len(arr),flush=True)
        # Independent catalogue aperture checks on native same-index stamps.
        cc=[]
        w=weights[0]
        for row in sorted(controls,key=lambda z:z[2]):
            _,xf,yf=row[:3];u,v=int(round(xf)),int(round(yf))
            if not (24<=u<nx-24 and 24<=v<ny-24):continue
            ss=np.array([np.asarray(im[v-24:v+25,u-24:u+25],float) for im in sci]);ee=np.array([np.asarray(im[v-24:v+25,u-24:u+25],float) for im in err])
            if not (np.isfinite(ss).all() and np.isfinite(ee).all() and (ee>0).all()):continue
            bg=np.median(ss[:,ann],axis=1)
            # Fractional center, compare raw and local to catalog aperture flux.
            w=CircularAperture((24+xf-u,24+yf-v),.16/SCALE).to_mask(method='exact').to_image((49,49))
            raw=np.sum(ss*w,axis=(1,2))*FAC;local=np.sum((ss-bg[:,None,None])*w,axis=(1,2))*FAC
            sig=np.sqrt(np.sum((ee*w)**2,axis=(1,2)))*FAC
            cc.append([*row,*raw,*local,*sig])
        control=np.asarray(cc,float).reshape(-1,35)
        np.savez_compressed(a.out/'catalog_controls.npz',records=control)
        report['control_pilot']={'n':len(control),'columns':'ID,x,y; four bands each f,new_e,raw_catalog_aper_flux,raw_catalog_aper_error,total_catalog_aper_flux,recovered_raw,recovered_local,recovered_ERR_quadrature'}
        if len(control):
            with np.errstate(invalid='ignore',divide='ignore'):
                for key,ratio in [('raw_over_catalog',control[:,23:27]/control[:,11:15]),('local_over_catalog',control[:,27:31]/control[:,11:15]),('ERR_quadrature_over_catalog_aper_error',control[:,31:35]/control[:,15:19]),('total_over_raw_catalog_flux',control[:,19:23]/control[:,11:15])]:
                    report['control_pilot'][key]={b:stats(ratio[:,i]) for i,b in enumerate(BANDS)}
    # PSF encircled energy under the stated aperture diameter assumption.
    with fits.open(a.zk/'F444W_catalog_update/psf_F444W_003.fits',memmap=True) as h:
        ps=np.asarray(h[0].data,float)
        report['psf_pilot']={'sum':float(ps.sum()),'negative_pixels':int((ps<0).sum()),'encircled_energy':{str(d):float((ps*CircularAperture(((ps.shape[1]-1)/2,(ps.shape[0]-1)/2),d/(2*SCALE)).to_mask(method='exact').to_image(ps.shape)).sum()/ps.sum()) for d in (.32,.48,.70,1.,1.4)}}
    json_write(a.out/'depth_pilot.json',report)
    print('DONE preliminary only:',a.out,flush=True)

if __name__=='__main__':main()
