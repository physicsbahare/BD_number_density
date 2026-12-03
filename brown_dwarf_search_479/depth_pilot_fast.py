"""I/O-efficient equivalent of depth_pilot.py: one sequential strip pass per map.
Same seed, parent-catalog stage checks, center sampling and final blank choice.
Pilot measurements only, not native SEP or final footprint. Per-map compact caches.
"""
import argparse, json, hashlib, os, time, warnings
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
from photutils.aperture import CircularAperture
from catalog_audit import rules, stats, BANDS
from depth_pilot import SCALE, FAC, CORR, aperture_weights

VERSION='strip-pilot-v2'
HALF=24
SHAPE=(115593,109890)
CORR_BY_APER=[[1.48,1.49,2.74,2.42],[1.71,1.75,3.15,2.68],[2.,2.06,3.58,3.],[2.37,2.45,4.08,3.37],[2.72,2.91,4.62,3.63]]

def clean_json(x):
    if isinstance(x,dict): return {k:clean_json(v) for k,v in x.items()}
    if isinstance(x,(list,tuple)): return [clean_json(v) for v in x]
    if isinstance(x,(float,np.floating)) and not np.isfinite(x): return None
    return x

def json_write(p,obj):
    with p.open('x') as f: json.dump(clean_json(obj),f,indent=2,default=str,allow_nan=False)

def digest(*arrays):
    h=hashlib.sha256()
    for arr in arrays:
        arr=np.ascontiguousarray(arr); h.update(str(arr.shape).encode());h.update(str(arr.dtype).encode());h.update(arr.tobytes())
    return h.hexdigest()

def map_pass(path,ext,kind,x,y,sx,sy,active,weights,control_weights,nblank,ann,cache,chunk_rows):
    """Read each raw FITS float32 stripe with a 24-row halo. No mmap point faults."""
    st=path.stat()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        with fits.open(path,memmap=True,lazy_load_hdus=True) as h:
            z=h[ext];hdr=z.header;offset=int(z.fileinfo()['datLoc'])
            ny,nx=int(hdr['NAXIS2']),int(hdr['NAXIS1'])
            if (ny,nx)!=SHAPE or hdr['BITPIX']!=-32 or hdr.get('BSCALE',1)!=1 or hdr.get('BZERO',0)!=0:
                raise ValueError(f'Unsupported FITS layout: {path}')
    if st.st_size<offset+ny*nx*4: raise IOError(f'Truncated scientific payload: {path}')
    key=VERSION+repr((str(path),st.st_size,st.st_mtime_ns,offset,kind,nblank))+digest(x,y,sx,sy,active,control_weights)
    if cache.exists():
        with np.load(cache,allow_pickle=False) as c:
            if str(c['key'].item())!=key: raise ValueError(f'Stale cache {cache}; use new run directory')
            result={k:c[k] for k in ('center','valid','first','second')}
        print('CACHE',path.name,flush=True);return result
    center=np.full(len(x),np.nan);valid=np.zeros(len(sx),bool)
    first=np.full((len(sx),2),np.nan);second=first.copy()
    po=np.argsort(y,kind='stable');py=y[po]
    so=np.flatnonzero(active);so=so[np.argsort(sy[so],kind='stable')];sty=sy[so]
    tick=-1;started=time.monotonic();bytes_read=0
    print('START',path.name,'centers',len(x),'active stamps',len(so),flush=True)
    with path.open('rb',buffering=0) as f:
        if hasattr(os,'posix_fadvise'):
            try: os.posix_fadvise(f.fileno(),offset,ny*nx*4,os.POSIX_FADV_SEQUENTIAL)
            except OSError: pass
        for y0 in range(0,ny,chunk_rows):
            y1=min(ny,y0+chunk_rows)
            p0,p1=np.searchsorted(py,[y0,y1]);s0,s1=np.searchsorted(sty,[y0,y1])
            if p0==p1 and s0==s1: continue
            lo=max(0,y0-HALF);hi=min(ny,y1+HALF)
            f.seek(offset+lo*nx*4)
            block=np.fromfile(f,dtype='>f4',count=(hi-lo)*nx)
            if len(block)!=(hi-lo)*nx: raise IOError(f'Short read {path} rows {lo}:{hi}')
            bytes_read+=block.nbytes;block=block.reshape(hi-lo,nx)
            ii=po[p0:p1];center[ii]=block[y[ii]-lo,x[ii]]
            for j in so[s0:s1]:
                u,v=int(sx[j]),int(sy[j]); stamp=block[v-lo-HALF:v-lo+HALF+1,u-HALF:u+HALF+1]
                if stamp.shape!=(49,49) or not np.isfinite(stamp).all(): continue
                if kind!='SCI' and not (stamp>0).all(): continue
                valid[j]=True
                if kind=='WHT': continue
                stamp=np.asarray(stamp,float)
                ws=weights if j<nblank else [control_weights[j-nblank]]
                bg=np.median(stamp[ann]) if kind=='SCI' else 0.
                for k,w in enumerate(ws):
                    if kind=='SCI':
                        first[j,k]=np.sum(stamp*w)*FAC
                        second[j,k]=np.sum((stamp-bg)*w)*FAC
                    else:
                        first[j,k]=np.sqrt(np.sum((stamp*w)**2))*FAC
            pct=int(100*y1/ny)//10
            if pct>tick:
                tick=pct
                print(f'  {path.name}: {100*y1/ny:5.1f}% rows; {bytes_read/1e9:.2f} GB read; {time.monotonic()-started:.1f}s',flush=True)
            del block
    result=dict(center=center,valid=valid,first=first,second=second)
    tmp=cache.with_suffix('.tmp')
    with tmp.open('wb') as f: np.savez(f,key=key,**result)
    os.replace(tmp,cache)
    print('FINISHED',path.name,flush=True)
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--project',type=Path,required=True)
    p.add_argument('--zk',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--points',type=int,default=80000)
    p.add_argument('--blank',type=int,default=2400)
    p.add_argument('--chunk-rows',type=int,default=1024)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    if a.chunk_rows<64 or a.points<=0 or a.blank<=0: raise ValueError('invalid sampling parameters')
    if (a.out/'depth_pilot.json').exists():
        print('Already complete:',a.out,flush=True);return
    rng=np.random.default_rng(20261203479)
    nbpath=a.zk/'F444W_catalog_update/JWST_photometry_v13_F444W_detection_NTHU.ipynb'
    nb=json.loads(nbpath.read_text())
    cells=[{'cell':i,'type':c.get('cell_type'),'source':''.join(c.get('source',[]))} for i,c in enumerate(nb.get('cells',[]))]
    nbout=a.out/'notebook_sources.json'; nbhash=hashlib.sha256(nbpath.read_bytes()).hexdigest()
    if not nbout.exists(): json_write(nbout,{'sha256':nbhash,'cells':cells})
    elif json.loads(nbout.read_text())['sha256']!=nbhash: raise ValueError('Notebook changed; use a new output directory')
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
    report['io_method']=VERSION
    report['correction_factors_by_aperture']=dict(zip(['032','048','070','100','140'],CORR_BY_APER))
    report['correction_factors_note']='Original CORR vector applies only to .32 arcsec; pilot aperture errors are uncorrected.'
    report['aperture_assumption']='Native diameters .32 and .48 verified; integer blank centers, fractional aperture weights, annulus 15-23; diagnostic rather than native SEP.'
    report['unit_assumption']='SCI nJy/pixel from PIXAR_SR; notebook uses ERR squared as variance in same grid; empirical calibration still pending.'
    ny,nx=SHAPE
    x=rng.integers(0,nx,a.points);y=rng.integers(0,ny,a.points)
    distance,_=tree.query(np.column_stack([x,y]),k=1,workers=4)
    del tree
    isolated=(distance>1/SCALE)&(x>=HALF)&(y>=HALF)&(x<nx-HALF)&(y<ny-HALF)
    candidates=np.flatnonzero(isolated)
    nblank=len(candidates)
    ctrl=np.asarray(sorted(controls,key=lambda z:z[2]),float).reshape(-1,23)
    cx=np.rint(ctrl[:,1]).astype(int);cy=np.rint(ctrl[:,2]).astype(int)
    edge=(cx>=HALF)&(cy>=HALF)&(cx<nx-HALF)&(cy<ny-HALF)
    ctrl=ctrl[edge];cx=cx[edge];cy=cy[edge]
    sx=np.concatenate((x[candidates],cx));sy=np.concatenate((y[candidates],cy))
    weights=[aperture_weights(.32),aperture_weights(.48)]
    control_weights=np.array([CircularAperture((HALF+r[1]-u,HALF+r[2]-v),.16/SCALE).to_mask(method='exact').to_image((49,49)) for r,u,v in zip(ctrl,cx,cy)]).reshape(-1,49,49)
    yy,xx=np.mgrid[-24:25,-24:25];ann=(xx*xx+yy*yy>=15**2)&(xx*xx+yy*yy<=23**2)
    cache=a.out/'map_cache';cache.mkdir(exist_ok=True)
    active=np.ones(len(sx),bool)
    wt=map_pass(a.zk/'F444W_psf_matched_F444W_WHT_v13.fits',0,'WHT',x,y,sx,sy,active,weights,control_weights,nblank,ann,cache/'WHT.npz',a.chunk_rows)
    validw=np.isfinite(wt['center'])&(wt['center']>0)
    # Inactive blanks cannot enter the original common-center sample.
    active[:nblank]=validw[candidates]
    sci=[];err=[]
    for b in BANDS:
        for kind,ls in [('SCI',sci),('ERR',err)]:
            path=a.zk/f'{b}_psf_matched_F444W_{kind}_v13.fits'
            ext=1 if b=='F444W' and kind=='SCI' else 0
            ls.append(map_pass(path,ext,kind,x,y,sx,sy,active,weights,control_weights,nblank,ann,cache/f'{b}_{kind}.npz',a.chunk_rows))
    sc=np.column_stack([im['center'] for im in sci]);er=np.column_stack([im['center'] for im in err])
    valid=np.isfinite(sc)&np.isfinite(er)&(er>0);common=valid.all(1)&validw
    area=nx*ny*(SCALE/3600)**2
    def area_row(mask):
        q=float(mask.mean());return {'n':int(mask.sum()),'area_deg2':area*q,'mc_se_deg2':area*np.sqrt(q*(1-q)/len(mask))}
    report['sampled_coverage']={'n_points':a.points,'bounding_rectangle_deg2':area,'per_band':{b:area_row(valid[:,i]) for i,b in enumerate(BANDS)},'F444W_WHT':area_row(validw),'fourband_intersection':area_row(common),'fourband_without_WHT':area_row(valid.all(1)),'science_zero_but_valid':{b:int((valid[:,i]&(sc[:,i]==0)).sum()) for i,b in enumerate(BANDS)},'definition':'finite SCI including zeros, finite positive ERR in each band and positive F444W WHT; point centers only, no masks or aperture support; sampled equal pixel area'}
    print('Sampled coverage',report['sampled_coverage']['fourband_intersection'],flush=True)
    ix=np.flatnonzero(common&isolated);ix=rng.choice(ix,min(a.blank,len(ix)),replace=False);ix=ix[np.argsort(y[ix])]
    stamp_ix=np.searchsorted(candidates,ix)
    good=wt['valid'][stamp_ix].copy()
    for im in sci+err:good&=im['valid'][stamp_ix]
    rejected=int((~good).sum());ix=ix[good];j=stamp_ix[good]
    blocks=[x[ix],y[ix],wt['center'][ix],distance[ix]]
    for k in (0,1):
        blocks.extend([np.column_stack([im['first'][j,k] for im in sci]),np.column_stack([im['second'][j,k] for im in sci]),np.column_stack([im['first'][j,k] for im in err])])
    arr=np.column_stack(blocks).reshape(-1,28)
    np.savez_compressed(a.out/'blank_vectors.npz',records=arr,columns=np.array(['x','y','wht','nearest_catalog_pix']+[f'{diam}_{kind}_{b}' for diam in ('032','048') for kind in ('raw','local','err_quadrature') for b in BANDS]))
    report['blank_pilot']={'n':len(arr),'rejected_stamp_support':rejected,'nearest_catalog_min_arcsec':1.,'apertures':{}}
    if len(arr)>10:
        for offset,diam in [(4,'032'),(16,'048')]:
            raw=arr[:,offset:offset+4];local=arr[:,offset+4:offset+8];sigma=arr[:,offset+8:offset+12]
            med=np.median(local,axis=0);mad=1.4826*np.median(np.abs(local-med),axis=0);norm=local/sigma
            report['blank_pilot']['apertures'][diam]={'local_flux_median_njy':med.tolist(),'robust_sigma_njy':mad.tolist(),'raw_flux_median_njy':np.median(raw,axis=0).tolist(),'median_err_quadrature_njy':np.median(sigma,axis=0).tolist(),'robust_sigma_of_local_over_err':(1.4826*np.median(np.abs(norm-np.median(norm,axis=0)),axis=0)).tolist(),'correlation_local_over_err':np.corrcoef(norm,rowvar=False).tolist(),'correlation_local_flux':np.corrcoef(local,rowvar=False).tolist()}
    print('Blank vectors',len(arr),flush=True)
    j=np.arange(nblank,len(sx));good=np.ones(len(j),bool)
    for im in sci+err:good&=im['valid'][j]
    j=j[good]
    control=np.column_stack([ctrl[good],np.column_stack([im['first'][j,0] for im in sci]),np.column_stack([im['second'][j,0] for im in sci]),np.column_stack([im['first'][j,0] for im in err])]).reshape(-1,35)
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
