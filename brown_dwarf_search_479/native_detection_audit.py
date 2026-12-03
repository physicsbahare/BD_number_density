"""Read-only validation of cutout extraction on real catalog sources.
Reuse the existing image bank, not the protected 479 sample. Reconstruct the
original bright-star detection mask on its small patch, and inventory noise
provenance. Local variance contrast is a diagnostic, NOT a shot-noise model.
"""
import argparse,json,os,re,hashlib,csv,warnings
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy import units as u
from skimage.morphology import binary_dilation,disk
from dust_extinction.parameter_averages import G23
import injection_pilot as ip
from bds_selection import measured_selection
from depth_pilot_fast import clean_json

APERS=['032','048','070','100','140']
WAVE=np.array([11542.608442048,15007.438586148,27617.398037931,44043.150837738])
def quant(v):
    v=np.asarray(v,float);v=v[np.isfinite(v)]
    return {'n':len(v),'p16_p50_p84':np.percentile(v,[16,50,84]).tolist() if len(v) else None}
def write(path,data):
    with path.open('x') as f:json.dump(clean_json(data),f,indent=2,allow_nan=False,default=str)
def patch(path,ext,x0,x1,y0,y1):
    # Use explicit contiguous row segments, no full-image array or float conversion.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        with fits.open(path,memmap=True,lazy_load_hdus=True) as h:
            z=h[ext];hdr=z.header;off=int(z.fileinfo()['datLoc'])
            ny,nx=int(hdr['NAXIS2']),int(hdr['NAXIS1'])
            if hdr['BITPIX']!=-32 or (ny,nx)!=ip.SHAPE or hdr.get('BSCALE',1)!=1 or hdr.get('BZERO',0)!=0:
                raise ValueError('unsupported layout '+str(path))
    out=np.empty((y1-y0,x1-x0),np.float32)
    with path.open('rb',buffering=0) as f:
        for i,y in enumerate(range(y0,y1)):
            f.seek(off+4*(y*nx+x0))
            v=np.fromfile(f,dtype='>f4',count=x1-x0)
            if len(v)!=x1-x0:raise IOError('short row '+str(path))
            out[i]=v
    return out
def star_audit(zk,out):
    x0,x1,y0,y1=16500,19500,66000,69000
    bkg=patch(zk/'F444W_psf_matched_F444W_SCI_v13_bkgsub.fits',0,x0,x1,y0,y1)
    wht=patch(zk/'F444W_psf_matched_F444W_WHT_v13.fits',0,x0,x1,y0,y1)
    avg,var,sn,mask=ip.det_image(bkg,wht)
    # Original notebook cells 12-16: high-threshold star segment, dilate,
    # manual rectangle, dilate again. Only detection image was masked.
    obj,seg=ip.sep.extract(np.ascontiguousarray(sn,np.float32),100.,minarea=5,filter_kernel=ip.KERNEL,deblend_nthresh=32,deblend_cont=1.,clean=True,segmentation_map=True)
    if not len(obj):raise ValueError('bright star not recovered')
    j=int(np.argmax(obj['npix']))
    temp=binary_dilation(seg==j+1,disk(10))
    temp[1550:1800,1300:1550]=True
    temp=binary_dilation(temp,disk(100))
    common=np.isfinite(wht)&(wht>0)
    for b in ip.BANDS:
        for kind in ('SCI','ERR'):
            p=zk/f'{b}_psf_matched_F444W_{kind}_v13.fits'
            z=patch(p,1 if b=='F444W' and kind=='SCI' else 0,x0,x1,y0,y1)
            common&=np.isfinite(z)
            if kind=='ERR':common&=z>0
            print('STAR PATCH',b,kind,flush=True)
    np.savez_compressed(out/'bright_star_mask.npz',mask=temp,common=common,x0=x0,y0=y0)
    return {'patch_bounds_xyxy':[x0,x1,y0,y1],'n_high_threshold_objects':len(obj),'largest_segment_npix':int(obj[j]['npix']),'star_centroid_global_xy':[float(obj[j]['x']+x0),float(obj[j]['y']+y0)],'mask_pixels':int(temp.sum()),'mask_common_pixels':int((temp&common).sum()),'mask_common_area_deg2':float((temp&common).sum()*(.03/3600)**2),'note':'Original star detection-image mask; geometric intersection only, no extra aperture halo.'}
def provenance(zk):
    results={};files=[]
    for p in zk.glob('F*psf_matched_F444W*v13*.fits'):
        try:
            with fits.open(p,memmap=True,lazy_load_hdus=True) as h:
                hh=h[0].header
                # Preserve relevant primary and science headers separately.
                hs=[hh]
                if p.name=='F444W_psf_matched_F444W_SCI_v13.fits':hs.append(h[1].header)
                results[p.name]=[{k:str(v) for k,v in head.items() if re.search(r'GAIN|EXPT|EFFEX|TEXPT|PHOT|BUNIT|VAR|DRIZ|WHT|RNOISE|READNOIS|HISTORY|COMMENT|NCOMB|CAL_VER|CRDS|PIXAR',str(k),re.I)} for head in hs]
        except Exception as e:results[p.name]={'error':str(e)}
    for root,dirs,names in os.walk(zk):
        dirs[:]=[d for d in dirs if d not in ('.git','__pycache__')]
        for name in names:
            if re.search(r'poisson|var_rnoise|var_flat|exptime|exposure|effex|(^|[_-])exp([_.-]|map)|gain|context|(^|[_-])ctx[_\\.]',name,re.I):
                p=Path(root)/name
                if p.is_file():files.append({'path':str(p),'bytes':p.stat().st_size})
    return {'headers':results,'possible_auxiliary_files':files,'scope':str(zk),'note':'Filename/header inventory only; no gain or exposure conversion assumed.'}
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['bank','zk','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    ip.sep.set_extract_pixstack(50000000)
    if hasattr(ip.sep,'set_sub_object_limit'):ip.sep.set_sub_object_limit(10000)
    _,ee=ip.ee_model(a.zk)
    with np.load(a.bank,allow_pickle=False) as z:
        xy=z['xy'];bank={k:z[k] for k in [b+'_'+t for b in ip.BANDS for t in ('SCI','ERR')]+['WHT','BKG']}
    report={'status':'REAL_CONTROL_VALIDATION_NOT_FINAL_COMPLETENESS','positions':len(xy),'source_noise':'Variance contrasts in native ERR are diagnostic only; no gain assumption or shot-noise simulation adopted.'}
    report['noise_provenance']=provenance(a.zk)
    write(a.out/'noise_provenance.json',report['noise_provenance'])
    report['bright_star']=star_audit(a.zk,a.out)
    write(a.out/'bright_star.json',report['bright_star'])
    # One catalog pass; exclude frozen selection members by its reproduced rule.
    cat=a.zk/'F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits'
    rows=[];position=[];allcoords=[];allindices=[]
    with fits.open(cat,memmap=True) as h:
        t=h[1].data
        if len(t)!=3280023:raise ValueError('parent mismatch')
        for start in range(0,len(t),100000):
            z=t[start:start+100000];coords=np.column_stack([z['x'],z['y']]);ok=np.isfinite(coords).all(1)
            allcoords.append(coords[ok]);allindices.append(start+np.flatnonzero(ok))
        coords=np.concatenate(allcoords);ind=np.concatenate(allindices);del allcoords,allindices
        tree=cKDTree(coords)
        ext=G23(Rv=3.1);noise=[];counts={'catalog_in_inner55':0,'protected_excluded':0,'matched':0,'unmatched':0,'ambiguous':0,'measurement_errors':0}
        seen=set();errors=[]
        for i,(X,Y) in enumerate(xy):
            sci=np.array([bank[b+'_SCI'][i] for b in ip.BANDS]);err=np.array([bank[b+'_ERR'][i] for b in ip.BANDS])
            avg,var,sn,mask=ip.det_image(bank['BKG'][i],bank['WHT'][i]);obj,seg=ip.extract(sn)
            candidates=tree.query_ball_point([X,Y],55.)
            for ci in candidates:
                ix=int(ind[ci]);q=t[ix];ID=int(q['ID'])
                if ID in seen:continue
                seen.add(ID)
                cf=np.array([q['f_'+b] for b in ip.BANDS],float);ce=np.array([q['new_e_'+b] for b in ip.BANDS],float)
                if measured_selection(cf,ce,bool(q['use_phot']==1)):
                    counts['protected_excluded']+=1;continue
                counts['catalog_in_inner55']+=1
                cx,cy=coords[ci]-[X,Y]+100
                if not len(obj):counts['unmatched']+=1;continue
                ds=np.hypot(obj['x']-cx,obj['y']-cy);j=int(np.argmin(ds))
                if ds[j]>2:counts['unmatched']+=1;continue
                # Mutual nearest and unique <=2px association, no label tuning.
                global_det=np.array([obj['x'][j]+X-100,obj['y'][j]+Y-100])
                near=tree.query_ball_point(global_det,2.)
                if len(near)!=1 or near[0]!=ci or (ds<=2).sum()!=1:
                    counts['ambiguous']+=1;continue
                counts['matched']+=1
                try:
                    x,y,df,de,cor,blend,iso,low,artifact=ip.det_phot(obj,seg,j,avg,var,mask,ee)
                    ebv=float(q['EBV']);dered=np.array([1/ext.extinguish(w*u.AA,Ebv=ebv) for w in WAVE])
                    f,e=ip.aperture_all(sci,err,np.zeros((201,201)),np.zeros(4),x,y,dered)
                    with np.errstate(divide='ignore',invalid='ignore'):
                        bp=bool(np.isfinite(f[2,3]) and f[2,3]>10**((31.4-26)/2.5) and 0<f[2,3]/f[0,3]<1.14)
                    quality=not(low or artifact or bp);ap=0
                    for k,d in enumerate(ip.DIAM):
                        if quality and 2*np.sqrt(iso/np.pi)/(1.2 if blend[k] else 1)>d:ap=k
                    truthcor=np.array([q[f'TOTAL_CORR_APER_{d}_LW'] for d in APERS],float)
                    row={'position':i,'id':ID,'offset_pix':float(ds[j]),'catalog_m444':float(q['mag_F444W']),'catalog_snr444':float(cf[3]/ce[3]),'use_phot_catalog':int(q['use_phot']),'use_phot_cutout':int(quality),'low_catalog':int(q['low_snr_flag']),'low_cutout':int(low),'badpixel_catalog':int(q['bad_pixel_lw_flag']),'badpixel_cutout':int(bp),'artifact_catalog':int(q['artifacts_near_badpixels_flag']),'artifact_cutout':int(artifact),'aper_catalog':float(q['use_aper']),'aper_cutout':float(ip.DIAM[ap]),'iso_catalog':float(q['iso_area']),'iso_cutout':float(iso)}
                    with np.errstate(divide='ignore',invalid='ignore'):
                        for k,d in enumerate(APERS):row['cor_ratio_'+d]=float(cor[k]/truthcor[k])
                        for k,b in enumerate(ip.BANDS):
                            row['f_ratio_'+b]=float(f[ap,k]*cor[ap]/cf[k]);row['e_ratio_'+b]=float(e[ap,k]*cor[ap]*ip.CORR[ap,k]/ce[k])
                    rows.append(row)
                    # Source aperture vs nearby isolated aperture variance contrast.
                    # Use true catalog position and the same local ERR convention.
                    if not (q['use_phot']==1 and np.isfinite(ce[3]) and ce[3]>0 and cf[3]/ce[3]>8):continue
                    if len(tree.query_ball_point(coords[ci],12.))!=1:continue
                    raw,er=ip.aperture_all(sci,err,np.zeros((201,201)),np.zeros(4),cx,cy,dered)
                    controls=[]
                    for angle in np.arange(8)*np.pi/4:
                        xx=cx+20*np.cos(angle);yy=cy+20*np.sin(angle)
                        if not (25<xx<175 and 25<yy<175):continue
                        if tree.query([xx+X-100,yy+Y-100])[0]<12:continue
                        _,ec=ip.aperture_all(sci,err,np.zeros((201,201)),np.zeros(4),xx,yy,dered)
                        controls.append(ec[0]**2)
                    if len(controls)<3:continue
                    bg=np.nanmedian(np.array(controls),axis=0)
                    noise.append([i,ID,*raw[0],*er[0]**2,*bg,len(controls)])
                except Exception as e:
                    counts['measurement_errors']+=1;errors.append({'id':ID,'position':i,'error':repr(e)})
            print('CONTROL BANK',i+1,'/',len(xy),'matched',counts['matched'],flush=True)
    if not rows:raise RuntimeError('no matched controls')
    with (a.out/'real_control_rows.csv').open('x') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    report['catalog_match_counts']=counts;report['measurement_errors']=errors[:50]
    report['control_summary']={}
    for label,subset in [('all',rows),('catalog_use_phot', [r for r in rows if r['use_phot_catalog']==1]),('near_threshold', [r for r in rows if r['use_phot_catalog']==1 and 5<r['catalog_snr444']<=15])]:
        summary={'n':len(subset)}
        if subset:
            for k in ['use_phot','low','badpixel','artifact','aper']:
                summary[k+'_agreement']=float(np.mean([np.isclose(r[k+'_catalog'],r[k+'_cutout']) for r in subset]))
            for k in ['offset_pix']+['cor_ratio_'+d for d in APERS]+[t+'_ratio_'+b for t in ('f','e') for b in ip.BANDS]:
                summary[k]=quant([r[k] for r in subset])
        report['control_summary'][label]=summary
    arr=np.asarray(noise,float).reshape(-1,15)
    np.savez_compressed(a.out/'variance_contrast.npz',records=arr,columns=np.array(['position','id']+[t+'_'+b for t in ('flux_njy','source_var_njy2','neighbor_median_var_njy2') for b in ip.BANDS]+['n_neighbors']))
    report['variance_contrast']={}
    for k,b in enumerate(ip.BANDS):
        if len(arr):
            f=arr[:,2+k];v=arr[:,6+k]-arr[:,10+k];bg=arr[:,10+k]
            good=np.isfinite(f)&np.isfinite(v)&np.isfinite(bg)&(f>0)&(bg>0)
            report['variance_contrast'][b]={'n':int(good.sum()),'flux_njy':quant(f[good]),'variance_excess_fraction_of_neighbor':quant(v[good]/bg[good]),'variance_excess_over_flux_njy':quant(v[good]/f[good]),'note':'Nearby variance can vary for reasons other than photon noise; cannot convert to an injection gain from this statistic alone.'}
        else:report['variance_contrast'][b]={'n':0}
    write(a.out/'native_detection_audit.json',report)
    print('DONE',a.out,flush=True)

if __name__=='__main__':main()
