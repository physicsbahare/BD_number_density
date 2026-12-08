#!/usr/bin/env python3
"""01C: catalog-masked local depth pilot on four v13 PSF-matched mosaics.
No downloads/injections. Distinct from dated-epoch depth. Read small patches
only; never load full SCI/ERR images. Fixed F444W circular PSF proxy, not a
final validated empirical PSF or a catalog detection-completeness estimate.
"""
import argparse, hashlib, json, sys, traceback, zipfile
from pathlib import Path
from contextlib import ExitStack
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from pm_footprint import local_pm_sensitivity as p1
from pm_footprint import refine_pm_recovery as s3
from pm_footprint import audit_red_pm_recovery as s4

BANDS=("F115W","F150W","F277W","F444W")
SEED=20261208
def need(v,msg):
    if not v:raise ValueError(msg)
def say(s):print(s,flush=True)
def mad(v):return float(1.482602218505602*np.median(np.abs(v-np.median(v))))
def ab(s):return float(23.9-2.5*np.log10(5*s))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def xy(ra,dec):
    x,y=p1.lambert(ra,dec);return np.column_stack([x,y])*206264.80624709636
def sample_sites(grid,spacing,cap):
    pos=xy(grid.ra_deg,grid.dec_deg)
    cells=np.floor(pos/spacing).astype(int)
    q=grid[["ra_deg","dec_deg"]].copy();q["cell_x"]=cells[:,0];q["cell_y"]=cells[:,1]
    rng=np.random.default_rng(SEED)
    rows=[]
    for (i,j),g in q.groupby(["cell_x","cell_y"],sort=True):
        r=g.iloc[rng.integers(len(g))];rows.append(dict(cell_x=int(i),cell_y=int(j),ra_deg=float(r.ra_deg),dec_deg=float(r.dec_deg),grid_points=len(g)))
    d=pd.DataFrame(rows)
    if cap and len(d)>cap:
        d=d.iloc[np.sort(rng.choice(len(d),cap,replace=False))]
    return d.reset_index(drop=True)
def source_index(cat):
    with fits.open(cat,memmap=True) as h:
        q=h[1];need(q.header["NAXIS2"]==3280023,"Wrong parent catalog")
        ra=np.asarray(q.data["RA"],dtype=float);de=np.asarray(q.data["Dec"],dtype=float)
        mag=np.asarray(q.data["mag_F444W"],dtype=float)
    ok=np.isfinite(ra)&np.isfinite(de)&(ra>=0)&(ra<360)&(de>=-90)&(de<=90)
    # Mask all catalog sources, with larger exclusion for bright objects.
    # These are pilot exclusion radii, not morphological selections.
    r=np.full(len(mag),.45)
    # Negative/sentinel magnitudes are not evidence of bright sources.
    good=np.isfinite(mag)&(mag>0)
    r[good&(mag<24)]=.8
    r[good&(mag<21)]=1.8
    r[good&(mag<18)]=4.
    return cKDTree(xy(ra[ok],de[ok])),r[ok],int(ok.sum())
def wcs_match(w,other,shape):
    ny,nx=shape
    xx=np.array([0,nx-1,0,nx-1,(nx-1)/2]);yy=np.array([0,0,ny-1,ny-1,(ny-1)/2])
    rr,dd=w.all_pix2world(xx,yy,0);u,v=other.all_world2pix(rr,dd,0,quiet=True)
    return np.isfinite(u+v).all() and np.max(np.hypot(u-xx,v-yy))<.2
# Fingerprints of the reviewed private 01C2 output; no source IDs published.
WCS_AUDIT_HASHES={
    "summary.json":"60f7ebf396cc4786ceb5331714c8f2ff1d0a7575236e6f19e351157ddf9c8380",
    "headers.json":"bb21a2b25d2752980220d5b98b74330c35ec082414842efd14efd54b1d14b31f",
    "source_checks_PRIVATE.csv":"8ee85699ac1fb11fb15360628db4e22e4050c3da9219404dd22e3decf12e0052",
    "mapping_offsets_PRIVATE.csv":"6d5777774991f8db8517838c6fc2113a8ae219580b6214cc5ddba3f11dc19679",
    "site_hypothesis_summary.csv":"4604728c29cfa51f5f33d9e0fbc76ab297cc4753fefaece8c12ed240bcc8872c",
}
def load_wcs_audit(folder):
    need(folder is not None,"Reviewed 01C2 audit directory is required")
    for name,sha in WCS_AUDIT_HASHES.items():
        need(digest(folder/name)==sha,"WCS audit fingerprint mismatch: "+name)
    a=json.loads((folder/"summary.json").read_text())
    need(a["status"]=="AUDIT_COMPLETE","Invalid WCS audit")
    records={h["filter"]:h for h in json.loads((folder/"headers.json").read_text())}
    need(set(records)==set(BANDS),"Incomplete WCS headers")
    return records
def verify_science_wcs(path,sc,w,record):
    need(str(path.resolve())==str(Path(record["path"]).resolve()),"Science path differs from reviewed audit")
    need(path.stat().st_size==record["file_bytes"] and list(sc.shape)==record["shape"],"Science size or shape differs from reviewed audit")
    old=WCS(fits.Header.fromstring(record["wcs"],sep="\n"),relax=True).celestial
    need(wcs_match(old,w,sc.shape),"Science WCS changed since reviewed audit")
def corrected_wcs(native,reference,shape,band):
    # Correct only the empirically established constant CRPIX translation.
    out=native.deepcopy()
    if band=="F444W":
        need(wcs_match(reference,out,shape),"Reference WCS mismatch")
    else:
        need(np.allclose(reference.wcs.crpix-native.wcs.crpix,[44052.,51230.],rtol=0,atol=1e-6),"Unexpected CRPIX shift")
        out.wcs.crpix=reference.wcs.crpix.copy()
        need(wcs_match(reference,out,shape),"Corrected WCS does not match reference")
    return out
def scalar(v):
    return float(np.asarray(v).item())
def payload_info(path,hdu):
    # For a regular uncompressed 2-D image, BITPIX and NAXIS describe
    # the stored (unpadded) data payload. Never memmap a truncated payload.
    head=hdu.header
    need(head.get("NAXIS")==2 and not head.get("ZIMAGE",False),"Expected regular 2D FITS image")
    need(head.get("PCOUNT",0)==0 and head.get("GCOUNT",1)==1,"Unexpected FITS group format")
    fi=hdu.fileinfo()
    need(fi is not None and fi.get("datLoc") is not None,"Missing FITS data offset")
    size=path.stat().st_size
    end=int(fi["datLoc"])+int(np.prod(hdu.shape,dtype=np.int64))*abs(int(head["BITPIX"]))//8
    padded=int(fi["datLoc"])+int(fi["datSpan"])
    state="TRUNCATED_PAYLOAD" if size<end else "PAYLOAD_OK_PADDING_SHORT" if size<padded else "PAYLOAD_PRESENT"
    return dict(path=str(path),file_bytes=size,payload_end_bytes=end,padded_end_bytes=padded,status=state,bunit=str(head.get("BUNIT","")))
def verify_wht_from_reference(sc,wh,w,grid_path):
    # Revalidate the exact WHT/SCI pixel-index pairing against archived
    # positive weights on the frozen 12-arcsec reference grid.
    g=pd.read_csv(grid_path,usecols=["ra_deg","dec_deg","wht"])
    g=g[np.isfinite(g.wht)&(g.wht>0)].reset_index(drop=True)
    need(len(g)==48022,"Unexpected frozen positive-WHT grid")
    ids=np.random.default_rng(SEED).choice(len(g),size=1024,replace=False)
    q=g.iloc[ids]
    x,y=w.all_world2pix(q.ra_deg.to_numpy(),q.dec_deg.to_numpy(),0,quiet=True)
    need(np.isfinite(x+y).all(),"Reference WHT coordinate error")
    ix=np.rint(x).astype(int);iy=np.rint(y).astype(int)
    ny,nx=sc.shape
    need(np.all((ix>=0)&(ix<nx)&(iy>=0)&(iy<ny)),"Reference WHT pixel outside mosaic")
    order=np.argsort(iy)
    actual=np.asarray(wh.data[iy[order],ix[order]],float)
    expected=q.wht.to_numpy(float)[order]
    need(np.isfinite(actual).all() and np.allclose(actual,expected,rtol=1e-6,atol=0),"Frozen WHT values do not match SCI pixel coordinates")
    return len(ids)
def inspect_pair(sc,er,sw,ew,allow,label):
    need(sc.shape==er.shape,label+" shape mismatch")
    if ew is None:
        need(allow,label+" ERR has no celestial WCS; same-index alignment needs explicit verification")
        alignment="SAME_INDEX_ASSUMED_EXPLICITLY"
    else:
        need(wcs_match(sw,ew,sc.shape),label+" WCS mismatch")
        alignment="WCS_MATCH"
    # Do not infer flux units from filenames. FITS headers must support conversion.
    units=[str(h.header.get("BUNIT","")).strip().replace(" ","") for h in (sc,er)]
    need(units==["MJy/sr","MJy/sr"],label+" SCI/ERR units need verification: "+str(units))
    return alignment
def measure_site(sc,er,wh,w,site,tree,radii,pix,sr,k,n,half,rng):
    cx,cy=w.all_world2pix(site.ra_deg,site.dec_deg,0,quiet=True)
    need(np.isfinite(cx+cy),"Invalid WCS at site")
    cx,cy=int(round(scalar(cx))),int(round(scalar(cy)));rad=k.shape[0]//2
    rr=int(np.ceil(half/pix));ny,nx=sc.shape
    x0,x1=max(0,cx-rr),min(nx,cx+rr+1);y0,y1=max(0,cy-rr),min(ny,cy+rr+1)
    need(x1-x0>2*rad+1 and y1-y0>2*rad+1,"Site outside image")
    # Sliced reads on the memmapped arrays. No full-mosaic conversion.
    im=np.asarray(sc.data[y0:y1,x0:x1],float)
    err=None if er is None else np.asarray(er.data[y0:y1,x0:x1],float)
    valid=np.isfinite(im)
    if err is not None:valid&=np.isfinite(err)&(err>0)
    else:need(wh is not None,"Empirical-only measurement requires WHT mask")
    if wh is not None:
        wt=np.asarray(wh.data[y0:y1,x0:x1]);valid&=np.isfinite(wt)&(wt>0)
    # Shared proposal seed across bands; fixed uniform proposals per cutout.
    xx=rng.integers(rad,x1-x0-rad,n);yy=rng.integers(rad,y1-y0-rad,n)
    ra,de=w.all_pix2world(xx+x0,yy+y0,0)
    pos=xy(ra,de);neighbors=tree.query_ball_point(pos,4.+rad*pix*np.sqrt(2))
    flux=[];formal=[];used=[];reject=dict(masked_catalog=0,invalid_pixels=0,overlap=0)
    for i,(x,y) in enumerate(zip(xx,yy)):
        near=neighbors[i]
        if len(near) and np.any(np.linalg.norm(tree.data[near]-pos[i],axis=1)<=radii[near]+rad*pix*np.sqrt(2)):
            reject["masked_catalog"]+=1;continue
        sl=np.s_[y-rad:y+rad+1,x-rad:x+rad+1]
        if not valid[sl].all():reject["invalid_pixels"]+=1;continue
        if any(abs(x-u)<=2*rad and abs(y-v)<=2*rad for u,v in used):
            reject["overlap"]+=1;continue
        f=float(np.sum(im[sl]*k)*sr*1e12)
        e=float(np.sqrt(np.sum((err[sl]*k)**2))*sr*1e12) if err is not None else np.nan
        if not np.isfinite(f) or (err is not None and (not np.isfinite(e) or e<=0)):reject["invalid_pixels"]+=1;continue
        used.append((x,y));flux.append(f);formal.append(e)
    rec=dict(n_proposals=n,n_valid=len(flux),**reject,status="INSUFFICIENT_BLANK_POSITIONS")
    if len(flux)>=64:
        v=np.array(flux);emp=mad(v);fo=float(np.median(formal)) if err is not None else np.nan
        if emp>0 and np.isfinite(emp):
            adopted=max(emp,fo) if np.isfinite(fo) else emp
            med=float(np.median(v))
            rec.update(status="PILOT_MEASURED",depth_method="MAX_EMPIRICAL_FORMAL" if err is not None else "EMPIRICAL_ONLY",
                       empirical_sigma_ujy=emp,formal_sigma_ujy=fo,adopted_sigma_ujy=adopted,
                       empirical_depth_5sigma_ab=ab(emp),formal_depth_5sigma_ab=ab(fo) if np.isfinite(fo) else np.nan,
                       median_flux_ujy=med,positive_tail_fraction=float(np.mean(v-med>5*emp)),depth_5sigma_ab=ab(adopted),empirical_to_formal=emp/fo if np.isfinite(fo) else np.nan)
    return rec,[(int(x+x0),int(y+y0),f,e) for (x,y),f,e in zip(used,flux,formal)]
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    p=a.plan/"summary.json";s=json.loads(p.read_text())
    need(s["status"]=="PLAN_COMPLETE" and s["grid_points"]==48022 and s["products"]==1040,"Not the reviewed 01B plan")
    grid=pd.read_csv(a.plan/"field_geometry_grid.csv.gz")
    need(len(grid)==48022 and not grid.duplicated(["ra_deg","dec_deg"]).any(),"Grid changed")
    sites=sample_sites(grid,a.spacing,a.max_cells);sites.to_csv(a.out/"site_plan.csv",index_label="site")
    say("Catalog mask index")
    tree,radii,ncat=source_index(a.jwst/"Zhenkai/F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits")
    rows=[];audit=[];raw=[];fileaudit=[];wcsaudit=[]
    records=load_wcs_audit(a.wcs_audit)
    reference_path=a.jwst/"Zhenkai"/"F444W_psf_matched_F444W_SCI_v13.fits"
    with fits.open(reference_path,memmap=True,lazy_load_hdus=True) as refh:
        refsc=p1.hdu(refh,["SCI",0,1]);reference=p1.celestial(refh,refsc)
        verify_science_wcs(reference_path,refsc,reference,records["F444W"])
        need(payload_info(reference_path,refsc)["status"]!="TRUNCATED_PAYLOAD","Reference truncated")
    profile=s3.Profile("F444W","ee")
    for band in BANDS:
        try:
            with ExitStack() as stack:
                base=a.jwst/"Zhenkai"
                def op(kind):
                    p=base/(band+"_psf_matched_F444W_"+kind+"_v13.fits")
                    h=stack.enter_context(fits.open(p,memmap=True,lazy_load_hdus=True))
                    hd=p1.hdu(h,[kind,0,1])
                    info=payload_info(p,hd);fileaudit.append(dict(filter=band,kind=kind,**info))
                    need(info["status"]!="TRUNCATED_PAYLOAD",kind+" incomplete FITS pixel payload")
                    return p,h,hd
                sp,sh,sc=op("SCI")
                need(str(sc.header.get("BUNIT","")).strip().replace(" ","")=="MJy/sr",band+" SCI unit unknown")
                native=p1.celestial(sh,sc)
                verify_science_wcs(sp,sc,native,records[band])
                w=corrected_wcs(native,reference,sc.shape,band)
                wcsaudit.append(dict(filter=band,native_crpix1=float(native.wcs.crpix[0]),native_crpix2=float(native.wcs.crpix[1]),used_crpix1=float(w.wcs.crpix[0]),used_crpix2=float(w.wcs.crpix[1]),mode="NATIVE" if band=="F444W" else "REVIEWED_CRPIX_CORRECTION",audit_sha256=WCS_AUDIT_HASHES["summary.json"]))
                ep=base/(band+"_psf_matched_F444W_ERR_v13.fits")
                err_reason=""
                try:
                    ep,eh,er=op("ERR")
                    try:ew=p1.celestial(eh,er)
                    except ValueError:ew=None
                    alignment=inspect_pair(sc,er,native,ew,False,band)
                    if band!="F444W":alignment="NATIVE_SCI_ERR_HEADER_MATCH_SHARED_CRPIX_CORRECTION"
                except Exception as exc:
                    if band!="F444W":raise
                    # Empirical SCI+WHT route: no formal ERR flux conversion,
                    # no ERR-based pixel mask and no silent unit assumption.
                    err_reason=repr(exc);er=None;alignment="ERR_NOT_USED"
                    say(band+" empirical-only: "+err_reason)
                scales=np.asarray(proj_plane_pixel_scales(w))*3600;pix=float(np.sqrt(np.prod(scales)))
                need(.025<pix<.035 and max(scales)/min(scales)<1.1,"Unexpected pixel geometry")
                sr_geom=(pix/206264.80624709636)**2
                sr=float(sc.header.get("PIXAR_SR",sh[0].header.get("PIXAR_SR",sr_geom)))
                need(0<sr and abs(sr/sr_geom-1)<.1,"Pixel solid angle mismatch")
                wh=None;wm="ERR_POSITIVE_ONLY"
                if band=="F444W":
                    wp,hh,wh=op("WHT");need(wh.shape==sc.shape,"WHT shape mismatch")
                    try:ww=p1.celestial(hh,wh)
                    except ValueError:ww=None
                    if ww is None:
                        ncheck=verify_wht_from_reference(sc,wh,w,a.reference_grid)
                        wm="WHT_FROZEN_GRID_MATCH_"+str(ncheck)
                    else:
                        need(wcs_match(w,ww,sc.shape),"WHT WCS mismatch");wm="WHT_WCS_MATCH"
                rad=max(3,int(np.ceil(3*profile.fwhm/(2.355*pix))));k=s4.filter_kernel(profile,pix,rad)
                # Row order makes sparse disk reads less expensive.
                _,yp=w.all_world2pix(sites.ra_deg.to_numpy(),sites.dec_deg.to_numpy(),0,quiet=True)
                for i in np.argsort(yp):
                    site=sites.iloc[i];rec=dict(site=int(i),filter=band,ra_deg=site.ra_deg,dec_deg=site.dec_deg,cell_x=int(site.cell_x),cell_y=int(site.cell_y),alignment=alignment,mask_type=wm)
                    try:
                        m,v=measure_site(sc,er,wh,w,site,tree,radii,pix,sr,k,a.proposals,a.half_arcsec,np.random.default_rng(np.random.SeedSequence([SEED,int(i)])))
                        rec.update(m);raw.extend(dict(site=int(i),filter=band,x=x,y=y,flux_ujy=f,formal_sigma_ujy=e) for x,y,f,e in v)
                    except Exception as e:rec.update(status="SITE_ERROR",reason=repr(e))
                    rows.append(rec)
                measured=sum(x["status"]=="PILOT_MEASURED" for x in rows if x["filter"]==band)
                audit.append(dict(filter=band,status="PROCESSED" if measured else "NO_VALID_SITES",measured_sites=measured,alignment=alignment,mask_type=wm,pixel_scale_arcsec=pix,pixar_sr=sr,science=str(sp),error=str(ep),err_reason=err_reason,depth_method="MAX_EMPIRICAL_FORMAL" if er is not None else "EMPIRICAL_ONLY"))
        except Exception as e:audit.append(dict(filter=band,status="BLOCKED",reason=repr(e)))
        say(str(audit[-1]))
        pd.DataFrame(rows).to_csv(a.out/"local_depth_sites.csv",index=False)
        pd.DataFrame(audit).to_csv(a.out/"mosaic_audit.csv",index=False)
        pd.DataFrame(fileaudit).to_csv(a.out/"fits_payload_audit.csv",index=False)
        pd.DataFrame(wcsaudit).to_csv(a.out/"wcs_applied.csv",index=False)
    d=pd.DataFrame(rows);pd.DataFrame(raw,columns=["site","filter","x","y","flux_ujy","formal_sigma_ujy"]).to_csv(a.out/"blank_flux_measurements.csv.gz",index=False)
    g=d[d.status.eq("PILOT_MEASURED")].copy() if len(d) else pd.DataFrame()
    if len(g):
        g.groupby(["filter","depth_method"]).agg(n_sites=("depth_5sigma_ab","size"),median_empirical_depth_ab=("empirical_depth_5sigma_ab","median"),median_depth_ab=("depth_5sigma_ab","median"),p16_depth_ab=("depth_5sigma_ab",lambda x:x.quantile(.16)),p84_depth_ab=("depth_5sigma_ab",lambda x:x.quantile(.84)),median_noise_ratio=("empirical_to_formal","median")).reset_index().to_csv(a.out/"mosaic_depth_pilot_summary.csv",index=False)
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(6,4),layout="constrained")
        for i,b in enumerate(BANDS):
            q=g[g["filter"]==b]
            if len(q):ax.scatter(np.full(len(q),i)+np.random.default_rng(SEED+i).uniform(-.12,.12,len(q)),q.depth_5sigma_ab,s=12,alpha=.6);ax.plot([i-.2,i+.2],[q.depth_5sigma_ab.median()]*2,c="black")
        ax.set_xticks(range(4),BANDS);ax.set_ylabel("Point-source 5-sigma depth (AB)")
        fig.savefig(a.out/"v13_depth_pilot.png",dpi=200);plt.close(fig)
    summary=dict(status="PILOT_COMPLETE" if len(g)==4*len(sites) else "PILOT_PARTIAL" if len(g) else "NO_VALID_DEPTH",gate="HOLD_FOR_REVIEW",sites=len(sites),catalog_mask_sources=ncat,processed_filters=[r["filter"] for r in audit if r["status"]=="PROCESSED"],measured_site_filter_pairs=len(g),expected_site_filter_pairs=4*len(sites),empirical_only_filters=[r["filter"] for r in audit if r.get("depth_method")=="EMPIRICAL_ONLY"],
        plan_sha256=digest(p),wcs_audit_sha256=WCS_AUDIT_HASHES["summary.json"],notes=["Reviewed 01C2 CRPIX shift is applied in memory to the three blue science WCS only after path/size/header checks; original FITS unchanged. Blue ERR paired by matching original SCI/ERR header and shape; physical ERR alignment remains a pilot assumption.","PSF-matched native v13 coadds, not independent epochs.","F444W EE proxy shared across matched images; actual empirical PSF validation pending.","Pilot catalog masks 0.45/0.8/1.8/4 arcsec; not segmentation masks, bright/extended residuals possible.","No morphology cut or new SED fitting. Missing WHT in blue bands uses finite SCI and positive ERR; final footprint QC required.","One randomly chosen grid site per sampled cell; not an area-complete map or completeness.","For F444W, empirical SCI+WHT depth may be reported separately if ERR is not validated; no units assumed for ERR.","Only full pixel payloads accepted; missing FITS padding is logged separately.","No downloads or injections."])
    (a.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n");say(json.dumps(summary,indent=2))
def self_test():
    need(abs(ab(.02)-26.4)<1e-10,"AB conversion")
    need(abs(mad(np.array([-1.,0.,1.]))-1.482602218505602)<1e-12,"MAD")
    q=pd.DataFrame({"ra_deg":[150.12,150.12001,150.16],"dec_deg":[2.2,2.2,2.2]})
    need(len(sample_sites(q,120,1))==1,"site cap")
    need(scalar(np.array(1.25))==1.25 and int(round(scalar(np.array(2.8))))==3,"Scalar WCS conversion")
    from astropy.wcs import WCS
    w=WCS(naxis=2);w.wcs.crpix=[101,101];w.wcs.cdelt=[-.03/3600,.03/3600];w.wcs.crval=[150.12,2.2];w.wcs.ctype=["RA---TAN","DEC--TAN"]
    shifted=w.deepcopy();shifted.wcs.crpix=w.wcs.crpix-np.array([44052.,51230.])
    repaired=corrected_wcs(shifted,w,(201,201),"F115W")
    need(wcs_match(w,repaired,(201,201)) and not wcs_match(w,shifted,(201,201)),"CRPIX correction test")
    ra,de=w.all_pix2world(100,100,0)
    site=type("Site",(),dict(ra_deg=scalar(ra),dec_deg=scalar(de)))()
    rng=np.random.default_rng(42);image=rng.normal(size=(201,201));weights=np.ones_like(image)
    im=type("HDU",(),dict(data=image,shape=image.shape))()
    wh=type("HDU",(),dict(data=weights,shape=weights.shape))()
    tree=cKDTree(np.array([[1e8,1e8]]))
    kernel=np.array([[0.,-1.,0.],[-1.,4.,-1.],[0.,-1.,0.]])
    rec,values=measure_site(im,None,wh,w,site,tree,np.array([.45]),.03,2e-14,kernel,512,2.,np.random.default_rng(43))
    need(rec["status"]=="PILOT_MEASURED" and rec["depth_method"]=="EMPIRICAL_ONLY" and np.isnan(rec["formal_sigma_ujy"]),"Empirical-only synthetic patch test")
    rec2,_=measure_site(im,wh,None,w,site,tree,np.array([.45]),.03,2e-14,kernel,512,2.,np.random.default_rng(43))
    need(rec2["status"]=="PILOT_MEASURED" and rec2["depth_method"]=="MAX_EMPIRICAL_FORMAL","Formal+empirical synthetic patch test")
    say("01C helper and synthetic WCS/patch tests passed")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--plan",type=Path);p.add_argument("--out",type=Path);p.add_argument("--jwst",type=Path,default=Path("/mnt/E_202/JWST"));p.add_argument("--spacing",type=float,default=120);p.add_argument("--max-cells",type=int,default=48);p.add_argument("--proposals",type=int,default=4096);p.add_argument("--half-arcsec",type=float,default=15);p.add_argument("--reference-grid",type=Path,default=Path("/mnt/E_202/JWST/Dave125_PM_revision/reference_grid.csv.gz"));p.add_argument("--wcs-audit",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    else:
        if not a.plan or not a.wcs_audit or not a.out or a.out.exists() or a.spacing<=0 or a.max_cells<0 or a.proposals<128 or a.half_arcsec<4:p.error("Invalid input or output exists")
        code=0
        try:self_test();main(a)
        except Exception:
            traceback.print_exc();code=1;a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
        finally:
            sys.stdout.flush();sys.stderr.flush()
            target=a.out/"review_completeness01c.zip"
            with zipfile.ZipFile(target,"w",zipfile.ZIP_DEFLATED) as z:
                for f in sorted(a.out.iterdir()):
                    if f.is_file() and (f.suffix in {".csv",".json",".png",".txt"} or f.name.endswith(".csv.gz")):z.write(f,f.name)
                log=Path(str(a.out)+".log")
                if log.is_file():z.write(log,"run.log")
            say("REVIEW_ZIP="+str(target))
        raise SystemExit(code)
