"""Compare original Zhen-Kai v13 F444W mosaics with selected MAST i2d patches.
Small FITS sections only. All 59 tested locations are kept, including detected
controls, and no candidate identity is changed based on nearby peaks.
"""
import argparse,json,os
from pathlib import Path
from contextlib import ExitStack
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_area,proj_plane_pixel_scales
from . import empirical_pm_recovery as s2
from . import refine_pm_recovery as s3
from .audit_real_reference_failures import aperture

ROOT=s2.ROOT
NAMES={"sci":"F444W_psf_matched_F444W_SCI_v13.fits",
       "bkgsub":"F444W_psf_matched_F444W_SCI_v13_bkgsub.fits",
       "wht":"F444W_psf_matched_F444W_WHT_v13.fits"}
def find(root,name):
    hits=sorted({p.resolve() for p in root.rglob(name) if p.is_file()})
    if len(hits)!=1:raise RuntimeError(f"Expected unique {name}: {hits}")
    return hits[0]
def image_hdu(h):
    z=[x for x in h if isinstance(x,(fits.PrimaryHDU,fits.ImageHDU,fits.CompImageHDU))
       and len(getattr(x,"shape",()) or ())==2 and min(x.shape)>100000]
    if len(z)!=1:raise ValueError("Expected one original large mosaic HDU")
    return z[0]
def get_stamp(h,w,ra,dec,half=1.3):
    x,y=w.all_world2pix(ra,dec,0)
    if not np.isfinite([x,y]).all():raise ValueError("Invalid WCS position")
    pix=float(np.sqrt(proj_plane_pixel_area(w))*3600)
    if not .029<pix<.031:raise ValueError("Wrong original v13 pixel scale")
    r=int(np.ceil(half/pix));xc,yc=int(round(float(x))),int(round(float(y)))
    x0,x1=xc-r,xc+r+1;y0,y1=yc-r,yc+r+1
    if min(x0,y0)<0 or x1>h.shape[1] or y1>h.shape[0]:raise ValueError("Outside mosaic")
    im=np.asarray(h.section[y0:y1,x0:x1],float)
    return im,float(x)-x0,float(y)-y0,pix
def measure(im,x,y,pix):
    yy,xx=np.indices(im.shape);r=np.hypot(xx-x,yy-y)*pix
    good=np.isfinite(im);ann=good&(r>=.7)&(r<=1.)
    if ann.sum()<100:raise ValueError("No background")
    bg=float(np.median(im[ann]))
    sr=(pix/206264.806247)**2
    result={}
    for rad in (.15,.30,.50):
        core=r<=rad
        result[f"ap{int(rad*100):03d}"]=float(np.sum(im[core]-bg)*sr*1e12) if good[core].all() else np.nan
    result["local_bg"]=bg
    result["local_rms"]=float(s2.mad(im[ann]))
    return result
def main(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    a.out.mkdir(parents=True,exist_ok=True)
    _,sites,work=s3.load_stage2(a.phase2,a.phase1)
    actual=pd.read_csv(a.followup/"real_candidate_astrometry.csv")
    actual=actual[(actual.band_second=="F356W")&actual.outcome.isin(
      ["REF_MISSING_OR_AMBIGUOUS","SECOND_MISSING","MATCHED_BELOW_NOMINAL_THRESHOLD","NOMINAL_PM_LEAD"])]
    rows=sites[(sites.kind=="candidate")&(sites.status=="TESTED")].merge(
        actual[["candidate_id","catalog_flux444_ujy","outcome"]],on="candidate_id",validate="one_to_one")
    if len(rows)!=59:raise ValueError(f"Expected 59 real-source records, got {len(rows)}")
    paths={k:find(a.root,v) for k,v in NAMES.items()}
    (a.out/"inputs.json").write_text(json.dumps({k:str(p) for k,p in paths.items()},indent=2))
    output=[]
    with ExitStack() as st:
        hs={k:image_hdu(st.enter_context(fits.open(p,memmap=True,lazy_load_hdus=True))) for k,p in paths.items()}
        ws={k:WCS(h.header).celestial for k,h in hs.items() if k!="wht"}
        for k in ws:
            if hs[k].shape!=(115593,109890):raise ValueError("Unexpected original mosaic shape")
            if hs[k].header.get("BUNIT","").strip()!="MJy/sr":raise ValueError("Unverified science units")
        if hs["wht"].shape!=hs["sci"].shape:raise ValueError("WHT shape mismatch")
        # WHT is sampled in its own WCS, never assumed pixel-aligned.
        ws["wht"]=WCS(hs["wht"].header).celestial
        for start in range(0,len(rows),10):
            group=rows.iloc[start:start+10]
            fig,axes=plt.subplots(len(group),3,figsize=(9,2.65*len(group)),squeeze=False)
            for ax,row in zip(axes,group.itertuples(index=False)):
                rec=dict(candidate_id=int(row.candidate_id),outcome=row.outcome,
                         catalog_flux_ujy=row.catalog_flux444_ujy,ref_file=row.ref_file)
                try:
                    p,_=s3.patches_for_site(row,work)
                    for rad in (.15,.30,.50):rec[f"mast_ap{int(rad*100):03d}"]=aperture(p,np.zeros(2),rad)
                    x,y=p.xy(np.zeros(2));h=int(np.ceil(1.3/p.pix))
                    x0,x1=max(0,int(x)-h),min(p.clean.shape[1],int(x)+h+1)
                    y0,y1=max(0,int(y)-h),min(p.clean.shape[0],int(y)+h+1)
                    mast=np.where(p.valid,p.clean,np.nan)[y0:y1,x0:x1]
                    stamps=[(mast,x-x0,y-y0,"MAST i2d")]
                    for k in ("sci","bkgsub"):
                        im,cx,cy,pix=get_stamp(hs[k],ws[k],row.ra_deg,row.dec_deg)
                        rec.update({k+"_"+key:value for key,value in measure(im,cx,cy,pix).items()})
                        stamps.append((im,cx,cy,k))
                    w,xw,yw,_=get_stamp(hs["wht"],ws["wht"],row.ra_deg,row.dec_deg)
                    rec["wht_center"]=float(w[int(round(yw)),int(round(xw))])
                    for panel,(im,cx,cy,label) in zip(ax,stamps):
                        med=np.nanmedian(im);sd=s2.mad(im.ravel())
                        if not np.isfinite(sd) or sd<=0:sd=1e-6
                        panel.imshow(im,origin="lower",cmap="gray",vmin=med-3*sd,vmax=med+8*sd)
                        panel.plot(cx,cy,"+",color="lime",ms=10)
                        panel.set_title(f"{row.candidate_id} {label}",fontsize=9)
                        panel.set_xticks([]);panel.set_yticks([])
                    rec["status"]="TESTED"
                except Exception as ex:
                    rec.update(status="UNKNOWN",reason=repr(ex))
                    for panel in ax:panel.set_axis_off()
                output.append(rec)
                print(row.candidate_id,rec["status"],flush=True)
            fig.tight_layout();fig.savefig(a.out/f"mosaic_comparison_{start//10+1}.png",dpi=140);plt.close(fig)
            pd.DataFrame(output).to_csv(a.out/"mosaic_comparison.csv",index=False)
    d=pd.DataFrame(output)
    (a.out/"summary.json").write_text(json.dumps(dict(n_input=len(rows),n_tested=int(d.status.eq("TESTED").sum()),
        notes=["Original v13 SCI and bkgsub mosaics, each at its own WCS coordinate.",
        "Aperture fluxes are signed and not EE corrected; not catalog Kron remeasurements.",
        "Visual morphologies and independent visits required before classifying an artifact.",
        "A selected i2d nondetection does not establish absence in the original catalog mosaic."]),indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT/"Zhenkai")
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--followup",type=Path,default=ROOT/"Dave125_PM_real_followup")
    p.add_argument("--out",type=Path,default=ROOT/"Dave125_PM_mosaic_comparison")
    main(p.parse_args())
