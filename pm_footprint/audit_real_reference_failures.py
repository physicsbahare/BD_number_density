"""Diagnose real F444W nondetections, and isolate 423357 for independent CAL validation.

Read only original Stage-2 patches. Do not reclassify broad-search peaks as
the catalog object, and do not change original injection or PM results.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from . import empirical_pm_recovery as s2
from . import refine_pm_recovery as s3
from . import audit_red_pm_recovery as s4
from .real_candidate_f410m_followup import signed_flux

ROOT=s2.ROOT

def aperture(p,sky,radius):
    yy,xx=np.indices(p.clean.shape)
    q=p.xy(sky)
    d=np.hypot(xx-q[0],yy-q[1])*p.pix
    core=(d<=radius); ann=(d>=.7)&(d<=1.0)
    if not core.any() or p.valid[core].mean()<.95 or (ann&p.valid).sum()<20:
        return np.nan
    bg=np.median(p.clean[ann&p.valid])
    return float(np.sum(p.clean[core&p.valid]-bg)*p.sr*1e12)

def scan(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out=a.out;out.mkdir(parents=True,exist_ok=True)
    _,sites,work=s3.load_stage2(a.phase2,a.phase1)
    r=pd.read_csv(a.followup/"real_candidate_astrometry.csv")
    r=r[(r.band_second=="F356W")&r.outcome.eq("REF_MISSING_OR_AMBIGUOUS")]
    if len(r)!=35 or not r.candidate_id.is_unique:raise ValueError("Expected 35 original reference failures")
    s=sites[sites.kind.eq("candidate")].merge(r[["site","candidate_id","catalog_flux444_ujy","forced_ref_flux_ujy","forced_ref_error_ujy"]],on=["site","candidate_id"],validate="one_to_one")
    if len(s)!=35:raise ValueError("Roster mismatch")
    audit=[];peaks=[]
    for start in range(0,len(s),10):
        g=s.iloc[start:start+10]
        fig,axs=plt.subplots(len(g),2,figsize=(7,2.4*len(g)),squeeze=False)
        for ax,row in zip(axs,g.itertuples(index=False)):
            q=int(row.site);rec=dict(candidate_id=int(row.candidate_id),site=q,ra_deg=row.ra_deg,dec_deg=row.dec_deg,
                catalog_flux444_ujy=row.catalog_flux444_ujy,
                original_forced_flux=row.forced_ref_flux_ujy,original_error=row.forced_ref_error_ujy,
                expected_snr_if_point_source=row.catalog_flux444_ujy/row.forced_ref_error_ujy,
                ref_file=row.ref_file,second_file=row.second_file)
            try:
                p,b=s3.patches_for_site(row,work)
                F=s4.ConsistentFrame(p,s3.Profile("F444W","ee"))
                f,e=signed_flux(F,np.zeros(2))
                if not np.allclose([f,e],[row.forced_ref_flux_ujy,row.forced_ref_error_ujy],rtol=1e-5,atol=1e-8):raise ValueError("Original forced photometry not reproduced")
                z=F.candidates(np.zeros(2),1.0)
                z=sorted(z,key=lambda v:np.linalg.norm(v[0]))
                rec.update(status="TESTED",ap_flux_r015=aperture(p,np.zeros(2),.15),
                    ap_flux_r030=aperture(p,np.zeros(2),.3),ap_flux_r050=aperture(p,np.zeros(2),.5),
                    n_peaks_1arcsec=len(z),n_peaks_030arcsec=sum(np.linalg.norm(v[0])<=.3 for v in z))
                if z:
                    xy,snr,flux=z[0]
                    rec.update(nearest_sep_arcsec=float(np.linalg.norm(xy)),nearest_snr=snr,nearest_flux=flux,nearest_flux_ratio=flux/row.catalog_flux444_ujy)
                for k,(xy,snr,flux) in enumerate(z):
                    peaks.append(dict(candidate_id=row.candidate_id,peak_index=k,east_arcsec=xy[0],north_arcsec=xy[1],snr=snr,flux_ujy=flux))
                # Native pixel cutouts: display catalog location, not the
                # nearest peak as a substitute target. Same sky extent.
                for j,(P,band) in enumerate([(p,"F444W"),(b,"F356W")]):
                    x,y=P.xy(np.zeros(2));h=int(np.ceil(1.25/P.pix))
                    x0,x1=max(0,int(x)-h),min(P.clean.shape[1],int(x)+h+1)
                    y0,y1=max(0,int(y)-h),min(P.clean.shape[0],int(y)+h+1)
                    im=np.where(P.valid,P.clean,np.nan)[y0:y1,x0:x1]
                    med=np.nanmedian(im);sd=s2.mad(im.ravel())
                    ax[j].imshow(im,origin="lower",cmap="gray",vmin=med-2*sd,vmax=med+8*sd)
                    ax[j].plot(x-x0,y-y0,marker="+",c="lime",ms=10,mew=1)
                    if j==0:
                        for xy,_,_ in z:
                            xx,yy=P.xy(xy);ax[j].plot(xx-x0,yy-y0,marker="o",mfc="none",mec="cyan",ms=5)
                    ax[j].set_title(f"{row.candidate_id} {band}",fontsize=9)
                    ax[j].set_xticks([]);ax[j].set_yticks([])
            except Exception as ex:
                rec.update(status="UNKNOWN",reason=repr(ex))
                for v in ax:v.set_axis_off();v.set_title(str(row.candidate_id)+" failed")
            audit.append(rec)
            print(row.candidate_id,rec["status"],rec.get("n_peaks_1arcsec"),flush=True)
        fig.tight_layout();fig.savefig(out/f"reference_failures_{start//10+1}.png",dpi=130);plt.close(fig)
        pd.DataFrame(audit).to_csv(out/"reference_failure_audit.csv",index=False)
        pd.DataFrame(peaks).to_csv(out/"reference_neighbor_peaks.csv",index=False)
    d=pd.DataFrame(audit)
    (out/"summary.json").write_text(json.dumps(dict(n_input=len(r),n_tested=int(d.status.eq("TESTED").sum()),
        notes=["Aperture fluxes are background-subtracted, no EE correction.",
        "Broad-search peaks are diagnostics only, not newly accepted identifications.",
        "Compare cutouts to original custom catalog detection mosaic; source extension, artifacts, absolute WCS, deblending or variability remain possibilities.",
        "No motion classification from nondetection in reference image."]),indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--followup",type=Path,default=ROOT/"Dave125_PM_real_followup")
    p.add_argument("--out",type=Path,default=ROOT/"Dave125_PM_reference_audit")
    scan(p.parse_args())
