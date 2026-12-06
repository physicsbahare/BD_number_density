"""Targeted detector-level reality check of Dave candidates.
Select candidates before CAL photometry, from frozen morphology and old real
reference failures. Use F444W CAL products belonging to original program 1727
observations; different detector exposures, not necessarily different epochs.
Bound remote downloads; all missing or untested products remain unknown.
Small native SCI/ERR/DQ sections; signed aperture flux and empirical noise.
No source is classified or removed automatically.
"""
import argparse,json,sys,subprocess,shutil,traceback,os
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from urllib.parse import quote

def mad(z):
    z=np.asarray(z,float);z=z[np.isfinite(z)]
    return float(1.4826*np.median(abs(z-np.median(z)))) if len(z)>=10 else np.nan
def log(s):print(s,flush=True)
def load_index(root):
    d={}
    for path,dirs,files in os.walk(root):
        dirs[:]=[k for k in dirs if k not in (".git","__pycache__","cal_env","exact_repo")]
        for n in files:
            if n.endswith("_cal.fits"):d.setdefault(n,Path(path)/n)
    return d
def get_product(name,uri,index,cache,budget):
    if name in index and index[name].is_file():return index[name]
    p=cache/name
    if p.is_file():return p
    if budget[0]<=0:raise RuntimeError("Remote CAL budget exhausted")
    if shutil.disk_usage(cache).free<10*1024**3:raise RuntimeError("Free disk below 10 GiB")
    budget[0]-=1
    temp=p.with_suffix(".part")
    url="https://mast.stsci.edu/api/v0.1/Download/file/?uri="+quote(uri,safe=":/")
    subprocess.run(["curl","--fail","--location","--silent","--show-error","--retry","2","--connect-timeout","30","--max-time","600","--output",str(temp),url],check=True)
    if temp.stat().st_size<1024**2 or temp.stat().st_size%2880:raise ValueError("Invalid downloaded CAL size")
    temp.replace(p);index[name]=p
    return p

def measure(h,w,r,gallery=None):
    sc,er,dq=h["SCI"],h["ERR"],h["DQ"]
    x,y=w.invert(float(r.ra_deg),float(r.dec_deg))
    x,y=float(np.asarray(x).squeeze()),float(np.asarray(y).squeeze())
    if not np.isfinite([x,y]).all() or not (0<=x<sc.shape[1] and 0<=y<sc.shape[0]):
        return dict(status="OUTSIDE_DETECTOR")
    sr=float(sc.header.get("PIXAR_SR",h[0].header.get("PIXAR_SR",np.nan)))
    if not 0<sr<1e-10 or sc.header.get("BUNIT","").strip()!="MJy/sr":
        raise ValueError("Unverified CAL flux units")
    pix=np.sqrt(sr)*206264.806247
    if not .045<pix<.08:raise ValueError("Unexpected F444W CAL sampling")
    xc,yc=int(round(x)),int(round(y));rad=32
    x0,x1=max(0,xc-rad),min(sc.shape[1],xc+rad+1)
    y0,y1=max(0,yc-rad),min(sc.shape[0],yc+rad+1)
    sl=np.s_[y0:y1,x0:x1]
    im=np.asarray(sc.section[sl],float);err=np.asarray(er.section[sl],float);bits=np.asarray(dq.section[sl],np.uint32)
    valid=np.isfinite(im)&np.isfinite(err)&(err>0)&((bits&31)==0)
    yy,xx=np.indices(im.shape);cx,cy=x-x0,y-y0
    dd=np.hypot(xx-cx,yy-cy);core=dd<=3.;ann=(dd>=6.)&(dd<=10.)
    rec=dict(status="MEASURED",x_detector=x,y_detector=y,pixel_scale_arcsec=pix,
             dq_center=int(bits[yc-y0,xc-x0]),n_core_pixels=int(core.sum()),
             n_bad_core_pixels=int((core&~valid).sum()),core_dq_or=int(np.bitwise_or.reduce(bits[core])) if core.any() else -1)
    if gallery is not None:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        try:
            xlo,xhi=max(0,int(round(cx))-11),min(im.shape[1],int(round(cx))+12)
            ylo,yhi=max(0,int(round(cy))-11),min(im.shape[0],int(round(cy))+12)
            p=im[ylo:yhi,xlo:xhi];v=valid[ylo:yhi,xlo:xhi]
            med=np.median(p[v]) if v.any() else 0.;sig=mad(p[v])
            if not np.isfinite(sig) or sig<=0:sig=1e-9
            fig,axs=plt.subplots(1,2,figsize=(5.6,2.8))
            axs[0].imshow(np.arcsinh((p-med)/sig),origin="lower",cmap="gray",interpolation="nearest",vmin=np.arcsinh(-3),vmax=np.arcsinh(15))
            axs[1].imshow(~v,origin="lower",cmap="gray",interpolation="nearest")
            for ax in axs:
                ax.plot(cx-xlo,cy-ylo,"r+",ms=8);ax.set_xticks([]);ax.set_yticks([])
            axs[0].set_title("Native CAL SCI");axs[1].set_title("Invalid / masked")
            fig.suptitle(gallery.stem,fontsize=8);fig.tight_layout();fig.savefig(gallery,dpi=105);plt.close(fig)
        except Exception as exc:rec["gallery_error"]=repr(exc)
    # An edge-truncated or masked aperture is unknown, never a nondetection.
    if min(cx,cy,im.shape[1]-1-cx,im.shape[0]-1-cy)<11 or not valid[core].all() or (ann&valid).sum()<50:
        return rec|dict(status="MASKED_OR_EDGE")
    bg=np.median(im[ann&valid]);flux=float(np.sum(im[core]-bg)*sr*1e12)
    formal=float(np.sqrt(np.sum(err[core]**2))*sr*1e12)
    # Nonoverlapping approximate blank apertures with same radius; reject
    # obvious bright contaminants robustly, not through a target-based fit.
    blank=[]
    for cy2 in range(10,im.shape[0]-10,7):
        for cx2 in range(10,im.shape[1]-10,7):
            if np.hypot(cx2-cx,cy2-cy)<13:continue
            d=np.hypot(xx-cx2,yy-cy2);c=d<=3.;a=(d>=6.)&(d<=10.)&valid
            if valid[c].all() and a.sum()>=50:
                blank.append(float(np.sum(im[c]-np.median(im[a]))*sr*1e12))
    noise=mad(blank);sigma=max(formal,noise) if np.isfinite(noise) else np.nan
    cat=float(r.f_F444W)/1000
    # The catalog is total flux and this is a radius-three-pixel aperture.
    # Use half the catalog flux as an explicitly approximate conservative
    # point-source proxy, not an exact EE-corrected detection threshold.
    # A position offset or extended structure can invalidate this proxy.
    peak=float(np.max(im[core]-bg));positive=np.maximum(im[core]-bg,0).sum()
    rec.update(aperture_flux_ujy=flux,formal_error_ujy=formal,blank_error_ujy=noise,
               n_blank=len(blank),adopted_error_ujy=sigma,aperture_snr=flux/sigma if sigma>0 else np.nan,
               catalog_flux_ujy=cat,aperture_fraction_catalog=flux/cat,expected_half_flux_snr=.5*cat/sigma if sigma>0 else np.nan,
               peak_fraction_positive_core=peak/positive if positive>0 else np.nan)
    rec["strong_fixed_position_discrepancy"]=bool(sigma>0 and .5*cat/sigma>=10 and flux+3*sigma<.5*cat)
    return rec

def main(a):
    a.out.mkdir(parents=True,exist_ok=True)
    sys.path[:0]=[str(a.repo/"src"),str(a.repo),str(a.repo/"first26"),str(a.repo/"scripts")]
    from pm86 import archive
    from stdatamodels import asdf_in_fits
    d=pd.read_csv(a.evidence)
    if len(d)!=125 or d.candidate_id.nunique()!=125:raise ValueError("Wrong Dave roster")
    prior=pd.read_csv(a.prior)
    failures=set(prior.loc[(prior.band_second=="F356W")&(prior.outcome=="REF_MISSING_OR_AMBIGUOUS"),"candidate_id"])
    priority=d[d.locus_status.eq("BELOW")|d.spike_beats_psf.eq(True)|d.candidate_id.isin(failures|{387132,1651050,423357})].copy()
    priority["priority"]=np.where(priority.candidate_id.isin({387132,1651050,423357}),0,np.where(priority.candidate_id.isin(failures),1,2))
    priority=priority.sort_values(["priority","mag_F444W"])
    plan=pd.read_csv(a.plan)
    plan=plan[plan.program.astype(str).eq("1727")&plan.candidate_id.isin(priority.candidate_id)]
    raw=pd.read_csv(a.metadata).drop_duplicates("obs_id")
    c=priority.set_index("candidate_id")
    cache=a.out/"downloads";cache.mkdir(exist_ok=True)
    gallery=a.out/"cal_cutouts";gallery.mkdir(exist_ok=True)
    index=load_index(a.root);budget=[a.max_downloads]
    counts={int(i):0 for i in priority.candidate_id};seen=set();rows=[];product_rows=[]
    # Each observation is processed once; prioritise known movers and old
    # reference failures. Include every target covered by the chosen product.
    priority_map=priority.set_index("candidate_id").priority.to_dict()
    order=plan.groupby("obs_id").candidate_id.agg(lambda ids:min(priority_map[int(i)] for i in ids)).sort_values(kind="stable")
    for obs in order.index:
        targets=list(dict.fromkeys(plan.loc[plan.obs_id==obs,"candidate_id"]))
        targets=[i for i in targets if counts[int(i)]<a.per_target]
        if not targets:continue
        try:
            products=archive._get_products_with_retry(raw[raw.obs_id.eq(obs)])
            products=products[products.productFilename.str.contains(r"_nrc[ab]long_cal\.fits$",regex=True,na=False)].drop_duplicates("productFilename")
            if products.empty:raise ValueError("No long-channel CAL product list")
        except Exception as e:
            product_rows.append(dict(obs_id=obs,status="PRODUCT_QUERY_FAILED",reason=repr(e)))
            continue
        products=products.assign(local=products.productFilename.isin(index)).sort_values(["local","productFilename"],ascending=[False,True])
        for r in products.itertuples(index=False):
            name=str(r.productFilename);uri=str(r.dataURI)
            todo=[i for i in targets if counts[int(i)]<a.per_target and (int(i),name) not in seen]
            if not todo:break
            rec=dict(obs_id=obs,filename=name,status="UNKNOWN")
            if name not in index and not (cache/name).exists() and budget[0]<=0:
                rec["reason"]="DOWNLOAD_BUDGET_EXHAUSTED";product_rows.append(rec);continue
            try:
                p=get_product(name,uri,index,cache,budget)
                with fits.open(p,memmap=False,lazy_load_hdus=True) as h:
                    if str(h[0].header.get("FILTER","")).upper()!="F444W" or str(h[0].header.get("PROGRAM","")).lstrip("0")!="1727":
                        raise ValueError("Wrong filter/program")
                    with asdf_in_fits.open(h) as af:
                        w=af.tree["meta"]["wcs"]
                        for i in todo:
                            seen.add((int(i),name))
                            rec0=dict(candidate_id=int(i),obs_id=obs,filename=name,mjd=h[0].header.get("EXPSTART"),detector=h[0].header.get("DETECTOR"))
                            try:v=measure(h,w,c.loc[i],gallery/(str(i)+"_"+name+".png"))
                            except Exception as e:v=dict(status="UNKNOWN",reason=repr(e))
                            rows.append(rec0|v)
                            if v["status"]=="MEASURED":counts[int(i)]+=1
                rec["status"]="READ"
            except Exception as e:rec["reason"]=repr(e)
            product_rows.append(rec)
            pd.DataFrame(rows).to_csv(a.out/"cal_measurements.csv",index=False)
            pd.DataFrame(product_rows).to_csv(a.out/"cal_product_audit.csv",index=False)
            log(f"CAL {name}: {rec['status']}; remote budget {budget[0]}")
    q=pd.DataFrame(rows)
    summary=[]
    for i in priority.candidate_id:
        g=q[q.candidate_id.eq(i)] if len(q) else pd.DataFrame()
        z=g[g.status.eq("MEASURED")] if len(g) else pd.DataFrame()
        summary.append(dict(candidate_id=int(i),n_cal_attempted=len(g),n_cal_measured=len(z),
            n_cal_positive_ge5=int((z.aperture_snr>=5).sum()) if len(z) else 0,
            n_cal_strong_discrepancy=int(z.strong_fixed_position_discrepancy.eq(True).sum()) if len(z) else 0,
            n_cal_masked_or_edge=int(g.status.eq("MASKED_OR_EDGE").sum()) if len(g) else 0,
            evidence_status="MEASURED_MULTIPLE_CAL" if len(z)>=2 else "INSUFFICIENT_CAL"))
    pd.DataFrame(summary).to_csv(a.out/"cal_candidate_summary.csv",index=False)
    pd.DataFrame(product_rows).to_csv(a.out/"cal_product_audit.csv",index=False)
    (a.out/"summary.json").write_text(json.dumps(dict(n_priority=len(priority),n_with_two_cal=sum(s["n_cal_measured"]>=2 for s in summary),
        max_downloads=a.max_downloads,download_attempts=a.max_downloads-budget[0],notes=[
        "F444W CAL from COSMOS-Web program 1727, original observation-level product lists.",
        "Different CAL exposures may share epoch; catalog total flux vs approximate half-flux aperture proxy.",
        "Fixed-position nondetection does not establish artifact; check offsets, morphology, background and DQ.",
        "Unknown and masked products never treated as nondetection. No automatic deletion."]),indent=2))
    log("DETECTOR AUDIT FINISHED")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--root",type=Path,default=Path("/mnt/E_202/JWST"))
    p.add_argument("--metadata",type=Path,required=True)
    p.add_argument("--plan",type=Path,required=True)
    p.add_argument("--evidence",type=Path,required=True)
    p.add_argument("--prior",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--max-downloads",type=int,default=80)
    p.add_argument("--per-target",type=int,default=3)
    a=p.parse_args()
    if a.max_downloads<0 or a.per_target<2:p.error("Invalid budget")
    main(a)
