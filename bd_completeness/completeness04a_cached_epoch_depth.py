#!/usr/bin/env python3
"""04A: recover dated-image depth evidence from the existing frozen grid/cache.
No MAST downloads, new image files, morphology selection, or reruns of models.
Keep empirical cutout measurements separate from the field-wide ERR proxy.
All sky indices refer to exact stage-1 reconstructed grid + Dave125 roster.
"""
import argparse,hashlib,json,sys,traceback,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from pm_footprint import empirical_pm_recovery as s2
from pm_footprint import refine_pm_recovery as s3
from pm_footprint import audit_red_pm_recovery as s4

BANDS={"F356W","F410M","F444W"}
DAVE={268944,387132,423357,711005,920430,1038406,1651050}
def need(v,msg):
    if not v:raise ValueError(msg)
def say(s):print(s,flush=True)
def js(p,o):p.write_text(json.dumps(o,indent=2,default=str)+"\n")
def depth(e):return 23.9-2.5*np.log10(5*e)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024**2),b""):h.update(b)
    return h.hexdigest()
def forced(frame):
    # Signed linear total flux at exactly the catalog coordinate in THIS
    # image's WCS. Not a moving-source association or independent SED flux.
    p=frame.p;cx,cy=map(float,p.center);x,y=int(round(cx)),int(round(cy));r=frame.rad
    if x-r<0 or y-r<0 or x+r>=p.im.shape[1] or y+r>=p.im.shape[0]:return {}
    sl=np.s_[y-r:y+r+1,x-r:x+r+1]
    if not p.valid[sl].all():return {}
    Y,X=np.mgrid[y-r:y+r+1,x-r:x+r+1]
    P=frame.profile.pixels(X,Y,cx,cy,p.pix)
    K=P-P.mean();den=np.sum(K*P)
    need(np.isfinite(den) and den>0,"Invalid forced kernel")
    K/=den
    f=float(np.sum(K*p.im[sl])*p.sr*1e12)
    e=max(frame.noise,float(np.sqrt(np.sum((K*p.err[sl])**2)))*frame.inflation)*p.sr*1e12
    return dict(stationary_flux_ujy=f,stationary_error_ujy=e,stationary_snr=f/e)
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    s=json.loads((a.templates/"summary.json").read_text())
    need(s["n_templates"]==157472 and s["projects"]["Dave"]["n_candidates"]==7 and s["projects"]["BD212"]["n_candidates"]==212,"Wrong reviewed template run")
    info,rows,pairs,keep,grid,cand,ra,dec=s2.reconstruct(a.phase1)
    _,sites,work=s3.load_stage2(a.phase2,a.phase1)
    ng=len(grid);need(len(ra)==ng+125,"Wrong reconstructed sky indices")
    mask=np.isfinite(grid.wht)&(grid.wht>0)
    need(int(mask.sum())==48022,"Wrong field denominator")
    # Independent frozen 01B product plan, no silent extrapolation.
    plan=pd.read_csv(a.plan/"field_i2d_product_pool.csv",dtype={"program":str})
    need(len(plan)==1040 and plan.obs_id.is_unique,"Wrong field product plan")
    pmap=plan.set_index("obs_id")
    lookup={r["obs_id"]:r for r in rows}
    phot=pd.read_csv(a.photometry/"candidate_signed_photometry_PRIVATE.csv")
    need(phot.groupby("project").size().to_dict()=={"BD212":212,"Dave":7},"Wrong candidate roster")
    d=phot[phot.project=="Dave"].set_index("candidate_id")
    need(set(d.index)==DAVE,"Wrong Dave roster")
    byid={int(cid):ng+i for i,cid in enumerate(cand.candidate_id)}
    for cid,r in d.iterrows():
        i=byid[int(cid)];need(abs(ra[i]-r.ra_deg)<1e-8 and abs(dec[i]-r.dec_deg)<1e-8,"Candidate position mismatch")
    # Exact field noise cache: sigma uses 3x3 ERR + Gaussian PSF approximation,
    # not empirical detection completeness. Retain one column per product.
    errs={};audit=[]
    for i in keep:
        r=rows[i];obs=r["obs_id"];b=r["band"]
        fp=a.phase1/"cache"/(obs+"_"+info["grid_signature"]+".npz")
        z=dict(obs_id=obs,filter=b,program=r["program"],mjd_start=r["t0"],mjd_end=r["t1"])
        try:
            need(obs in pmap.index and pmap.loc[obs,"filter"]==b,"Observation plan mismatch")
            with np.load(fp,allow_pickle=False) as f:ix=f["ix"];e=f["err"]
            need(len(ix)==len(e) and np.issubdtype(ix.dtype,np.integer) and np.all(np.diff(ix)>0) and np.all((ix>=0)&(ix<len(ra))) and np.all(np.isfinite(e)&(e>0)),"Invalid ERR cache")
            v=np.full(len(ra),np.nan,np.float32);v[ix]=e;errs[obs]=v
            z.update(status="PROXY_AVAILABLE",n_points=int(np.isfinite(v[:ng][mask]).sum()),cache=str(fp),sha256=sha(fp))
        except Exception as ex:z.update(status="UNKNOWN",reason=repr(ex))
        audit.append(z)
    pd.DataFrame(audit).to_csv(a.out/"field_proxy_product_audit.csv",index=False)
    need(len(errs)>0,"No valid field cache")
    # Save compact numerical database on server, never put in review ZIP.
    np.savez_compressed(a.out/"field_epoch_ERR_proxy.npz",ra=ra,dec=dec,grid_wht_positive=mask.to_numpy(),**errs)
    output=grid.loc[mask,["ra_deg","dec_deg"]].copy();output.insert(0,"site",np.flatnonzero(mask))
    fstats=[]
    for b in sorted(BANDS):
        aa=[v for k,v in errs.items() if lookup[k]["band"]==b]
        if not aa:continue
        x=np.stack([v[:ng][mask] for v in aa])
        valid=np.isfinite(x);n=valid.sum(axis=0);best=np.min(np.where(valid,x,np.inf),axis=0)
        best[n==0]=np.nan
        output[b+"_n_available_products"]=n
        output[b+"_best_ERR_proxy_5sigma_ab"]=depth(best)
        q=depth(best[np.isfinite(best)])
        fstats.append(dict(filter=b,n_products=len(aa),n_grid_with_valid_proxy=int((n>0).sum()),fraction_full_field_with_valid_proxy=float((n>0).mean()),median_best_proxy_depth=float(np.median(q)) if len(q) else np.nan,p16=float(np.quantile(q,.16)) if len(q) else np.nan,p84=float(np.quantile(q,.84)) if len(q) else np.nan))
    output.to_csv(a.out/"field_best_ERR_proxy_depth.csv.gz",index=False,compression="gzip")
    pd.DataFrame(fstats).to_csv(a.out/"field_proxy_depth_summary.csv",index=False)
    say(f"Field ERR proxy: {len(errs)}/{len(keep)} products; {int(mask.sum())} positive WHT grid points")
    # Reuse only caches produced using the exact stage1 site numbering.
    # Regular-map cache is generated by s2.reconstruct and s2.cutouts too.
    # F410M followup is separately identified in the reviewed inventory; only
    # use it if the caller explicitly confirms it shares the same site index.
    roots=[work/"patches",a.regular/"patches"]
    if a.f410m_patches:roots.append(a.f410m_patches)
    files={};root_audit=[]
    for root in roots:
        if not root.is_dir():root_audit.append(dict(root=str(root),status="NOT_FOUND"));continue
        nn=0
        for f in sorted(root.glob("*.npz")):
            i,sep,obs=f.stem.partition("_")
            if not sep or not i.isdigit() or obs not in lookup or lookup[obs]["band"] not in BANDS:continue
            i=int(i)
            if i>=len(ra):continue
            key=(i,obs)
            if key not in files:files[key]=f;nn+=1
        root_audit.append(dict(root=str(root),status="INDEXED",unique_patches_added=nn))
    pd.DataFrame(root_audit).to_csv(a.out/"patch_roots.csv",index=False)
    say("Unique indexed dated cutouts: "+str(len(files)))
    emp=[];supp=[];candidate_sites={byid[c]:c for c in DAVE}
    for j,((i,obs),f) in enumerate(sorted(files.items()),1):
        r=lookup[obs];b=r["band"];z=dict(site=i,obs_id=obs,filter=b,program=r["program"],ra_deg=ra[i],dec_deg=dec[i],mjd_start=r["t0"],mjd_end=r["t1"],path=str(f),status="UNKNOWN")
        z["candidate_id"]=int(cand.candidate_id.iloc[i-ng]) if i>=ng else np.nan
        try:
            p=s2.Patch(f)
            need(p.band==b and abs(float(p.mjd)-(r["t0"]+r["t1"])/2)<=.1,"Patch filter/date mismatch")
            need(np.isfinite(p.center).all() and .015<p.pix<.1 and np.isfinite(p.sr) and p.sr>0,"Invalid patch geometry")
            frame=s4.ConsistentFrame(p,s3.Profile(b,"ee"));scale=p.sr*1e12
            e=float(frame.noise*scale);need(np.isfinite(e) and e>0,"Bad empirical depth")
            proxy=float(errs[obs][i]) if obs in errs else np.nan
            z.update(status="EMPIRICAL_PATCH_MEASURED",noise_ujy=e,empirical_sigma_ujy=frame.empirical*scale,formal_sigma_ujy=frame.formal*scale,depth_5sigma_ab=depth(e),ERR_proxy_sigma_ujy=proxy,empirical_adopted_to_proxy=e/proxy if np.isfinite(proxy) and proxy>0 else np.nan,valid_fraction=float(p.valid.mean()))
            if i in candidate_sites:
                cid=candidate_sites[i];q=dict(candidate_id=cid,filter=b,obs_id=obs,program=r["program"],mjd=float(p.mjd),noise_ujy=e,depth_5sigma_ab=depth(e))
                q.update(forced(frame));q["status"]="STATIONARY_COORDINATE_ONLY" if "stationary_flux_ujy" in q else "CENTER_UNUSABLE"
                supp.append(q)
        except Exception as ex:z.update(reason=repr(ex))
        emp.append(z)
        if j%25==0 or j==len(files):
            pd.DataFrame(emp).to_csv(a.out/"dated_patch_depths.csv.gz",index=False,compression="gzip")
            pd.DataFrame(supp).to_csv(a.out/"Dave7_supplemental_forced_diagnostics.csv",index=False)
            say(f"Patch depth {j}/{len(files)}; success {sum(v['status']=='EMPIRICAL_PATCH_MEASURED' for v in emp)}")
    e=pd.DataFrame(emp);good=e[e.status=="EMPIRICAL_PATCH_MEASURED"] if len(e) else pd.DataFrame()
    if len(good):
        good.groupby(["program","filter"]).agg(n_patches=("site","size"),n_sites=("site","nunique"),n_products=("obs_id","nunique"),median_depth_ab=("depth_5sigma_ab","median"),p16=("depth_5sigma_ab",lambda x:x.quantile(.16)),p84=("depth_5sigma_ab",lambda x:x.quantile(.84)),median_empirical_to_proxy=("empirical_adopted_to_proxy","median")).reset_index().to_csv(a.out/"dated_empirical_depth_summary.csv",index=False)
        good.groupby(["obs_id","program","filter"]).agg(n_sites=("site","nunique"),median_depth_ab=("depth_5sigma_ab","median"),median_empirical_to_proxy=("empirical_adopted_to_proxy","median")).reset_index().to_csv(a.out/"dated_product_depth_summary.csv",index=False)
    # Local expected detectability across actual compatible templates:
    # normalize to each candidate's F444W catalog flux, retain all families
    # and report SAND_rest separately. Equal grid counts are not probabilities.
    registry=pd.read_csv(a.templates/"template_registry.csv.gz",usecols=["template_id","family",*sorted(BANDS)])
    need(len(registry)==s["n_templates"] and registry.template_id.is_unique,"Registry mismatch")
    registry=registry.set_index("template_id")
    mem=pd.read_csv(a.templates/"Dave/compatible_templates.csv.gz",usecols=["candidate_id","template_id"])
    need(set(mem.candidate_id)==DAVE and not mem.duplicated().any(),"Wrong Dave membership")
    pred=[]
    for row in supp:
        cid=row["candidate_id"];b=row["filter"]
        g=registry.loc[mem.loc[mem.candidate_id==cid,"template_id"].to_numpy()]
        for family,v in g.groupby("family"):
            vals=v[b].to_numpy(float);vals=vals[np.isfinite(vals)&(vals>=0)]
            if not len(vals):continue
            flux=vals*float(d.loc[cid,"f_F444W"])/1000
            snr=flux/row["noise_ujy"]
            pred.append(dict(candidate_id=cid,filter=b,obs_id=row["obs_id"],family=family,n_templates_with_band=len(vals),min_flux_ujy=flux.min(),p05_flux_ujy=np.quantile(flux,.05),median_flux_ujy=np.median(flux),p95_flux_ujy=np.quantile(flux,.95),max_flux_ujy=flux.max(),median_expected_snr=np.median(snr),n_expected_snr_ge5=int((snr>=5).sum()),local_5sigma_ujy=5*row["noise_ujy"]))
    pd.DataFrame(pred).to_csv(a.out/"Dave7_physical_template_local_depth.csv",index=False)
    roster=[]
    for cid in sorted(DAVE):
        for b in sorted(BANDS):
            q=[v for v in supp if v["candidate_id"]==cid and v["filter"]==b]
            roster.append(dict(candidate_id=cid,filter=b,n_cached_depths=len(q),n_stationary_forced=sum(v["status"]=="STATIONARY_COORDINATE_ONLY" for v in q),status="LOCAL_DEPTH_AVAILABLE" if q else "NOT_MEASURED_IN_REUSED_CACHE"))
    pd.DataFrame(roster).to_csv(a.out/"Dave7_depth_availability.csv",index=False)
    # Preserve previously measured association diagnostics separately.
    real=a.real/"real_candidate_astrometry.csv"
    if real.is_file():
        rr=pd.read_csv(real);rr[rr.candidate_id.isin(DAVE)].to_csv(a.out/"Dave7_previous_association_diagnostics.csv",index=False)
    # Other physical photometry outputs may be saved under HOME/JWST.
    # Inventory only; do not infer their units/association or change likelihood.
    source=[]
    for root in (a.root,Path.home()):
        if not root.is_dir():continue
        for p in root.rglob("photometry_long.csv"):
            if not p.is_file() or p.stat().st_size>10*1024**2:continue
            try:
                t=pd.read_csv(p);source.append(dict(path=str(p),n_rows=len(t),columns=json.dumps(t.columns.tolist()),sha256=sha(p)))
            except Exception as ex:source.append(dict(path=str(p),reason=repr(ex)))
    pd.DataFrame(source,columns=["path","n_rows","columns","sha256","reason"]).to_csv(a.out/"supplemental_photometry_inventory.csv",index=False)
    js(a.out/"summary.json",dict(status="CACHED_DEPTH_DATABASE_REVIEW",grid_points=int(mask.sum()),prior_planned_products=len(keep),proxy_products=len(errs),indexed_patches=len(files),empirical_patches=len(good),Dave7_local_depth_records=len(supp),Dave7_physical_prediction_records=len(pred),BD212_native_photometry_count=212,notes=["ERR proxy map covers the frozen older red product set only; not an empirical full-field detection map or all 1040 product pool. Unknown not zero.","Empirical patch noise = max(robust matched filter scatter, formal noise), EE circular PSF proxy. Existing patch positions are not an area-weighted complete sample.","Forced photometry at unchanged catalog coordinates is NOT moving-source SED photometry. No new association/SED cuts. Previous association diagnostics stored separately.","Local predicted flux uses actual F444W measured flux times physical model colors, not arbitrary ratios. No probabilities assigned by grid counts.","BD212 full dated CAL/PRIMER coverage and missing I2D depth pending. Native full grid coadd depth is a separate run. No files downloaded, no model rebuilding, no morphology cut."]))
    say((a.out/"summary.json").read_text())
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("templates","plan","photometry","out"):p.add_argument("--"+k,type=Path,required=True)
    root=Path("/mnt/E_202/JWST")
    p.add_argument("--root",type=Path,default=root)
    p.add_argument("--phase1",type=Path,default=root/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=root/"Dave125_PM_stage2")
    p.add_argument("--regular",type=Path,default=root/"Dave125_PM_regular_map_120")
    p.add_argument("--real",type=Path,default=root/"Dave125_PM_real_followup")
    p.add_argument("--f410m-patches",type=Path)
    a=p.parse_args()
    if a.out.exists():p.error("Fresh output required")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        with zipfile.ZipFile(a.out/"review_completeness04a.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and (f.suffix in {".csv",".json",".txt"} or f.name.endswith(".csv.gz")):z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        say("REVIEW_ZIP="+str(a.out/"review_completeness04a.zip"))
    raise SystemExit(rc)
