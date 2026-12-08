#!/usr/bin/env python3
"""Dave7 independent real-source CAL audit: five unresolved targets only.
Use pinned DQ-aware PM86 engine, local CALs first, bounded remote range reads.
No changes to completeness, catalog, previous runs, or source FITS.
Enumerate red NIRCam epoch pairs before measuring motion; exact 423357
discovery pair is primary, F410M separate support. Dithers are not epochs.
"""
import argparse,copy,json,os,sys,subprocess,traceback,zipfile
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from astropy.io import fits

PIN="86914cddb088cd0172d43eaeb9c527cf7ed7cef4"
KNOWN={387132,1651050}
TARGETS={423357,1038406,711005,268944,920430}
PRIMARY={"F444W":("jw01727-o127_t055_nircam_clear-f444w",60045.64302592593,60045.66054834491),
         "F356W":("jw05893-o002_t002_nircam_clear-f356w",60792.55104486111,60793.61690523148)}
DISC=np.array([22.494128,-21.726109])
RED={"F250M","F277W","F300M","F322W2","F323N","F335M","F356W","F360M","F405N","F410M","F430M","F444W","F460M","F466N","F470N","F480M"}
def say(x):print(x,flush=True)
def need(x,msg):
    if not x:raise ValueError(msg)
def save(p,x):p.write_text(json.dumps(x,indent=2,default=str)+"\n")
def csv(p,rows):pd.DataFrame(rows).to_csv(p,index=False)
def vec(z):return np.array([z["mu_alpha_cosdec_masyr"],z["mu_delta_masyr"]],float)
def sig(z):return np.array([z["sigma_mu_alpha_cosdec_masyr"],z["sigma_mu_delta_masyr"]],float)
def upper(z):
    # Bonferroni simultaneous nominal 95% rectangle, conservative norm bound.
    # Assumes reported marginal errors valid; not calibrated on stationary nulls.
    return float(np.linalg.norm(abs(vec(z))+2.2414027276*sig(z)))
def compatible(a,b):
    # Diagnostic only: shared exposures may correlate the estimates.
    s=np.hypot(sig(a),sig(b))
    return bool(np.all(np.isfinite(s)&(s>0)) and np.linalg.norm((vec(a)-vec(b))/s)<3)
def prior_audit(a):
    rows=[]
    for base in (Path.home()/"Dave125_final_evidence/candidate_423357",
                 a.root/"Dave125_PM_final_validation/cal_validation/candidate_423357"):
        if not base.is_dir():
            rows.append(dict(path=str(base),status="DIRECTORY_NOT_FOUND"));continue
        sub=a.out/"previous_423357"/str(len(rows));sub.mkdir(parents=True)
        for f in sorted(base.rglob("*")):
            if f.is_file() and f.suffix in {".json",".csv",".txt",".log"} and f.stat().st_size<5*1024**2:
                dest=sub/f.relative_to(base);dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(f.read_bytes())
        rows.append(dict(path=str(base),status="SNAPSHOT_READ_ONLY",summary_present=(base/"summary.json").is_file(),
                         pair_summary_present=(base/"pair_summary.csv").is_file()))
    csv(a.out/"previous_423357_audit.csv",rows)
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    need(subprocess.check_output(["git","-C",str(a.repo),"rev-parse","HEAD"],text=True).strip()==PIN,"Wrong CAL engine commit")
    sys.path[:0]=[str(a.repo/"src"),str(a.repo),str(a.repo/"first26"),str(a.repo/"scripts")]
    from remote_io_patch import install
    install()
    from pm86 import archive,astrometry
    from defensible.exhaustive_pm import _load_all_covering,measure_exposure_dq_aware
    from pm86.config import CONFIG
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    roster=pd.read_csv(a.inventory/"dave7_input_PRIVATE.csv")
    need(set(roster.candidate_id.astype(int))==TARGETS|KNOWN and len(roster)==7,"Wrong frozen seven-target roster")
    prior_audit(a)
    index=defaultdict(list)
    # Only index filenames; no full mosaics or large arrays loaded.
    roots=[a.root,Path.home()/"Dave125_final_evidence",*a.extra_root]
    for root in roots:
        if not root.is_dir():continue
        for d,ds,fs in os.walk(root,followlinks=False):
            ds[:]=[x for x in ds if x not in {".git","__pycache__"}]
            for f in fs:
                if f.lower().endswith("_cal.fits"):index[f].append(Path(d)/f)
    say("Unique local CAL filenames: "+str(len(index)))
    remote=archive._open_remote_cal
    remote_names=set();access=[]
    def local_first(uri):
        name=str(uri).rsplit("/",1)[-1]
        for path in index.get(name,[]):
            try:
                h=fits.open(path,mode="readonly",memmap=False,lazy_load_hdus=True)
                try:
                    need(all(x in h for x in ("SCI","ERR","DQ","ASDF")),"Missing CAL HDU")
                    for k in ("SCI","ERR","DQ"):
                        hd=h[k];info=hd.fileinfo()
                        end=int(info["datLoc"])+int(np.prod(hd.shape,dtype=np.int64))*abs(int(hd.header["BITPIX"]))//8
                        need(path.stat().st_size>=end,"Truncated CAL pixel payload")
                except Exception:h.close();raise
                access.append(dict(filename=name,source="LOCAL",path=str(path)));return h
            except Exception as e:access.append(dict(filename=name,source="LOCAL_REJECTED",path=str(path),reason=repr(e)))
        if not a.remote or (name not in remote_names and len(remote_names)>=a.max_remote):
            access.append(dict(filename=name,source="REMOTE_NOT_ATTEMPTED",reason="Disabled or unique-product cap"))
            raise RuntimeError("LOCAL_MISSING_OR_INVALID; remote disabled or cap reached")
        remote_names.add(name);access.append(dict(filename=name,source="REMOTE_RANGE_ATTEMPT",path=str(uri)))
        return remote(uri)
    archive._open_remote_cal=local_first
    allpairs=[];allsummary=[];all_epochs=[]
    for cid in a.targets:
        dest=a.out/f"candidate_{cid}";dest.mkdir()
        row=roster[roster.candidate_id.astype(int)==cid].iloc[0];ra=float(row.ra_deg);dec=float(row.dec_deg)
        results=[];epoch_rows=[];pairplan=[];groups={};measured={}
        try:
            try:
                inv=archive.query_candidate_inventory(cid,ra,dec)
                if inv.empty:raise ValueError("Archive returned empty; coverage unknown")
            except Exception:
                (dest/"archive_query_error.txt").write_text(traceback.format_exc())
                inv=pd.DataFrame(columns=["obs_collection","instrument_name","filter_norm","t_min","t_max","obs_id"])
            inv.to_csv(dest/"archive_inventory.csv",index=False)
            q=inv[(inv.obs_collection.astype(str).str.upper()=="JWST")&
                  (inv.instrument_name.astype(str).str.upper()=="NIRCAM/IMAGE")&
                  (inv.filter_norm.isin(RED))].copy()
            if "intentType" in q:q=q[q.intentType.astype(str).str.lower()=="science"]
            if "dataRights" in q:q=q[q.dataRights.astype(str).str.upper()=="PUBLIC"]
            q["t_min_numeric"]=pd.to_numeric(q.t_min,errors="coerce");q["t_max_numeric"]=pd.to_numeric(q.t_max,errors="coerce")
            q=q[np.isfinite(q.t_min_numeric)&np.isfinite(q.t_max_numeric)&(q.t_max_numeric>=q.t_min_numeric)&(q.t_max_numeric-q.t_min_numeric<=30)]
            q.to_csv(dest/"eligible_red_observations.csv",index=False)
            for b,g in q.groupby("filter_norm"):
                for i,e in enumerate(archive._group_epochs(g)):
                    r=e["rows"]
                    groups[f"{b}_{i:03d}"]=dict(band=b,t0=float(r.t_min_numeric.min()),t1=float(r.t_max_numeric.max()),rows=r)
            if cid==423357:
                for b,(obs,t0,t1) in PRIMARY.items():
                    r=q[q.obs_id.eq(obs)]
                    if len(r):
                        need(np.allclose(r.t_min_numeric,t0,atol=1e-5,rtol=0) and np.allclose(r.t_max_numeric,t1,atol=1e-5,rtol=0),"Discovery date mismatch")
                    groups["DISC_"+b]=dict(band=b,t0=t0,t1=t1,rows=r)
                    # If archive metadata query failed, the previous targeted
                    # run's predeclared exact-band product list is reusable.
                    if r.empty:
                        for base in (Path.home()/"Dave125_final_evidence/candidate_423357",a.root/"Dave125_PM_final_validation/cal_validation/candidate_423357"):
                            p=base/b/"products.csv"
                            if not p.is_file():continue
                            old=pd.read_csv(p)
                            if len(old) and {"productFilename","dataURI"}<=set(old):
                                groups["DISC_"+b]["products"]=old
                                groups["DISC_"+b]["products_origin"]=str(p)
                                break
                fn=[f"jw06434303001_06201_{i:05d}_nrcalong_cal.fits" for i in range(1,5)]
                groups["DISC_F410M"]=dict(band="F410M",t0=60773.707889,t1=60773.734607,
                    products=pd.DataFrame(dict(productFilename=fn,dataURI=["mast:JWST/product/"+f for f in fn],productType="SCIENCE")))
                pairplan.extend([("DISC_F444W","DISC_F356W","DISCOVERY_PRIMARY"),("DISC_F444W","DISC_F410M","DISCOVERY_SUPPORT")])
            keys=sorted((k for k in groups if not k.startswith("DISC_")),key=lambda k:groups[k]["t0"])
            for i,k in enumerate(keys):
                for l in keys[i+1:]:
                    if groups[l]["t0"]-groups[k]["t1"]>=CONFIG.min_pm_baseline_days:
                        pairplan.append((k,l,"ARCHIVE_RED_PAIR"))
            # Order is independent of observed displacement: predeclared pairs,
            # then F444W anchors, same band, wavelength cost and longer baseline.
            pairplan.sort(key=lambda p:(0 if p[2]=="DISCOVERY_PRIMARY" else 1 if p[2]=="DISCOVERY_SUPPORT" else 2,
                0 if "F444W" in (groups[p[0]]["band"],groups[p[1]]["band"]) else 1,
                groups[p[0]]["band"]!=groups[p[1]]["band"],
                archive._pair_filter_cost(groups[p[0]]["band"],groups[p[1]]["band"]),
                -(groups[p[1]]["t0"]-groups[p[0]]["t1"]),p[0],p[1]))
            csv(dest/"pair_plan.csv",[dict(early=k,late=l,role=role,filter_early=groups[k]["band"],filter_late=groups[l]["band"],gap_days=groups[l]["t0"]-groups[k]["t1"]) for k,l,role in pairplan])
            # Query exact products and measure each eligible epoch once, reuse for pairs.
            def epoch(key):
                if key in measured:return measured[key]
                g=groups[key];b=g["band"];d=dest/"epochs"/key;d.mkdir(parents=True)
                er=dict(candidate_id=cid,epoch=key,filter=b,t0=g["t0"],t1=g["t1"])
                m=pd.DataFrame();c=pd.DataFrame();ex=[]
                try:
                    products=g["products"] if "products" in g else archive._get_products_with_retry(g["rows"])
                    if products.empty:raise ValueError("No CAL products returned")
                    products=products[products.productFilename.str.contains(r"_nrc[ab]long_cal\.fits$",regex=True,na=False)].drop_duplicates("productFilename").copy()
                    products["local_file_count"]=products.productFilename.map(lambda f:len(index.get(f,[])))
                    products.to_csv(d/"products.csv",index=False)
                    er.update(n_products=len(products),n_local_products=int(products.local_file_count.gt(0).sum()),products_origin=g.get("products_origin","FIXED_SUPPORT_LIST" if "products" in g else "MAST_PRODUCT_QUERY"))
                    if products.empty:raise ValueError("No long-channel CAL products")
                    ex=[];au=[]
                    for j in range(len(products)):
                        one=products.iloc[j:j+1]
                        name=str(one.iloc[0].productFilename)
                        say(f"{cid} {key} CAL {j+1}/{len(products)} START {name}")
                        try:
                            xx,aa=_load_all_covering(cid,ra,dec,"early",b,one)
                            ex.extend(xx);au.extend(aa)
                            say(f"{cid} {key} CAL {j+1}/{len(products)} END "+str([v.get("status") for v in aa]))
                        except Exception as exc:
                            au.append(dict(productFilename=name,status="ERROR:"+repr(exc)))
                            say(f"{cid} {key} CAL {j+1}/{len(products)} ERROR {exc!r}")
                        csv(d/"coverage.csv",au)
                        csv(a.out/"cal_access_audit.csv",access)
                    er.update(n_covering=len(ex),n_outside=sum(x["status"]=="OUTSIDE_DETECTOR" for x in au),
                              n_product_errors=sum(str(x["status"]).startswith("ERROR") or x["status"]=="MISSING_SCI_ERR_DQ" for x in au))
                    rr=[];cc=[];goodex=[]
                    for e in ex:
                        if e.filter_name!=b or not g["t0"]-.02<=e.mjd<=g["t1"]+.02:
                            rr.append(dict(filename=e.filename,astrometrically_usable=False,reason="FILTER_OR_DATE_MISMATCH"));continue
                        try:
                            z,ct=measure_exposure_dq_aware(e);rr.append(z)
                            if len(ct):cc.append(ct)
                            goodex.append(e)
                            tx=e.x_full-e.x0;ty=e.y_full-e.y0;x=int(round(tx));y=int(round(ty))
                            x0,y0=max(0,x-14),max(0,y-14);sl=np.s_[y0:y+15,x0:x+15]
                            zz=np.asarray(e.sci[sl],float);med=np.nanmedian(zz);sd=1.4826*np.nanmedian(abs(zz-med))
                            if not np.isfinite(sd) or sd<=0:sd=1e-9
                            fig,axs=plt.subplots(1,2,figsize=(6,3))
                            axs[0].imshow(np.arcsinh((zz-med)/sd),origin="lower",cmap="gray",vmin=np.arcsinh(-3),vmax=np.arcsinh(15))
                            axs[1].imshow(e.dq[sl]!=0,origin="lower",cmap="gray")
                            for ax in axs:
                                ax.plot(tx-x0,ty-y0,"r+")
                                if np.isfinite(z.get("x_2dg",np.nan)) and np.isfinite(z.get("y_2dg",np.nan)):ax.plot(z["x_2dg"]-x0,z["y_2dg"]-y0,"co",mfc="none")
                            axs[0].set_title("SCI");axs[1].set_title("DQ != 0");fig.suptitle(e.filename,fontsize=8);fig.tight_layout()
                            fig.savefig(d/(e.filename+".png"),dpi=110);plt.close(fig)
                        except Exception as exc:rr.append(dict(filename=e.filename,astrometrically_usable=False,reason=repr(exc)))
                    ex=goodex;m=pd.DataFrame(rr);c=pd.concat(cc,ignore_index=True) if cc else pd.DataFrame()
                    m.to_csv(d/"measurements.csv",index=False);c.to_csv(d/"controls.csv",index=False)
                    usable=int(m.astrometrically_usable.eq(True).sum()) if len(m) else 0
                    er.update(n_usable=usable,status="CENTROID_AVAILABLE" if usable else "NO_USABLE_CENTROID" if len(ex) else "NO_LOADED_COVERING_EXPOSURE")
                except Exception as exc:er.update(status="EPOCH_UNKNOWN",reason=repr(exc));(d/"error.txt").write_text(traceback.format_exc())
                epoch_rows.append(er);csv(dest/"epoch_audit.csv",epoch_rows);say(str(er));measured[key]=(m,c,ex,er)
                return measured[key]
            for rank,(k,l,role) in enumerate(pairplan,1):
                d=dest/"pairs"/f"{rank:03d}_{k}__{l}";d.mkdir(parents=True)
                r=dict(candidate_id=cid,rank=rank,role=role,early=k,late=l,filter_early=groups[k]["band"],filter_late=groups[l]["band"])
                try:
                    em,ec,ee,ea=epoch(k);lm,lc,le,la=epoch(l)
                    r.update(n_early_usable=ea.get("n_usable",0),n_late_usable=la.get("n_usable",0),
                             early_status=ea["status"],late_status=la["status"])
                    if not len(em) or not len(lm):raise ValueError("Missing measured exposures in at least one epoch")
                    mm=pd.concat([em.assign(epoch_label="early"),lm.assign(epoch_label="late")],ignore_index=True)
                    mm=mm[mm.astrometrically_usable.eq(True)].copy()
                    need(not mm.filename.duplicated().any(),"Duplicate CAL in paired epochs")
                    need(set(mm.epoch_label)=={"early","late"},"No usable centroid in at least one epoch")
                    controls=pd.concat([ec,lc],ignore_index=True)
                    typ="SAME_FILTER_JWST" if r["filter_early"]==r["filter_late"] else "CROSS_FILTER_JWST"
                    def fit(m):
                        reg,q,mc=astrometry.register_exposures(m,controls[controls.filename.isin(m.filename)])
                        z,pw=astrometry.infer_proper_motion(reg,q,typ,mc)
                        return z,reg,q,mc,pw
                    z,reg,qual,mc,pw=fit(mm);r.update(z)
                    for name,tab in [("registered",reg),("registration",qual),("matched_controls",mc),("pairwise",pw)]:tab.to_csv(d/(name+".csv"),index=False)
                    if z.get("pm_status")=="PM_MEASURED":
                        r.update(amplitude_masyr=float(np.linalg.norm(vec(z))),nominal_upper95_masyr=upper(z),
                                 n_registered_early=int(reg.epoch_label.eq("early").sum()),n_registered_late=int(reg.epoch_label.eq("late").sum()))
                        loo=[]
                        for fn in mm.filename.unique():
                            try:zz,*_=fit(mm[mm.filename.ne(fn)]);loo.append(dict(omitted=fn,**zz))
                            except Exception as exc:loo.append(dict(omitted=fn,pm_status="UNKNOWN",reason=repr(exc)))
                        csv(d/"leave_one_exposure_out.csv",loo)
                        valid=[x for x in loo if x.get("pm_status")=="PM_MEASURED"]
                        r.update(n_loo_measured=len(valid),n_loo_expected=len(loo),loo_all_compatible=bool(len(valid)==len(loo) and len(valid)>0 and all(compatible(z,x) for x in valid)),
                                 loo_min_nominal_q=min((x["significance_2d"] for x in valid),default=np.nan),
                                 loo_all_moving=bool(len(valid)==len(loo) and len(valid)>0 and all(x.get("classification")=="MOVING" for x in valid)))
                        r["robust_nominal_lead"]=bool(z.get("classification")=="MOVING" and r["n_registered_early"]>=2 and r["n_registered_late"]>=2 and r["loo_all_compatible"] and r["loo_all_moving"])
                        if role=="DISCOVERY_PRIMARY":
                            r.update(difference_from_i2d_masyr=float(np.linalg.norm(vec(z)-DISC)),same_direction_as_i2d=bool(vec(z)@DISC>0))
                            if a.trials:
                                try:
                                    from validate_423357_cal import inject_check
                                    # Reuse exact discovery pair, actual per-exposure
                                    # fluxes/PSFs and predeclared injection vector.
                                    ex=[copy.copy(e) for e in ee+le]
                                    for e in ex:e.epoch_label="early" if e.filename in set(em.filename) else "late"
                                    inject_check(a.repo,ex,reg,controls,z,d,a.trials)
                                except Exception:(d/"injection_error.txt").write_text(traceback.format_exc())
                    else:r["reason"]=z.get("reason","PM fit unavailable")
                except Exception as exc:r.update(pm_status="UNKNOWN",reason=repr(exc));(d/"error.txt").write_text(traceback.format_exc())
                results.append(r);csv(dest/"all_pair_results.csv",results);say(f"{cid} pair {rank}/{len(pairplan)} {r.get('pm_status')} {r.get('classification','')}")
        except Exception as exc:(dest/"candidate_error.txt").write_text(traceback.format_exc());say(str(exc))
        m=[r for r in results if r.get("pm_status")=="PM_MEASURED"]
        leads=[r for r in m if r.get("classification")=="MOVING"]
        robust=[r for r in leads if r.get("robust_nominal_lead")]
        primary=next((r for r in results if r["role"]=="DISCOVERY_PRIMARY"),None)
        # Best precision, not largest motion; discovery remains primary for 423357.
        ranked=sorted(m,key=lambda r:(r["filter_early"]!=r["filter_late"],max(sig(r)),r["rank"]))
        best=primary if primary and primary.get("pm_status")=="PM_MEASURED" else ranked[0] if ranked else None
        zeros=[r for r in m if r.get("classification")=="CONSISTENT_WITH_ZERO"]
        conflict=bool(best and any(not compatible(best,x) for x in m if x is not best))
        incomplete=any(e.get("n_product_errors",0)>0 or e["status"]=="EPOCH_UNKNOWN" for e in epoch_rows) or (dest/"candidate_error.txt").exists() or (dest/"archive_query_error.txt").exists()
        if cid==423357:
            status="DISCOVERY_CAL_NOMINAL_LEAD_REVIEW" if primary and primary.get("robust_nominal_lead") and primary.get("same_direction_as_i2d") else "DISCOVERY_NOT_YET_CONFIRMED"
        elif robust and not conflict:status="ROBUST_NOMINAL_MOTION_LEAD_REVIEW"
        elif leads or conflict or any(x.get("classification")!="CONSISTENT_WITH_ZERO" for x in m):status="AMBIGUOUS_MOTION_OR_SYSTEMATICS"
        elif zeros:status="CONSISTENT_WITH_ZERO_IN_MEASURED_PAIRS"
        elif not pairplan:status="NO_PLANNED_RED_PAIR_OR_ARCHIVE_UNKNOWN"
        else:status="NO_RELIABLE_MOTION_MEASUREMENT"
        s=dict(candidate_id=cid,status=status,n_planned_pairs=len(pairplan),n_attempted_pairs=len(results),n_measured_pairs=len(m),n_nominal_leads=len(leads),n_robust_leads=len(robust),n_zero_consistent_pairs=len(zeros),pair_disagreement_diagnostic=conflict,archive_or_product_incomplete=incomplete,
               primary_discovery_status=primary.get("pm_status") if primary else None)
        if best:
            for key in ("role","filter_early","filter_late","baseline_year","mu_alpha_cosdec_masyr","mu_delta_masyr","sigma_mu_alpha_cosdec_masyr","sigma_mu_delta_masyr","amplitude_masyr","significance_2d","nominal_upper95_masyr","classification"):s["selected_"+key]=best.get(key)
        save(dest/"summary.json",s);allsummary.append(s);allpairs.extend(results);all_epochs.extend(epoch_rows)
        csv(a.out/"candidate_summary.csv",allsummary);csv(a.out/"all_pair_results.csv",allpairs);csv(a.out/"all_epoch_audit.csv",all_epochs);csv(a.out/"cal_access_audit.csv",access)
    save(a.out/"summary.json",dict(status="REAL_SOURCE_AUDIT_COMPLETE_REVIEW_REQUIRED",candidates=allsummary,remote_unique_attempts=len(remote_names),local_index_count=len(index),
        notes=["Requested subset of unresolved Dave sources: "+str(a.targets)+". Published two not remeasured. Public NIRCam imaging long-channel filters listed in code, minimum 30 days; not all wavelengths or instruments.",
        "Remote reads are bounded range requests, not persistent downloads. Missing products and caps remain unknown. Previous 423357 outputs copied read-only if found.",
        "No largest-motion pair selection. Nominal significance, zero consistency and 95% norm upper bound assume pipeline marginal errors; not empirically calibrated. A failed centroid is not zero motion.",
        "Two-epoch displacement can contain parallax/chromatic systematics. CAL and discovery i2d share photons. Exact 423357 discovery pair takes priority; F410M is support. Visual association, LOO and controls require review."]))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,required=True);p.add_argument("--inventory",type=Path,required=True);p.add_argument("--root",type=Path,default=Path("/mnt/E_202/JWST"));p.add_argument("--extra-root",type=Path,action="append",default=[]);p.add_argument("--out",type=Path,required=True);p.add_argument("--remote",action="store_true");p.add_argument("--max-remote",type=int,default=160);p.add_argument("--trials",type=int,default=100)
    p.add_argument("--targets",type=int,nargs="+",default=[423357,1038406,711005,268944,920430])
    a=p.parse_args()
    if len(set(a.targets))!=len(a.targets) or not set(a.targets)<=TARGETS:p.error("Targets must be distinct unresolved Dave IDs")
    if a.out.exists() or a.max_remote<0 or a.trials<0:p.error("New output required; nonnegative limits")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        target=a.out/"review_Dave7_real_pm.zip"
        with zipfile.ZipFile(target,"w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.rglob("*")):
                if f.is_file() and f.suffix in {".csv",".json",".txt",".png",".log"}:z.write(f,f.relative_to(a.out))
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        say("REVIEW_ZIP="+str(target))
    raise SystemExit(rc)
