#!/usr/bin/env python3
"""PASP-102747 uniform three-mover CAL robustness audit.
Uses pinned PM86 DQ-aware centroid engine, earlier real-CAL injection design,
and original galaxy leave-one-out routines. No changes to adopted manuscript
motions. All results, including failures and discordant refits, are retained.
"""
import argparse
import json
import subprocess
import sys
import traceback
import zipfile
from dataclasses import replace
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta

PIN="86914cddb088cd0172d43eaeb9c527cf7ed7cef4"
FROZEN={
 387132: dict(primary="F410M",early="2023-04-12",late="2025-04-08",dt=1.992,mu=[-22.90,2.40],sig=[4.10,5.80],truth=[-22.90,2.40],counts=[4,2]),
 1651050:dict(primary="F356W",early="2024-01-06",late="2025-05-20",dt=1.362,mu=[-55.20,16.40],sig=[11.50,10.00],truth=[-55.20,16.40],counts=[2,1]),
 423357:dict(primary="F356W",early="2023-04-11",late="2025-04-28",dt=2.047782,mu=[22.79,-18.77],sig=[3.85,5.10],truth=[22.494128,-21.726109],counts=[2,3])}
REPO=Path(__file__).resolve().parents[1]

def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def say(s):print(s,flush=True)
def plain(x):
    if isinstance(x,dict):return {str(k):plain(v) for k,v in x.items()}
    if isinstance(x,(list,tuple,np.ndarray)):return [plain(v) for v in x]
    if isinstance(x,np.generic):return plain(x.item())
    if isinstance(x,float) and not np.isfinite(x):return None
    return x
def js(p,x):p.write_text(json.dumps(plain(x),indent=2,default=str)+"\n")
def vec(r,method="2DG"):
    p="" if method=="2DG" else "com_"
    return np.array([r.get(p+"mu_alpha_cosdec_masyr",np.nan),r.get(p+"mu_delta_masyr",np.nan)],float)

def main(a):
    need(subprocess.check_output(["git","-C",str(a.repo),"rev-parse","HEAD"],text=True).strip()==PIN,"Wrong pinned PM86 engine")
    sys.path[:0]=[str(a.repo/"src"),str(a.repo),str(a.repo/"first26"),str(a.repo/"scripts")]
    from remote_io_patch import install
    install()
    from pm86 import archive,measurement,astrometry
    from pm86.pipeline import _rank_epoch_pairs
    from defensible.exhaustive_pm import _load_all_covering,measure_exposure_dq_aware
    from pm86.galaxy_full_epoch import (original_registration_galaxy_null,
        summarize_full_epoch_null,choose_anchor,registered_solution)
    from match_stationary_galaxy_controls import vet
    import real_cal_injection_pilot as pilot
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    import astropy.units as u
    from astropy.io import fits
    import validate_423357_centroid_methods as third

    # Read only explicitly supplied flat local CAL directories; otherwise use
    # the same bounded remote range reader as the successful third-mover run.
    remote=archive._open_remote_cal
    seen=set()
    def local_first(uri):
        name=str(uri).rsplit("/",1)[-1]
        for d in a.cal_dir:
            p=d/name
            if p.is_file():
                say("LOCAL "+str(p))
                return fits.open(p,memmap=False,lazy_load_hdus=True)
        need(a.remote,"Remote CAL disabled: "+name)
        need(name in seen or len(seen)<a.max_remote,"Unique CAL access cap reached")
        seen.add(name);say("REMOTE RANGE "+name)
        return remote(uri)
    archive._open_remote_cal=local_first
    cat=pd.read_csv(REPO/"pm_footprint/results/v13_epoch_candidate_photometry_fixture_20261031.csv").set_index("candidate_id")
    result=[];summary=[]
    for cid in a.targets:
        dest=a.out/f"candidate_{cid}";dest.mkdir()
        frozen=FROZEN[cid];primary=frozen["primary"];truth=np.array(frozen["truth"])
        ra,dec=map(float,cat.loc[cid,["ra_deg","dec_deg"]])
        if cid==423357:
            # Identical seed coordinates to original targeted experiment.
            ra,dec=third.RA,third.DEC
        status={"candidate_id":cid,"frozen":frozen,"pairs":{}}
        try:
            # Third mover has exact predeclared products. For first two,
            # identify original visit by published dates and baseline,
            # without examining measured motion. Additional filter: same
            # early visit, closest late epoch to primary date, >=365 days.
            product_sets={};plans={}
            if cid==423357:
                for b,files in third.FILES.items():
                    product_sets[b]=pd.DataFrame({"productFilename":files,
                         "dataURI":["mast:JWST/product/"+f for f in files],"productType":"SCIENCE"})
                for b in ("F356W","F410M"):plans[b]="FROZEN_EXACT_PRODUCT_LIST"
            else:
                inv=archive.query_candidate_inventory(cid,ra,dec)
                inv.to_csv(dest/"archive_inventory.csv",index=False)
                need(not inv.empty,"Archive inventory unavailable; coverage unknown")
                if "dataRights" in inv:inv=inv[inv.dataRights.astype(str).str.upper()=="PUBLIC"]
                if "intentType" in inv:inv=inv[inv.intentType.astype(str).str.lower()=="science"]
                pairs=_rank_epoch_pairs(inv,max_pairs=100000)
                t0=Time(frozen["early"]).mjd;t1=Time(frozen["late"]).mjd
                q=[p for p in pairs if p["filter_early"]=="F444W" and p["filter_late"]==primary
                    and abs(p["early"]["mjd"]-t0)<3 and abs(p["late"]["mjd"]-t1)<7
                    and abs(p["baseline_days_inventory"]-frozen["dt"]*365.25)<7]
                need(q,"Cannot identify original visit pair from frozen dates")
                p=min(q,key=lambda p:(abs(p["baseline_days_inventory"]-frozen["dt"]*365.25),
                                      abs(p["early"]["mjd"]-t0),p["late"]["mjd"]))
                ep,lp=archive.get_pair_products(p)
                product_sets["F444W"]=ep;product_sets[primary]=lp
                plans[primary]={"early_mjd":p["early"]["mjd"],"late_mjd":p["late"]["mjd"],"role":"ORIGINAL_DATE_PAIR"}
                other="F356W" if primary=="F410M" else "F410M"
                q=[v for v in pairs if v["filter_early"]=="F444W" and v["filter_late"]==other
                    and abs(v["early"]["mjd"]-p["early"]["mjd"])<1e-5
                    and v["baseline_days_inventory"]>=365]
                if q:
                    s=min(q,key=lambda v:(abs(v["late"]["mjd"]-p["late"]["mjd"]),v["late"]["mjd"]))
                    plans[other]={"early_mjd":s["early"]["mjd"],"late_mjd":s["late"]["mjd"],"role":"PRESELECTED_ADDITIONAL_FILTER"}
                    try:_,product_sets[other]=archive.get_pair_products(s)
                    except Exception as exc:status["pairs"][other]={"status":"ADDITIONAL_PRODUCT_QUERY_FAILED","error":repr(exc)}
                else:status["pairs"][other]={"status":"NO_ELIGIBLE_ARCHIVE_PAIR_IN_INVENTORY"}
            js(dest/"pair_plan.json",plans)

            E={};M={};C={}
            for b,products in product_sets.items():
                folder=dest/b;folder.mkdir()
                products=products[products.productFilename.str.contains(r"_nrc[ab]long_cal\.fits$",regex=True,na=False)].drop_duplicates("productFilename")
                products.to_csv(folder/"products.csv",index=False)
                need(len(products)>0 or b not in ("F444W",primary),"No primary CAL products")
                ex=[];coverage=[];rows=[];controls=[]
                for j in range(len(products)):
                    one=products.iloc[j:j+1]
                    try:
                        ee,au=_load_all_covering(cid,ra,dec,"early" if b=="F444W" else "late",b,one)
                        coverage.extend(au)
                        for e in ee:
                            need(e.filter_name==b,"CAL filter mismatch")
                            row,c=measure_exposure_dq_aware(e)
                            rows.append(row)
                            if bool(row.get("astrometrically_usable",False)) and len(c):
                                ex.append(e);controls.append(c)
                    except Exception as exc:
                        coverage.append({"productFilename":str(one.iloc[0].productFilename),"status":"ERROR","reason":repr(exc)})
                    pd.DataFrame(coverage).to_csv(folder/"coverage.csv",index=False)
                    pd.DataFrame(rows).to_csv(folder/"measurements_all.csv",index=False)
                if ex:
                    E[b]=ex
                    M[b]=pd.DataFrame(rows).loc[lambda d:d.filename.isin([e.filename for e in ex])].reset_index(drop=True)
                    C[b]=pd.concat(controls,ignore_index=True)
                    C[b].to_csv(folder/"controls_usable.csv",index=False)
                else:status["pairs"][b]={"status":"NO_USABLE_CAL_OR_ACCESS_FAILURE"}
            need("F444W" in E and primary in E,"No usable primary epoch; inspect coverage and measurements")
            bands=[primary]+[b for b in ("F356W","F410M") if b!=primary and b in E]
            def fit(m,c,b,expected):
                m=m[m["filter"].isin(["F444W",b])&m.astrometrically_usable.eq(True)].copy()
                c=c[c.filename.isin(m.filename)]
                reg,q,matched=astrometry.register_exposures(m,c)
                need(not reg.empty and set(reg.filename)==expected and set(reg.epoch_label)=={"early","late"},"Incomplete registered exposure roster")
                r,pairs=astrometry.infer_proper_motion(reg,q,"CROSS_FILTER_JWST",matched)
                need(r.get("pm_status")=="PM_MEASURED",str(r))
                return r,reg,q,matched,pairs
            observed={};rawsets={}
            for b in bands:
                out=dest/("pair_"+b);out.mkdir()
                try:
                    m=pd.concat([M["F444W"],M[b]],ignore_index=True)
                    c=pd.concat([C["F444W"],C[b]],ignore_index=True)
                    expected=set(m.filename)
                    r,reg,q,matched,pairs=fit(m,c,b,expected)
                    observed[b]=r;rawsets[b]=(m,c,expected)
                    js(out/"observed.json",r)
                    for name,d in (("registered",reg),("registration",q),("matched_controls",matched),("pairwise",pairs)):
                        d.to_csv(out/(name+".csv"),index=False)
                    entry={"status":"MEASURED","n_early":len(E["F444W"]),"n_late":len(E[b]),
                           "mu_2DG":vec(r),"mu_COM":vec(r,"COM"),"q_2DG":r.get("significance_2d"),
                           "q_COM":r.get("com_significance_2d"),"color_flag":r.get("cross_filter_color_systematic_flag"),
                           "baseline_year":r.get("baseline_year"),"baseline_days":r.get("baseline_days"),
                           "registered_files":sorted(expected)}
                    if b==primary:
                        entry["delta_from_frozen_mu"]=vec(r)-np.array(frozen["mu"])
                        entry["original_exposure_counts_match"]=[len(E["F444W"]),len(E[b])]==frozen["counts"]
                        if cid==1651050:entry["frozen_count_source"]="Pinned data/two_pm_candidates_125.csv: 4 early covering, 2 usable; 4 late covering, 1 usable. Older text also discusses 4 early exposures in a separate robustness run."
                        entry["note"]="Same DQ-aware engine as 423357; differences are diagnostics, not automatic replacements. Visit match does not prove original exact file roster for older candidates."
                    status["pairs"][b]=entry
                except Exception as exc:status["pairs"][b]={"status":"PAIR_FIT_FAILED","error":repr(exc)}
            need(primary in observed,"Primary pair fit failed")
            bands=[b for b in bands if b in observed]
            js(dest/"observed_audit.json",status)

            # Same catalog vet and galaxy-null routines as the original two.
            # Match each detected control to COSMOS2025, only TYPE=0,
            # non-blended and S/N>=10; independently omit each galaxy from
            # all exposure fits. Both mixed-field and galaxy-only solutions.
            for b in bands:
                m,c,expected=rawsets[b];out=dest/("pair_"+b)
                try:
                    need(a.catalog.is_file(),"Missing COSMOS2025 FITS: "+str(a.catalog))
                    cc=c.copy();cc["control_ra_deg"]=cc.ra_deg;cc["control_dec_deg"]=cc.dec_deg
                    vv,info=vet(a.catalog,cc,max_sep_arcsec=.25)
                    vv.to_csv(out/"galaxy_catalog_matches.csv",index=False);js(out/"galaxy_catalog_audit.json",info)
                    vv=vv[vv.galaxy_photometric_candidate.eq(True)&(vv.snr>=10)&vv.id.notna()].copy()
                    vv["galaxy_id"]=vv.id.astype(int)
                    vv=vv.sort_values("catalog_match_sep_arcsec").drop_duplicates(["filename","galaxy_id"])
                    raw={f:c[c.filename.eq(f)].reset_index(drop=True) for f in sorted(expected)}
                    maps={f:vv[vv.filename.eq(f)].reset_index(drop=True) for f in sorted(expected)}
                    gids=sorted(set(vv.galaxy_id))
                    need(gids,"No vetted galaxy controls")
                    anchor=choose_anchor(m,maps)
                    reports={}
                    for mode in ("mixed","galaxy_only"):
                        run=(lambda gid:original_registration_galaxy_null(m,raw,maps,gid)) if mode=="mixed" else (lambda gid:registered_solution(m,maps,anchor,heldout=gid))
                        runs=[];pos=[]
                        try:_,_,_,base=run(None)
                        except Exception as exc:base={"status":"FAILED","error":repr(exc)}
                        for gid in gids:
                            try:
                                _,_,s,z=run(gid)
                                if not s.empty:pos.append(s)
                            except Exception as exc:z={"status":"FAILED","error":repr(exc)}
                            z["galaxy_id"]=gid;runs.append(z)
                        if pos:pd.concat(pos,ignore_index=True).to_csv(out/(mode+"_galaxy_positions.csv"),index=False)
                        js(out/(mode+"_galaxy_loo.json"),runs)
                        reports[mode]={"base":base,"aggregate":summarize_full_epoch_null(runs)}
                    js(out/"galaxy_summary.json",reports)
                    status["pairs"][b]["galaxy"]=reports
                except Exception as exc:
                    status["pairs"][b]["galaxy"]={"status":"FAILED","error":repr(exc)}
                    (out/"galaxy_error.txt").write_text(traceback.format_exc())
            js(dest/"observed_audit.json",status)
            if a.galaxy_only:
                status["status"]="REAL_TARGET_AND_GALAXY_AUDIT_REPORTED"
                result.append(status);continue

            # Primary and optional support share the same artificial sites
            # when both have common support, matching the third-mover design.
            # If not, retain primary-only run and explicitly mark support test.
            ex=[e for b in ["F444W"]+bands for e in E[b]]
            M0=pd.concat([M[b] for b in ["F444W"]+bands],ignore_index=True)
            C0=pd.concat([C[b] for b in ["F444W"]+bands],ignore_index=True)
            pmap={};fmap={};cmap={};meta=[];invalid={}
            for e in ex:
                try:
                    c=C0[C0.filename.eq(e.filename)].sort_values("snr",ascending=False).reset_index(drop=True);cmap[e.filename]=c
                    p,info=pilot.psf_from_controls(e,c);alt=None;ai={}
                    for sub in (c.iloc[1::2],c.iloc[::2]):
                        try:
                            q,qi=pilot.psf_from_controls(e,sub)
                            if np.linalg.norm(q-p)>1e-5:alt=q;ai=qi;break
                        except Exception:pass
                    obs=M0[M0.filename.eq(e.filename)].iloc[0]
                    _,bad=measurement.masks(e.sci,e.err,e.dq)
                    flux,_,_,_=measurement.aperture_measure(e.sci,e.err,bad,float(obs.x_2dg),float(obs.y_2dg))
                    for label,psf,info0 in (("primary",p,info),("alternate",alt,ai)):
                        if psf is None:continue
                        Y,X=np.indices(psf.shape);frac=float(psf[np.hypot(X-7,Y-7)<=3].sum())
                        need(np.isfinite(flux) and flux>0 and frac>=.4,"Invalid injection flux")
                        pmap[e.filename,label]=psf;fmap[e.filename,label]=float(flux/frac)
                        meta.append(dict(filename=e.filename,profile=label,aperture_flux=float(flux),aperture_fraction=frac,injected_flux=float(flux/frac),**info0))
                except Exception as exc:invalid[e.filename]=repr(exc)
            js(dest/"PSF_flux_audit.json",{"profiles":meta,"invalid":invalid})
            validbands=[b for b in bands if all((e.filename,"primary") in pmap for e in E["F444W"]+E[b])]
            for b in set(bands)-set(validbands):status["pairs"][b]["injection_status"]="PSF_OR_FLUX_UNAVAILABLE"
            need(validbands,"No pair with valid injection templates")
            def select_sites(bs):
                xx=[e for b in ["F444W"]+bs for e in E[b]]
                ref=E["F444W"][0];rng=np.random.default_rng(cid+9);sites=[];rej={}
                for _ in range(max(10000,500*a.sites)):
                    x=rng.uniform(13,ref.sci.shape[1]-14);y=rng.uniform(13,ref.sci.shape[0]-14)
                    r,d=map(float,ref.gwcs(x+ref.x0,y+ref.y0))
                    if not np.isfinite([r,d]).all() or not pilot.clean_site(xx,cmap,r,d,rej):continue
                    sky=SkyCoord(r*u.deg,d*u.deg)
                    if any(sky.separation(v).arcsec<.7 for v in sites):continue
                    sites.append(sky)
                    if len(sites)>=a.sites:break
                return xx,ref,sites,rej
            # If common sites cannot support requested count, perform
            # separate pairs, preserving pair-specific site counts.
            groups=[validbands]
            ex,ref,sites,rej=select_sites(validbands)
            if len(validbands)>1 and len(sites)<a.sites:groups=[[b] for b in validbands]
            alltrials=[];siteaudit=[]
            for gi,bs in enumerate(groups):
                if gi or groups!=[validbands]:ex,ref,sites,rej=select_sites(bs)
                alt_ok=all((e.filename,"alternate") in pmap for e in ex)
                siteaudit.append(dict(group=gi,bands=bs,requested=a.sites,accepted=len(sites),rejected=rej,alternate_all_exposures=alt_ok))
                js(dest/"site_selection.json",siteaudit)
                if len(sites)<20:
                    for b in bs:status["pairs"][b]["injection_status"]="INSUFFICIENT_CLEAN_SITES"
                    continue
                for i,sky in enumerate(sites):
                    profile="alternate" if alt_ok and i%2 else "primary"
                    for moving in (False,True):
                        v=truth if moving else np.zeros(2)
                        rr=[];cc=[];err=""
                        try:
                            for e in ex:
                                dt=(float(e.mjd)-float(ref.mjd))/365.25
                                pos=sky.spherical_offsets_by(v[0]*dt*u.mas,v[1]*dt*u.mas)
                                fake,_=pilot.inject_at_sky(e,float(pos.ra.deg),float(pos.dec.deg),pmap[e.filename,profile],fmap[e.filename,profile],strict=False)
                                x,y=e.gwcs.invert(float(sky.ra.deg),float(sky.dec.deg))
                                fake=replace(fake,ra_deg=float(sky.ra.deg),dec_deg=float(sky.dec.deg),x_full=float(x),y_full=float(y))
                                row,ctrl=measure_exposure_dq_aware(fake);rr.append(row)
                                if len(ctrl):cc.append(ctrl)
                            fm=pd.DataFrame(rr);fc=pd.concat(cc,ignore_index=True)
                        except Exception as exc:fm=fc=None;err=repr(exc)
                        for b in bs:
                            try:
                                need(fm is not None,err)
                                r,*_=fit(fm,fc,b,rawsets[b][2]);reason=""
                            except Exception as exc:r={};reason=repr(exc)
                            for method,pref in (("2DG",""),("COM","com_")):
                                e,n=vec(r,method)
                                alltrials.append(dict(group=gi,site=i,ra=sky.ra.deg,dec=sky.dec.deg,moving=moving,profile=profile,band=b,method=method,
                                     true_east=v[0],true_north=v[1],east=e,north=n,q=r.get(pref+"significance_2d",np.nan),
                                     color_flag=r.get("cross_filter_color_systematic_flag"),status="MEASURED" if np.isfinite([e,n]).all() else "UNKNOWN",reason=reason))
                    pd.DataFrame(alltrials).to_csv(dest/"trials.csv",index=False)
                    if (i+1)%5==0:say(f"{cid} {bs} CAL SITES {i+1}/{len(sites)}")
            if alltrials:
                t=pd.DataFrame(alltrials);stats=[];paired=[];joint=[]
                for (b,method),g in t.groupby(["band","method"]):
                    obs=vec(observed[b],method)
                    for moving,h in g.groupby("moving"):
                        v=h[["east","north"]].to_numpy(float);ok=np.isfinite(v).all(axis=1);vv=v[ok]
                        er=vv-(truth if moving else np.zeros(2))
                        exceed=int((np.linalg.norm(vv,axis=1)>=np.linalg.norm(obs)).sum()) if np.isfinite(obs).all() else None
                        k=int(ok.sum())
                        stats.append(dict(candidate_id=cid,band=b,method=method,moving=moving,n_attempted=len(h),n_measured=k,
                          observed_amplitude=np.linalg.norm(obs),amplitude_ge_observed=exceed,
                          null_upper95_conditional=(float(beta.ppf(.95,exceed+1,k-exceed)) if k>exceed else 1.) if not moving and exceed is not None and k else None,
                          median_vector_error=float(np.median(np.linalg.norm(er,axis=1))) if k else None,
                          mean_east_error=float(np.mean(er[:,0])) if k else None,mean_north_error=float(np.mean(er[:,1])) if k else None,
                          q_ge5=int((pd.to_numeric(h.q,errors="coerce")>=5).sum())))
                for (b,moving),g in t.groupby(["band","moving"]):
                    g=g.copy();g["error"]=np.hypot(g.east-g.true_east,g.north-g.true_north)
                    w=g.pivot(index=["group","site"],columns="method",values="error").reindex(columns=["2DG","COM"]).dropna()
                    paired.append(dict(candidate_id=cid,band=b,moving=moving,n_common=len(w),median_2DG=w["2DG"].median(),median_COM=w.COM.median(),fraction_2DG_smaller=(w["2DG"]<w.COM).mean()))
                for (gi,method,moving),g in t.groupby(["group","method","moving"]):
                    bs=sorted(g.band.unique())
                    if len(bs)<2:continue
                    w=g.pivot(index="site",columns="band",values=["east","north"])
                    vs=[w.loc[:,[("east",b),("north",b)]].to_numpy(float) for b in bs]
                    os=[vec(observed[b],method) for b in bs]
                    ok=np.logical_and.reduce([np.isfinite(v).all(axis=1) for v in vs])
                    both=ok&np.logical_and.reduce([np.linalg.norm(v,axis=1)>=np.linalg.norm(o) for v,o in zip(vs,os)])
                    same=both&np.logical_and.reduce([v@o>0 for v,o in zip(vs,os)])
                    joint.append(dict(candidate_id=cid,method=method,moving=moving,n_sites=len(w),n_both_measured=int(ok.sum()),n_both_amp_ge_observed=int(both.sum()),n_both_amp_ge_observed_aligned=int(same.sum())))
                for n,rr in (("centroid_method_comparison",stats),("paired_centroid_errors",paired),("joint_pair_diagnostic",joint)):
                    pd.DataFrame(rr).to_csv(dest/(n+".csv"),index=False)
                summary.extend(stats)
                for b in t.band.unique():status["pairs"][b]["injection_status"]="COMPLETED_WITH_REPORTED_FAILURES"
                # Clean diagnostic PDF, no caption/title.
                import matplotlib
                matplotlib.use("Agg")
                import matplotlib.pyplot as plt
                bs=sorted(t.band.unique());fig,axs=plt.subplots(1,len(bs),figsize=(3.6*len(bs),3.3),squeeze=False,layout="constrained")
                for ax,b in zip(axs[0],bs):
                    for meth,marker in (("2DG","o"),("COM","^")):
                        for mov,color in ((False,"#777777"),(True,"#1786b5")):
                            g=t[(t.band==b)&(t.method==meth)&(t.moving==mov)]
                            ax.scatter(g.east,g.north,s=13,marker=marker,c=color,alpha=.45,label=meth+(" moving" if mov else " stationary"))
                        ax.scatter(*vec(observed[b],meth),s=65,marker=marker,facecolors="none",edgecolors="#cf2525",lw=1.5)
                    ax.plot(0,0,"k+",ms=7);ax.plot(*truth,"kx",ms=7);ax.set_title(b)
                    ax.set(xlabel=r"East (mas yr$^{-1}$)",ylabel=r"North (mas yr$^{-1}$)");ax.tick_params(direction="in")
                axs[0,0].legend(frameon=False,fontsize=7)
                fig.savefig(dest/"centroid_comparison.pdf",bbox_inches="tight");plt.close(fig)
            status["status"]="AUDIT_REPORTED"
            status["primary_injection_reported"]=status["pairs"][primary].get("injection_status")=="COMPLETED_WITH_REPORTED_FAILURES"
            status["primary_galaxy_aggregate"]=status["pairs"][primary].get("galaxy",{}).get("mixed",{}).get("aggregate",{}).get("status")
        except Exception as exc:
            status["status"]="FAILED";status["error"]=repr(exc)
            (dest/"failure.txt").write_text(traceback.format_exc());traceback.print_exc()
        finally:
            js(dest/"audit_summary.json",status)
        result.append(status)
        js(a.out/"three_mover_summary.json",result)
        pd.DataFrame(summary).to_csv(a.out/"three_mover_injection_summary.csv",index=False)
    js(a.out/"three_mover_summary.json",result)
    if summary:pd.DataFrame(summary).to_csv(a.out/"three_mover_injection_summary.csv",index=False)
    # Review status distinguishes execution from scientific success.
    failed=any(r.get("status")=="FAILED" or (not a.galaxy_only and not r.get("primary_injection_reported",False)) for r in result)
    return 1 if failed else 0

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    root=Path("/mnt/E_202/JWST")
    p.add_argument("--repo",type=Path,default=root/"Dave125_PM_stage4/exact_repo")
    p.add_argument("--catalog",type=Path,default=root/"COSMOS-Web/COSMOSWeb_mastercatalog_v1.1.fits")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--targets",nargs="+",type=int,choices=list(FROZEN),default=list(FROZEN))
    p.add_argument("--sites",type=int,default=100)
    p.add_argument("--cal-dir",type=Path,action="append",default=[])
    p.add_argument("--remote",action="store_true",help="Permit bounded MAST range reads")
    p.add_argument("--max-remote",type=int,default=160)
    p.add_argument("--galaxy-only",action="store_true",help="Skip artificial sources; run real-target and galaxy diagnostics only")
    a=p.parse_args()
    need(a.sites>=20,"Use at least 20 sites")
    a.out.mkdir(parents=True,exist_ok=False)
    rc=1
    try:rc=main(a)
    except Exception:
        traceback.print_exc();(a.out/"fatal_error.txt").write_text(traceback.format_exc())
    finally:
        with zipfile.ZipFile(a.out/"review_three_movers.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.rglob("*")):
                if f.is_file() and f.suffix in {".csv",".json",".txt",".pdf",".log"}:z.write(f,f.relative_to(a.out))
        say("REVIEW_ZIP="+str(a.out/"review_three_movers.zip"))
    raise SystemExit(rc)
