#!/usr/bin/env python3
"""05B: targeted F444W/F410M physical injection. Exact frozen geometry.
Uniform area sample + independent cached-site diagnostics + Dave7 locations.
Missing products are unknown, not zero; no modifications to old data.
"""
import argparse,json,sys,time,traceback,zipfile,shutil,hashlib
from pathlib import Path
from collections import defaultdict
from urllib.parse import quote
import numpy as np
import pandas as pd
from scipy.stats import chi2
from shapely import contains_xy
import requests
from pm_footprint import empirical_pm_recovery as s2
from pm_footprint import refine_pm_recovery as s3
from pm_footprint import audit_red_pm_recovery as s4
from pm_footprint import local_pm_sensitivity as p1
import completeness05a_physical_injection as inj

DAVE={268944,387132,423357,711005,920430,1038406,1651050}
SEED=20261210
def say(x):print(x,flush=True)
def need(v,msg):
    if not v:raise ValueError(msg)
def js(p,o):p.write_text(json.dumps(o,indent=2,default=str)+"\n")
def download(r,dest,budget,deadline):
    # Strict cumulative received-byte limit, including unsuccessful transfers.
    url="https://mast.stsci.edu/api/v0.1/Download/file/?uri="+quote("mast:JWST/product/"+r["filename"],safe=":/")
    part=dest.with_suffix(".part")
    if part.exists() or dest.exists():raise ValueError("Fresh downloads required")
    start=time.monotonic()
    try:
        with requests.get(url,stream=True,timeout=(20,60)) as x:
            x.raise_for_status()
            length=x.headers.get("Content-Length")
            if length:need(int(length)<=budget["remaining"],"Content length exceeds remaining budget")
            with part.open("xb") as f:
                for data in x.iter_content(1024**2):
                    budget["remaining"]-=len(data)
                    need(budget["remaining"]>=0,"Byte cap reached")
                    need(time.monotonic()<deadline and time.monotonic()-start<900,"Download time cap reached")
                    need(shutil.disk_usage(dest.parent).free>10*1024**3,"Free disk reserve reached")
                    f.write(data)
        need(part.stat().st_size>=1024**2 and part.stat().st_size%2880==0,"Incomplete FITS size")
        if length:need(part.stat().st_size==int(length),"HTTP length mismatch")
        with part.open("rb") as f:need(f.read(9)==b"SIMPLE  =","Not FITS")
        part.replace(dest);return dest
    finally:
        if part.exists():part.unlink()
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    info,rows,pairs,keep,grid,cand,ra,dec=s2.reconstruct(a.phase1)
    _,sites,work=s3.load_stage2(a.phase2,a.phase1)
    ng=len(grid);mask=np.isfinite(grid.wht.to_numpy())&(grid.wht.to_numpy()>0)
    need(mask.sum()==48022,"Unexpected field denominator")
    X,Y=p1.lambert(ra,dec)
    pp=[(i,j) for i,j in pairs if rows[j]["band"]=="F410M" and rows[i]["band"]=="F444W"]
    need(len(pp)>0,"No frozen F410M pairs")
    allidx=sorted({k for p in pp for k in p})
    geom={i:contains_xy(rows[i]["geom"],X,Y) for i in allidx}
    covered=np.zeros(len(ra),bool)
    for i,j in pp:covered|=geom[i]&geom[j]
    eligible=np.flatnonzero(covered[:ng]&mask)
    frac=len(eligible)/mask.sum()
    need(len(eligible)>=a.area_sites,"Too few eligible grid points")
    rng=np.random.default_rng(SEED)
    draw=rng.choice(eligible,a.area_sites,replace=False)
    labels={int(q):"area_train" if k<a.area_sites//3 else "area_test" for k,q in enumerate(draw)}
    # Exact prior patch sites only; keep their nonrandom diagnostic sample
    # separate from area inference. Do not silently substitute nearest patches.
    cache={};byobs={r["obs_id"]:i for i,r in enumerate(rows)}
    for root in (work/"patches",a.regular/"patches"):
        if not root.is_dir():continue
        for p in sorted(root.glob("*.npz")):
            q,sep,obs=p.stem.partition("_")
            if sep and q.isdigit() and obs in byobs and byobs[obs] in allidx and int(q)<len(ra):
                cache.setdefault((int(q),byobs[obs]),p)
    extra=sorted({q for q,i in cache if q<ng and covered[q] and mask[q] and q not in labels and rows[i]["band"]=="F444W"})
    if len(extra)>a.cached_sites:extra=sorted(rng.choice(extra,a.cached_sites,replace=False))
    labels.update({int(q):"cached_diagnostic" for q in extra})
    cidsite={int(cid):ng+i for i,cid in enumerate(cand.candidate_id)}
    for cid in sorted(DAVE):
        q=cidsite[cid]
        if covered[q]:labels[q]="candidate"
    # Local file index: known 01B paths first, then one read-only root scan.
    plan=pd.read_csv(a.plan/"field_i2d_product_pool.csv",dtype={"program":str})
    need(len(plan)==1040 and plan.obs_id.is_unique,"Wrong 01B plan")
    local={}
    wanted={rows[i]["filename"] for i in allidx}
    for r in plan.itertuples(index=False):
        if r.filename not in wanted:continue
        for f in json.loads(r.local_paths):
            p=Path(f)
            if p.is_file():local.setdefault(r.filename,p)
    say("Indexing local image products")
    for name,p in p1.local_index(a.root,a.out/"downloads").items():
        if name in wanted:local.setdefault(name,p)
    # Cached ERR is a ranking proxy, never used as measured depth.
    noise={}
    for i in allidx:
        r=rows[i];p=a.phase1/"cache"/(r["obs_id"]+"_"+info["grid_signature"]+".npz")
        if p.is_file():
            with np.load(p,allow_pickle=False) as z:ix=z["ix"];e=z["err"]
            need(len(ix)==len(e) and np.all((ix>=0)&(ix<len(ra))) and np.all(np.isfinite(e)&(e>0)),"Invalid ERR cache")
            v=np.full(len(ra),np.nan);v[ix]=e;noise[i]=v
    sc=pd.read_csv(a.previous/"physical_scenarios.csv")
    need(len(sc)==42 and set(sc.candidate_id)==DAVE,"Wrong physical scenarios")
    # Fixed middle-ranked spectrum per type, plus empirical endpoints for
    # 387132. All selected from actual compatible spectra, F410M-specific flux.
    sc=sc[(np.isclose(sc.rank_quantile,.5))|((sc.candidate_id==387132)&(sc.kind_template=="empirical"))].copy()
    need(len(sc)==16 and np.all(np.isfinite(sc.ratio410)&(sc.ratio410>0)),"Wrong F410M spectra")
    sc.to_csv(a.out/"physical_scenarios.csv",index=False)
    refcolor=float(sc.ratio410.median())
    def available(q,i):return (q,i) in cache or rows[i]["filename"] in local
    records=[];assigned={}
    for q,kind in labels.items():
        choices=[]
        for i,j in pp:
            if not (geom[i][q] and geom[j][q]):continue
            e1=noise[i][q] if i in noise else np.nan;e2=noise[j][q] if j in noise else np.nan
            dt=max(rows[j]["t0"]-rows[i]["t1"],rows[i]["t0"]-rows[j]["t1"])/365.25
            score=np.hypot(p1.FWHM["F444W"]*e1,p1.FWHM["F410M"]*e2/refcolor)/dt if np.isfinite(e1+e2) else np.inf
            # Predeclared operational selection: minimize missing products,
            # prefer both core-valid proxies, then expected astrometric noise.
            choices.append((int(not available(q,i))+int(not available(q,j)),not np.isfinite(score),score,i,j))
        if not choices:continue
        _,_,_,i,j=min(choices);assigned[q]=(i,j)
        records.append(dict(site=q,kind=kind,candidate_id=int(cand.candidate_id.iloc[q-ng]) if q>=ng else -1,ra_deg=ra[q],dec_deg=dec[q],ref_file=rows[i]["filename"],second_file=rows[j]["filename"],ref_index=i,second_index=j,ref_cached_or_local=available(q,i),second_cached_or_local=available(q,j)))
    pd.DataFrame(records).to_csv(a.out/"pair_plan.csv",index=False)
    say(f"F410M geometry {len(eligible)}/{mask.sum()} ({100*frac:.3f}%); {len(assigned)} selected sites, {len(sc)} scenarios")
    js(a.out/"geometry.json",dict(grid_points=int(mask.sum()),F410M_separated_points=len(eligible),fraction_full_field=frac,area_deg2=len(eligible)*12**2/3600**2,n_area_train=a.area_sites//3,n_area_test=a.area_sites-a.area_sites//3,n_cached_diagnostic=len(extra),candidate_geometry={str(c):bool(covered[cidsite[c]]) for c in sorted(DAVE)}))
    dest=a.out/"patches";dest.mkdir();downloads=a.out/"downloads";downloads.mkdir()
    need_by=defaultdict(list)
    for q,(i,j) in assigned.items():
        for k in (i,j):
            if (q,k) not in cache:need_by[k].append(q)
    pa=[];budget={"remaining":int(a.max_gib*1024**3)};attempted=0
    deadline=time.monotonic()+a.download_minutes*60
    # Local products first. For absent files, prioritize those paired with
    # available counterparts and most sample locations; no bulk archive query.
    order=sorted(need_by,key=lambda k:(rows[k]["filename"] not in local,-sum(available(q,assigned[q][0] if assigned[q][1]==k else assigned[q][1]) for q in need_by[k]),-len(need_by[k]),rows[k]["filename"]))
    for k in order:
        r=rows[k];name=r["filename"];qs=sorted(set(need_by[k]));rec=dict(filename=name,filter=r["band"],planned_patches=len(qs));own=False
        try:
            p=local.get(name)
            if p is None:
                need(a.download and attempted<a.max_products and budget["remaining"]>0 and time.monotonic()<deadline,"Missing file; download disabled or budget exhausted")
                attempted+=1;say(f"DOWNLOAD {attempted}/{a.max_products} {name}")
                p=download(r,downloads/name,budget,deadline);own=True
            say(f"CUTOUT {name} {len(qs)} positions")
            s2.cutouts(p,r,qs,ra,dec,dest)
            for q in qs:
                f=dest/(str(q)+"_"+r["obs_id"]+".npz")
                if f.is_file():cache[q,k]=f
            rec.update(status="PATCHES_EXTRACTED",n_patches=sum((q,k) in cache for q in qs),local_or_download=str(p),new_download=own)
        except Exception as ex:rec.update(status="UNKNOWN",reason=repr(ex))
        finally:
            if own:p.unlink(missing_ok=True)
        pa.append(rec);pd.DataFrame(pa).to_csv(a.out/"product_audit.csv",index=False);say(rec)
    aud=[];parts=[];trdir=a.out/"site_trials";trdir.mkdir()
    for n,(q,(i,j)) in enumerate(assigned.items(),1):
        kind=labels[q];rec=dict(site=q,kind=kind,status="UNKNOWN")
        try:
            need((q,i) in cache and (q,j) in cache,"Missing exact paired cutouts")
            p,b=s2.Patch(cache[q,i]),s2.Patch(cache[q,j])
            for v,k in ((p,i),(b,j)):
                need(v.band==rows[k]["band"] and abs(float(v.mjd)-(rows[k]["t0"]+rows[k]["t1"])/2)<.1,"Patch metadata mismatch")
            need(abs(float(b.mjd)-float(p.mjd))>=365,"Unexpected short baseline")
            A=s4.ConsistentFrame(p,s3.Profile(p.band,"ee"));B=s4.ConsistentFrame(b,s3.Profile(b.band,"ee"))
            rec.update(ref_noise_ujy=A.noise*p.sr*1e12,second_noise_ujy=B.noise*b.sr*1e12,ref_depth_ab=23.9-2.5*np.log10(5*A.noise*p.sr*1e12),second_depth_ab=23.9-2.5*np.log10(5*B.noise*b.sr*1e12),baseline_year=abs(float(b.mjd)-float(p.mjd))/365.25)
            shift,res,C=s2.registration(p,b)
            ss=sc if kind!="candidate" else sc[sc.candidate_id==int(cand.candidate_id.iloc[q-ng])]
            data=[]
            for x in ss.itertuples(index=False):
                for h,mu in enumerate(inj.MUS):
                    reps=a.null_repeats if mu==0 else a.repeats
                    if kind=="candidate":reps=max(reps,30)
                    for t in range(reps):
                        rg=np.random.default_rng(np.random.SeedSequence([SEED,q,int(x.scenario),h,t]))
                        z=inj.trial(A,B,shift,res,C,x,mu,rg)
                        data.append(dict(site=q,kind=kind,scenario=int(x.scenario),candidate_id=int(x.candidate_id),mu=mu,repeat=t,**z))
            d=pd.DataFrame(data);f=trdir/(str(q)+".csv.gz");d.to_csv(f,index=False);parts.append(f)
            rec.update(status="TESTED",n_trials=len(d),n_controls=len(res))
        except Exception as ex:rec.update(reason=repr(ex))
        aud.append(rec);pd.DataFrame(aud).to_csv(a.out/"site_audit.csv",index=False);say(f"SITE {n}/{len(assigned)} {rec}")
    if not parts:
        js(a.out/"summary.json",dict(status="NO_TESTABLE_F410M_PAIRS",geometry_fraction=frac,planned_sites=len(assigned),downloads_attempted=attempted));return
    t=pd.concat([pd.read_csv(p) for p in parts],ignore_index=True)
    train=t[(t.kind=="area_train")&(t.mu==0)&t.detected&t.matched]
    factors={k:max(1.,float(np.quantile(g.q,.9)/np.sqrt(chi2.ppf(.9,2)))) for k,g in train.groupby("scenario") if len(g)>=30 and g.site.nunique()>=10}
    t["scale"]=t.scenario.map(factors);t["calibrated"]=np.isfinite(t.scale)
    t["hit"]=t.calibrated&t.detected&(t.q>=5*t.scale)&((t.mu==0)|(t.matched&(t.q_error<=3*t.scale)))
    test=t[t.kind=="area_test"];qa=[]
    for sid in sc.scenario:
        g=test[(test.scenario==sid)&(test.mu==0)]
        false=int(g.hit.sum());n=len(g)
        qa.append(dict(scenario=sid,n_null=n,n_sites=g.site.nunique(),scale=factors.get(sid,np.nan),false_motion=false,false_fraction=false/n if n else np.nan,QA_pass=bool(n>=60 and g.site.nunique()>=20 and sid in factors and false/n<=.01)))
    qa=pd.DataFrame(qa);qa.to_csv(a.out/"stationary_QA.csv",index=False)
    t=t.merge(qa[["scenario","QA_pass"]],on="scenario",validate="many_to_one");t.to_csv(a.out/"all_trials.csv.gz",index=False)
    area=[]
    base=np.array([q for q,k in labels.items() if k=="area_test"])
    for sid in sc.scenario:
        for mu in inj.MUS:
            g=t[(t.kind=="area_test")&(t.scenario==sid)&(t.mu==mu)]
            for met in ("det_ref","det_second","det_both","matched","hit"):
                v=(g[g.QA_pass] if met=="hit" else g).groupby("site")[met].mean()
                z=v.reindex(base).to_numpy(float);miss=~np.isfinite(z)
                area.append(dict(scenario=sid,mu=mu,metric=met,n_sites=len(base),n_measured=int((~miss).sum()),n_unknown=int(miss.sum()),conditional_lower=np.nan_to_num(z,nan=0).mean(),conditional_upper=np.where(miss,1,z).mean(),full_field_lower=frac*np.nan_to_num(z,nan=0).mean(),full_field_upper=frac*np.where(miss,1,z).mean()))
    pd.DataFrame(area).to_csv(a.out/"F410M_field_bounds.csv",index=False)
    t.groupby(["kind","scenario","mu","QA_pass"]).agg(n=("hit","size"),n_sites=("site","nunique"),ref_detection=("det_ref","mean"),second_detection=("det_second","mean"),both_detection=("det_both","mean"),correct_association=("matched","mean"),nominal_recovery=("hit","mean")).reset_index().to_csv(a.out/"recovery_by_sample.csv",index=False)
    js(a.out/"summary.json",dict(status="F410M_REVIEW",geometry_fraction=frac,n_scenarios=len(sc),n_trials=len(t),n_sites_tested=int(t.site.nunique()),n_area_train=int(t[t.kind=="area_train"].site.nunique()),n_area_test=int(t[t.kind=="area_test"].site.nunique()),n_area_test_planned=len(base),qa_pass=int(qa.QA_pass.sum()),downloads_attempted=attempted,download_bytes_upper=int(a.max_gib*1024**3)-budget["remaining"],notes=["Uniform sampled F410M-separated frozen grid; operational pair ranking prioritizes cached/local products, then ERR proxy/baseline. Missing sites bounded, not extrapolated.","Cached diagnostics and candidate sites excluded from field estimate and null calibration. Only F444W/F410M, not union with F356W; do not add overlapping area fractions.","Physical F410M flux ratios from previous scenarios. EE proxy PSF; no automatic claim of Gaussian 5-sigma significance."]));say((a.out/"summary.json").read_text())
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("previous","plan","out"):p.add_argument("--"+k,type=Path,required=True)
    root=Path("/mnt/E_202/JWST")
    p.add_argument("--root",type=Path,default=root);p.add_argument("--phase1",type=Path,default=root/"Dave125_PM_revision");p.add_argument("--phase2",type=Path,default=root/"Dave125_PM_stage2");p.add_argument("--regular",type=Path,default=root/"Dave125_PM_regular_map_120")
    p.add_argument("--area-sites",type=int,default=120);p.add_argument("--cached-sites",type=int,default=60);p.add_argument("--repeats",type=int,default=3);p.add_argument("--null-repeats",type=int,default=8);p.add_argument("--download",action="store_true");p.add_argument("--max-products",type=int,default=12);p.add_argument("--max-gib",type=float,default=20);p.add_argument("--download-minutes",type=float,default=90)
    a=p.parse_args()
    if a.out.exists() or min(a.area_sites,a.repeats,a.null_repeats)<1 or a.cached_sites<0 or not 0<a.max_gib<=20 or not 0<=a.max_products<=12:p.error("Fresh output, positive counts, bounded downloads required")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        with zipfile.ZipFile(a.out/"review_completeness05b.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in {".csv",".json",".txt"}:z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        say("REVIEW_ZIP="+str(a.out/"review_completeness05b.zip"))
    raise SystemExit(rc)
