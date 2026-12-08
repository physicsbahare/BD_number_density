#!/usr/bin/env python3
"""05A: physical-spectrum injection/recovery on reviewed existing dated pairs.
Separate true single-image detections, joint detections, association and motion.
No new downloads, no morphology selection, no population weighting. Same
EE-proxy PSF and predeclared blind association as prior stage5, max 100 mas/yr.
"""
import argparse,json,sys,traceback,zipfile,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
from pm_footprint import empirical_pm_recovery as s2
from pm_footprint import refine_pm_recovery as s3
from pm_footprint import audit_red_pm_recovery as s4

DAVE={268944,387132,423357,711005,920430,1038406,1651050}
MUS=(0.,23.,35.,50.,57.6,100.)
SEED=20261209
def need(v,msg):
    if not v:raise ValueError(msg)
def say(s):print(s,flush=True)
def js(p,o):p.write_text(json.dumps(o,indent=2,default=str)+"\n")
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for x in iter(lambda:f.read(1024**2),b""):h.update(x)
    return h.hexdigest()
def scenarios(a):
    p=pd.read_csv(a.photometry/"candidate_signed_photometry_PRIVATE.csv")
    p=p[p.project=="Dave"].set_index("candidate_id")
    need(set(p.index)==DAVE and p.index.is_unique,"Wrong Dave roster")
    r=pd.read_csv(a.templates/"template_registry.csv.gz").set_index("template_id")
    m=pd.read_csv(a.templates/"Dave/compatible_templates.csv.gz")
    need(r.index.is_unique and len(r)==157472 and set(m.candidate_id)==DAVE,"Wrong template library")
    need(not m.duplicated(["candidate_id","template_id"]).any(),"Duplicate membership")
    rows=[]
    for cid in sorted(DAVE):
        g=m[m.candidate_id==cid].merge(r,left_on="template_id",right_index=True,validate="many_to_one")
        g=g[np.isfinite(g.F356W)&(g.F356W>=0)&np.isfinite(g.F410M)&(g.F410M>=0)&np.isclose(g.F444W,1.)]
        f=float(p.loc[cid,"f_F444W"])/1000
        need(np.isfinite(f) and f>0,"Bad F444W flux")
        for kind,z in [("empirical",g[g.family=="EMPIRICAL_BEILER2025"]),("theory",g[(g.family!="EMPIRICAL_BEILER2025")&(g.family!="SAND_rest")])]:
            need(len(z)>0,"No eligible "+kind+" template")
            # Actual physical spectra, selected by ranked F356W color.
            # For theory, construct a list of within-family quantile
            # representatives first to avoid domination by the densest grid.
            if kind=="theory":
                zz=[]
                for fam,h in z.groupby("family"):
                    h=h.sort_values(["F356W","template_id"])
                    zz.extend(h.iloc[int(round(q*(len(h)-1)))] for q in (.05,.25,.5,.75,.95))
                z=pd.DataFrame(zz).drop_duplicates("template_id")
            z=z.sort_values(["F356W","template_id"])
            chosen=set()
            for q in (.1,.5,.9):
                x=z.iloc[int(round(q*(len(z)-1)))]
                tid=int(x.template_id)
                if tid in chosen:continue
                chosen.add(tid)
                rows.append(dict(scenario=len(rows),candidate_id=cid,kind_template=kind,rank_quantile=q,template_id=tid,family=x.family,path=x.path,mag444=23.9-2.5*np.log10(f),flux444_ujy=f,ratio356=float(x.F356W),ratio410=float(x.F410M),chi2=float(x.chi2)))
    return pd.DataFrame(rows)
def detect(frame,sky,inj):
    if inj is None:return False
    found=frame.candidates(sky,max(.12,2*frame.p.pix),inj)
    # Truth is used only in scoring a separate single-image detection,
    # never passed into the blind association's second-epoch search.
    return any(np.linalg.norm(x[0]-sky)<max(.5*frame.profile.fwhm,1.8*frame.profile.fwhm/x[1]) for x in found)
def trial(A,B,shift,res,C,sc,mu,rng):
    dt=(float(B.p.mjd)-float(A.p.mjd))/365.25
    sky=rng.uniform(-3.5,3.5,2);theta=rng.uniform(0,2*np.pi)
    motion=mu*dt/1000*np.array([np.cos(theta),np.sin(theta)])
    late=sky+shift+motion+res[rng.integers(len(res))]
    ratio={"F356W":sc.ratio356,"F410M":sc.ratio410,"F444W":1.}[B.p.band]
    i1=A.injected(sky,sc.flux444_ujy,rng)
    i2=B.injected(late,sc.flux444_ujy*ratio,rng)
    # An injection in masked pixels is a failed trial, not excluded.
    d1=detect(A,sky,i1);d2=detect(B,late,i2)
    z=dict(ratio=ratio,det_ref=d1,det_second=d2,det_both=d1 and d2,detected=False,matched=False,q=np.nan,q_error=np.nan,reason="MASKED",theta=theta)
    if i1 is None or i2 is None:return z
    result,reason=s3.associate(A,B,shift,sky,i1,i2,.10+100*abs(dt)/1000,(.005,4.))
    z["reason"]=reason
    if result is None:return z
    x,y=result;d=y[0]-x[0]-shift
    s1=.6*A.profile.fwhm/x[1];s2_=.6*B.profile.fwhm/y[1]
    iv=np.linalg.inv(C+np.eye(2)*(s1*s1+s2_*s2_));err=d-motion
    match=(np.linalg.norm(x[0]-sky)<max(.5*A.profile.fwhm,3*s1) and np.linalg.norm(y[0]-late)<max(.5*B.profile.fwhm,3*s2_))
    z.update(detected=True,matched=bool(match),q=float(np.sqrt(max(0,d@iv@d))),q_error=float(np.sqrt(max(0,err@iv@err))),snr1=x[1],snr2=y[1])
    return z
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    info,sites,work=s3.load_stage2(a.phase2,a.phase1)
    _,_,_,_,grid,cand,ra,dec=s2.reconstruct(a.phase1)
    ng=len(grid);cidsite={int(cid):ng+i for i,cid in enumerate(cand.candidate_id)}
    need(DAVE<=set(cidsite),"Wrong candidate site mapping")
    sc=scenarios(a);sc.to_csv(a.out/"physical_scenarios.csv",index=False)
    selected=sites[(sites.status=="TESTED")&(sites.kind.isin(["area_train","area_test"])|sites.site.isin([cidsite[c] for c in DAVE]))].copy()
    need(len(selected)>0,"No tested pairs")
    # Site-level progress and output checkpoints. Candidate sites are NOT
    # used for area calibration or area recovery estimates.
    selected.to_csv(a.out/"planned_sites.csv",index=False)
    say(f"Scenarios {len(sc)}; selected sites {len(selected)}; motions {MUS}")
    cache=a.out/"site_trials";cache.mkdir()
    audits=[];parts=[]
    for j,row in enumerate(selected.itertuples(index=False),1):
        q=int(row.site);rec=dict(site=q,kind=row.kind,status="UNKNOWN")
        try:
            p,b=s3.patches_for_site(row,work)
            need(p.band=="F444W" and b.band in {"F356W","F410M","F444W"},"Wrong pair bands")
            shift,res,C=s2.registration(p,b)
            A=s4.ConsistentFrame(p,s3.Profile(p.band,"ee"));B=s4.ConsistentFrame(b,s3.Profile(b.band,"ee"))
            isarea=row.kind in ("area_train","area_test")
            ss=sc if isarea else sc[sc.candidate_id.map(cidsite)==q]
            nrep=a.repeats if isarea else a.candidate_repeats
            data=[]
            for x in ss.itertuples(index=False):
                for k,mu in enumerate(MUS):
                    for r in range(nrep):
                        rng=np.random.default_rng(np.random.SeedSequence([SEED,q,int(x.scenario),k,r]))
                        z=trial(A,B,shift,res,C,x,mu,rng)
                        data.append(dict(site=q,kind=row.kind,scenario=int(x.scenario),candidate_id=int(x.candidate_id),band_second=b.band,mu=mu,repeat=r,**z))
            t=pd.DataFrame(data);need(len(t)==len(ss)*len(MUS)*nrep,"Wrong trial count")
            f=cache/(str(q)+".csv.gz");t.to_csv(f,index=False,compression="gzip");parts.append(f)
            rec.update(status="TESTED",n_trials=len(t),band_second=b.band,baseline_year=abs(float(b.mjd)-float(p.mjd))/365.25,n_controls=len(res))
        except Exception as ex:rec.update(reason=repr(ex))
        audits.append(rec);pd.DataFrame(audits).to_csv(a.out/"site_audit.csv",index=False)
        say(f"SITE {j}/{len(selected)} {q} {rec['status']} {rec.get('n_trials',0)} {rec.get('reason','')}")
    need(len(parts)>0,"No successful site")
    t=pd.concat([pd.read_csv(f) for f in parts],ignore_index=True)
    keys=["scenario","band_second"]
    train=t[(t.kind=="area_train")&(t.mu==0)&t.detected&t.matched]
    factors={}
    for k,g in train.groupby(keys):
        if len(g)>=30 and g.site.nunique()>=10:
            factors[k]=max(1.,float(np.quantile(g.q,.9)/np.sqrt(chi2.ppf(.9,2))))
    t["scale"]=[factors.get(k,np.nan) for k in t[keys].itertuples(index=False,name=None)]
    t["calibrated"]=np.isfinite(t.scale)
    # Diagnostic threshold 5*scale is NOT calibrated Gaussian 5 sigma.
    t["hit"]=t.calibrated&t.detected&(t.q>=5*t.scale)&((t.mu==0)|(t.matched&(t.q_error<=3*t.scale)))
    test=t[t.kind=="area_test"].copy();qa=[]
    for k,g in test[test.mu==0].groupby(keys):
        n=len(g);nsite=g.site.nunique();false=int(g.hit.sum())
        passed=bool(g.calibrated.all() and n>=60 and nsite>=20 and false/n<=.01)
        qa.append(dict(scenario=k[0],band_second=k[1],n_null=n,n_sites=nsite,false_motion=false,false_fraction=false/n,scale=g.scale.iloc[0],QA_pass=passed))
    q=pd.DataFrame(qa);q.to_csv(a.out/"stationary_QA.csv",index=False)
    t=t.merge(q[keys+["QA_pass"]],on=keys,how="left",validate="many_to_one")
    t["QA_pass"]=t.QA_pass.fillna(False).astype(bool)
    t.to_csv(a.out/"all_trials.csv.gz",index=False,compression="gzip")
    test=t[t.kind=="area_test"].copy()
    agg=[]
    for (scenario,band,mu),g in test.groupby(keys+["mu"]):
        n=len(g);both=int(g.det_both.sum());nm=int(g.matched.sum());hit=int(g.hit.sum())
        agg.append(dict(scenario=scenario,band_second=band,mu=mu,n_trials=n,n_sites=g.site.nunique(),ref_detected=int(g.det_ref.sum()),second_detected=int(g.det_second.sum()),both_detected=both,accepted_association=int(g.detected.sum()),correct_association=nm,nominal_motion_hits=hit,QA_pass=bool(g.QA_pass.all()),motion_given_correct_association=(hit/nm if nm and mu>0 else np.nan)))
    pd.DataFrame(agg).to_csv(a.out/"heldout_recovery_by_band.csv",index=False)
    # Full-field lower/upper missing-site bounds, no interpolation. Prior
    # area test locations were sampled within the old geometric footprint.
    # Known no-pair locations=0. Failed/missing or QA-rejected strata=unknown.
    base=sites[sites.kind=="area_test"].copy()
    frac=info["geometric_area_deg2"]/info["reference_wht_area_deg2"]
    area=[]
    for (sid,mu),g in test.groupby(["scenario","mu"]):
        for metric in ("det_ref","det_second","det_both","matched","hit"):
            if metric=="hit":v=g[g.QA_pass].groupby("site").hit.mean()
            else:v=g.groupby("site")[metric].mean()
            vals=base.site.map(v).to_numpy(float,copy=True)
            # These are pair-based quantities. Single-image metrics refer
            # to selected pairs, not entire single-epoch image footprints.
            vals[base.status.eq("NO_PAIR").to_numpy()]=0
            miss=~np.isfinite(vals)
            area.append(dict(scenario=sid,mu=mu,metric=metric,n_test_sites=len(base),unknown_sites=int(miss.sum()),area_fraction_lower=float(np.nan_to_num(vals,nan=0).mean()*frac),area_fraction_upper=float(np.where(miss,1,vals).mean()*frac)))
    pd.DataFrame(area).to_csv(a.out/"field_recovery_bounds.csv",index=False)
    local=t[~t.kind.isin(["area_train","area_test"])]
    if len(local):
        local.groupby(["candidate_id","scenario","band_second","mu","QA_pass"]).agg(n_trials=("hit","size"),ref_detection=("det_ref","mean"),second_detection=("det_second","mean"),both_detection=("det_both","mean"),correct_association=("matched","mean"),nominal_recovery=("hit","mean")).reset_index().to_csv(a.out/"candidate_site_recovery.csv",index=False)
    js(a.out/"summary.json",dict(status="PHYSICAL_INJECTION_REVIEW",n_scenarios=len(sc),n_trials=len(t),n_train=int((t.kind=="area_train").sum()),n_test=len(test),n_candidate_trials=len(local),n_sites_tested=int(t.site.nunique()),n_sites_planned=len(selected),qa_pass=int(q.QA_pass.sum()),qa_total=len(q),old_geometry_fraction=frac,notes=["Actual representative empirical and theoretical compatible spectra, normalized to observed F444W flux. Quantile representatives are scenarios, not a weighted population or all compatible spectra.","EE circular PSF proxy with prior perturbations; empirical image-specific PSF validation remains pending.","Independent single-image detection scores evaluate known injected positions; association uses no true late position. Pair-based detections are not whole-field single-image completeness.","Stationary tests use separate training/held-out sites. QA threshold is descriptive; no calibrated 5-sigma claim. QA-failed motion strata unknown in area bounds.","Existing fixed pair selection based on prior noise/baseline ranking; not all possible pairs, not final all-filter survey completeness. F410M if available only; no new downloads.","Candidate-only injection runs use own spectra, not morphology selection. No changes to previous results. BD212 separate upcoming run."]))
    say((a.out/"summary.json").read_text())
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("templates","photometry","out"):p.add_argument("--"+k,type=Path,required=True)
    root=Path("/mnt/E_202/JWST")
    p.add_argument("--phase1",type=Path,default=root/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=root/"Dave125_PM_stage2")
    p.add_argument("--repeats",type=int,default=3)
    p.add_argument("--candidate-repeats",type=int,default=50)
    a=p.parse_args()
    if a.out.exists() or a.repeats<3 or a.candidate_repeats<10:p.error("Fresh output and valid repeat counts required")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        with zipfile.ZipFile(a.out/"review_completeness05a.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in {".csv",".json",".txt"}:z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        say("REVIEW_ZIP="+str(a.out/"review_completeness05a.zip"))
    raise SystemExit(rc)
