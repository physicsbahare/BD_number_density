"""Candidate-location completeness for two fixed apparent-motion templates.

Uses cached Stage-2 F444W/F356W i2d pairs and Stage-5 EE/noise/matching policy.
All 125 positions retained. No CAL/i2d equivalence, no intrinsic-PM inference,
no claim of actual colors/motions for the other candidates.
Independent area_train nulls calibrate q; candidate nulls are held out.
No new FITS access; no changes to previous modules or cache.
"""
import argparse,hashlib,json,traceback
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
from . import refine_pm_recovery as s3
from . import audit_red_pm_recovery as s4
from . import empirical_pm_recovery as s2

ROOT=s2.ROOT
TEMPLATES={387132:(26.198,23.,.161),1651050:(25.180,57.6,.133)}
BAND="F356W"
MAXMU=100.
PRIOR=(.005,4.)
SEED=20261206
def say(x):print(x,flush=True)
def atomic_csv(df,path):
    p=path.with_suffix(".tmp");df.to_csv(p,index=False);p.replace(path)
def wilson(k,n,z=1.95996398454):
    if n<=0:return (np.nan,np.nan)
    p=k/n;d=1+z*z/n;c=(p+z*z/(2*n))/d
    h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return max(0.,c-h),min(1.,c+h)

def score(t,scale):
    t=t.copy()
    t["hit"]=t.detected & (t.q>=5*scale) & ((t.mu==0)|(t.matched & (t.q_error<=3*scale)))
    return t
def calibration(t):
    good=t[t.detected&t.matched&np.isfinite(t.q)]
    if len(good)<30 or good.site.nunique()<10:
        return 1.,"INSUFFICIENT_NULLS",len(good),good.site.nunique()
    return max(1.,float(np.quantile(good.q,.9)/np.sqrt(chi2.ppf(.9,2)))),"CALIBRATED",len(good),good.site.nunique()

def self_test():
    s4.self_test()
    assert wilson(0,100)[0]==0 and .03<wilson(0,100)[1]<.04
    assert np.isclose(wilson(100,100)[1],1.)
    t=pd.DataFrame(dict(detected=[True,True,True,False],matched=[True,False,True,False],
        q=[6.,8.,6.,np.nan],q_error=[1.,1.,4.,np.nan],mu=[23.,0.,23.,23.]))
    assert score(t,1.).hit.tolist()==[True,True,False,False]
    assert score(t,2.).hit.sum()==0
    assert calibration(pd.DataFrame(dict(detected=[True]*3,matched=[True]*3,q=[1.,2.,3.],site=[1,2,3])))[1]=="INSUFFICIENT_NULLS"
    say("Candidate-template scoring and conditional Wilson interval tests passed")

def run_site(row,work,profiles,cache,n,train):
    q=int(row.site);path=cache/(str(q)+".csv");meta=cache/(str(q)+".json")
    expected=len(TEMPLATES)*n*(1 if train else 2)
    if path.exists() and meta.exists():
        t=pd.read_csv(path);m=json.loads(meta.read_text())
        if len(t)!=expected or t.duplicated(["template_id","mu","repeat"]).any():
            raise ValueError("Incomplete cached site")
        if m.get("status")!="TESTED":raise ValueError("Invalid cache metadata")
        return t,m
    p,b=s3.patches_for_site(row,work)
    if p.band!="F444W" or b.band!=BAND:raise ValueError("Unexpected cached band")
    shift,residual,C=s2.registration(p,b)
    A=s4.ConsistentFrame(p,profiles[p.band]);B=s4.ConsistentFrame(b,profiles[b.band])
    results=[]
    for tid,(mag,mu,ratio) in TEMPLATES.items():
        for rep in range(n):
            for motion in ([0.] if train else [0.,mu]):
                # Same random sky position, angle, registration perturbation
                # and PSF stretch for null/moving trials within each pair.
                rng=np.random.default_rng(np.random.SeedSequence([SEED,q,tid,rep]))
                v=s3.trial(A,B,shift,residual,C,mag,ratio,motion,rng,MAXMU,PRIOR)
                results.append(dict(site=q,kind=row.kind,candidate_id=int(row.candidate_id) if not train else -1,
                    template_id=tid,mag=mag,ratio=ratio,mu=motion,repeat=rep,**v))
    t=pd.DataFrame(results)
    if len(t)!=expected:raise AssertionError("Unexpected trial count")
    m=dict(site=q,status="TESTED",reason="",band_second=b.band,baseline_year=float((b.mjd-p.mjd)/365.25),
           ref_file=row.ref_file,second_file=row.second_file,n_controls=len(residual),
           sigma_e_mas=float(np.sqrt(C[0,0])*1000),sigma_n_mas=float(np.sqrt(C[1,1])*1000),
           noise_ref_total_ujy=float(A.noise*p.sr*1e12),noise_second_total_ujy=float(B.noise*b.sr*1e12))
    atomic_csv(t,path);meta.write_text(json.dumps(m));return t,m

def charts(out,tab):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for tid,g in tab.groupby("template_id"):
        fig,ax=plt.subplots(figsize=(8,6))
        no=g[g.status=="NO_PAIR"];un=g[~g.status.isin(["NO_PAIR","TESTED"])]
        v=g[g.status=="TESTED"]
        ax.scatter(no.ra_deg,no.dec_deg,marker="x",c="0.7",s=16,label="No selected pair")
        ax.scatter(un.ra_deg,un.dec_deg,marker="s",facecolors="none",edgecolors="0.25",s=30,label="Unknown")
        if len(v):
            p=ax.scatter(v.ra_deg,v.dec_deg,c=v.recovery,vmin=0,vmax=1,cmap="viridis",s=32,label="Tested")
            fig.colorbar(p,ax=ax,label="Conditional moving-injection recovery")
        for cid in TEMPLATES:
            h=g[g.candidate_id==cid].iloc[0]
            ax.scatter(h.ra_deg,h.dec_deg,s=120,facecolors="none",edgecolors="red",linewidths=1.6)
            ax.annotate(str(cid),(h.ra_deg,h.dec_deg),xytext=(5,6),textcoords="offset points",fontsize=8)
        ax.invert_xaxis();ax.set_aspect("equal");ax.set_xlabel("RA (deg)");ax.set_ylabel("Dec (deg)")
        ax.set_title(f"F444W/F356W template {tid}: conditional completeness")
        ax.legend(loc="best",fontsize=8);fig.tight_layout();fig.savefig(out/f"map_{tid}.png",dpi=180);plt.close(fig)

def main(a):
    out=a.out;out.mkdir(parents=True,exist_ok=True)
    _,sites,work=s3.load_stage2(a.phase2,a.phase1)
    candidates=sites[sites.kind=="candidate"].copy()
    if len(candidates)!=125 or candidates.candidate_id.nunique()!=125:raise ValueError("Wrong candidate sample")
    valid=candidates[candidates.status=="TESTED"]
    if len(valid)!=59 or not valid.band_second.eq(BAND).all():raise ValueError("Unexpected Stage-2 candidate coverage/bands")
    wht=pd.read_csv(a.phase1/"candidate_sensitivity.csv")[["candidate_id","wht","geometric","ra_deg","dec_deg"]]
    check=candidates.merge(wht,on="candidate_id",validate="one_to_one",suffixes=("","_p1"))
    if len(check)!=125 or np.max(np.abs(check[["ra_deg","dec_deg"]].to_numpy()-check[["ra_deg_p1","dec_deg_p1"]].to_numpy()))>1e-6:
        raise ValueError("Phase-1 candidate coordinate mismatch")
    if not np.isfinite(wht.wht).all() or (wht.wht<=0).any():raise ValueError("Invalid WHT values")
    wht["wht_rank"]=wht.wht.rank(method="min",ascending=False).astype(int)
    train=sites[(sites.kind=="area_train")&(sites.status=="TESTED")&(sites.band_second==BAND)].copy()
    # Avoid overlap with the candidate injection neighborhoods. 20 arcsec
    # conservative guard around all tested candidate centers.
    d=np.hypot((train.ra_deg.to_numpy()[:,None]-valid.ra_deg.to_numpy())*
               np.cos(np.deg2rad(valid.dec_deg.to_numpy()[None,:])),
               train.dec_deg.to_numpy()[:,None]-valid.dec_deg.to_numpy())*3600
    train=train[d.min(axis=1)>20.]
    if len(train)<10:raise ValueError("Insufficient independent training sites")
    provenance=dict(templates=TEMPLATES,band_second=BAND,n_candidate_repeats=a.repeats,n_train_repeats=a.train_repeats,
        training_sites=train.site.astype(int).tolist(),cache=str(work),maxmu=MAXMU,prior=PRIOR,
        color_source="target_color_proxy_20261206.csv central_proxy: approximate EE-corrected F356W/F444W ratios",
        selection="Fixed template magnitudes and apparent motions; local random sky sites within +/-3.5 arcsec.",
        psf="Stage-5 EE-constrained radial proxy; not empirical field PSF.",
        code_sha256=hashlib.sha256(Path(__file__).read_bytes()+Path(s3.__file__).read_bytes()+Path(s4.__file__).read_bytes()).hexdigest())
    identity=out/"identity.json"
    if identity.exists() and json.loads(identity.read_text())!=json.loads(json.dumps(provenance)):
        raise RuntimeError("Output identity differs: use a new --out, do not mix caches")
    identity.write_text(json.dumps(provenance,indent=2))
    cache=out/"sites";cache.mkdir(exist_ok=True)
    profiles={b:s3.Profile(b,"ee") for b in ("F444W",BAND)}
    frames=[];records=[]
    for istrain,subset,n in [(True,train,a.train_repeats),(False,valid,a.repeats)]:
        for row in subset.itertuples(index=False):
            try:
                t,m=run_site(row,work,profiles,cache,n,istrain)
                frames.append(t)
            except Exception as exc:
                m=dict(site=int(row.site),status="UNKNOWN",reason=repr(exc))
                (out/f"error_{int(row.site)}.txt").write_text(traceback.format_exc())
            records.append(dict(kind=row.kind,**m))
            atomic_csv(pd.DataFrame(records),out/"site_run_audit.csv")
            say(f"{row.kind} SITE {row.site}: {m['status']} {m['reason']}")
    if not frames:raise RuntimeError("No successful trials")
    t=pd.concat(frames,ignore_index=True)
    results=[];calrows=[];summary=[]
    rng=np.random.default_rng(20261208)
    for tid,(mag,mu,ratio) in TEMPLATES.items():
        sub=t[t.template_id==tid]
        scale,flag,nmatch,nsite=calibration(sub[sub.kind=="area_train"])
        calrows.append(dict(template_id=tid,scale=scale,calibration=flag,n_matched_training_null=nmatch,n_training_sites=nsite))
        ev=score(sub[sub.kind=="candidate"],scale)
        ev["calibration"]=flag;ev["scale"]=scale;results.append(ev)
        # Distinct candidate-site false-motion rate; no tune on these sites.
        null=ev[ev.mu==0];mov=ev[ev.mu>0]
        if len(null)!=len(mov):raise ValueError("Unpaired evaluation trials")
        if len(null):
            rates=null.groupby("site").hit.mean().to_numpy()
            bs=rates[rng.integers(len(rates),size=(2000,len(rates)))].mean(axis=1)
            fpr=float(null.hit.mean());fpr_hi=float(np.quantile(bs,.975))
        else:fpr=fpr_hi=np.nan
        qa=bool(flag=="CALIBRATED" and null.site.nunique()>=20 and fpr<=.01)
        summary.append(dict(template_id=tid,mag444=mag,ratio_f356w=ratio,mu_masyr=mu,
            calibration=flag,scale=scale,heldout_null_n=len(null),heldout_false_motion=int(null.hit.sum()),
            heldout_false_motion_fraction=fpr,site_bootstrap_fpr_upper=fpr_hi,
            heldout_false_motion_wrong_match=int((null.hit&~null.matched).sum()),
            operational_qa_pass=qa,
            note="Nominal Mahalanobis rule; QA is an engineering screen, not calibrated 5-sigma significance."))
    evals=pd.concat(results,ignore_index=True)
    evals.to_csv(out/"candidate_trials.csv.gz",index=False)
    t[t.kind=="area_train"].to_csv(out/"training_null_trials.csv.gz",index=False)
    pd.DataFrame(calrows).to_csv(out/"calibration.csv",index=False)
    audit=pd.DataFrame(records).set_index("site")
    rows=[]
    for tid,(mag,mu,ratio) in TEMPLATES.items():
        sm=next(x for x in summary if x["template_id"]==tid)
        g=evals[evals.template_id==tid]
        for row in candidates.itertuples(index=False):
            q=int(row.site);status=row.status;reason=row.reason
            if status=="TESTED":
                status=audit.loc[q,"status"] if q in audit.index else "UNKNOWN"
                reason=audit.loc[q,"reason"] if q in audit.index else "Missing execution"
            r=dict(template_id=tid,candidate_id=int(row.candidate_id),site=q,ra_deg=row.ra_deg,dec_deg=row.dec_deg,
                status=status,reason=reason,band_second=row.band_second,baseline_year=row.baseline_year,
                n_controls=row.n_controls,control_sigma_e_mas=row.control_sigma_e_mas,control_sigma_n_mas=row.control_sigma_n_mas,
                mag444=mag,ratio_f356w=ratio,mu_masyr=mu,calibration=sm["calibration"],operational_qa_pass=sm["operational_qa_pass"])
            if status=="TESTED":
                h=g[g.site==q];m=h[h.mu>0];n=h[h.mu==0]
                if len(m)!=a.repeats or len(n)!=a.repeats:raise ValueError("Missing trial rows")
                k=int(m.hit.sum());l,u=wilson(k,len(m));f=int(n.hit.sum());fl,fu=wilson(f,len(n))
                r.update(n_moving=len(m),n_null=len(n),n_recovered=k,recovery=k/len(m),recovery_lo=l,recovery_hi=u,
                         n_correct_match=int((m.detected&m.matched).sum()),n_false_motion=f,
                         false_motion=f/len(n),false_motion_lo=fl,false_motion_hi=fu,
                         n_wrong_match=int((m.detected&~m.matched).sum()),
                         noise_second_total_ujy=audit.loc[q,"noise_second_total_ujy"])
            elif status=="NO_PAIR":
                r.update(recovery=0.,recovery_lo=0.,recovery_hi=0.,n_moving=0,n_null=0)
            else:r.update(recovery=np.nan,recovery_lo=0.,recovery_hi=1.,n_moving=0,n_null=0)
            rows.append(r)
    tab=pd.DataFrame(rows).merge(wht[["candidate_id","wht","wht_rank","geometric"]],on="candidate_id",validate="many_to_one")
    tab["tested_recovery_rank"]=tab.where(tab.status=="TESTED").groupby("template_id").recovery.rank(method="min",ascending=False)
    tab.to_csv(out/"candidate_completeness.csv",index=False)
    for sm in summary:
        h=tab[tab.template_id==sm["template_id"]];v=h[h.status=="TESTED"]
        own=h[h.candidate_id==sm["template_id"]].iloc[0]
        sm.update(n_candidates=len(h),n_tested=len(v),n_no_pair=int((h.status=="NO_PAIR").sum()),
            n_unknown=int((h.status=="UNKNOWN").sum()),n_tested_ge_50pct=int((v.recovery>=.5).sum()),
            n_tested_ge_80pct=int((v.recovery>=.8).sum()),mean_recovery_tested=float(v.recovery.mean()) if len(v) else None,
            sample_mean_lower=float(h.recovery.fillna(0).mean()),sample_mean_upper=float(h.recovery.fillna(1).mean()),
            own_location_recovery=float(own.recovery) if np.isfinite(own.recovery) else None,
            own_location_rank=int(own.tested_recovery_rank) if np.isfinite(own.tested_recovery_rank) else None,
            own_location_wht_rank=int(own.wht_rank))
    pd.DataFrame(summary).to_csv(out/"template_summary.csv",index=False)
    (out/"summary.json").write_text(json.dumps(dict(status="COMPLETE_CONDITIONAL_DIAGNOSTIC",
        summaries=summary,n_candidate_trials=len(evals),n_training_trials=int((t.kind=="area_train").sum()),
        notes=["125 candidate locations, not the individual unknown physical parameters of 125 candidates.",
        "NO_PAIR means zero for the selected i2d strategy; UNKNOWN retained [0,1].",
        "Per-site Wilson intervals describe repeated conditional simulation draws; they do not cover PSF/systematic uncertainty.",
        "Template 387132 uses F356W proxy, not its original six-CAL F410M estimator.",
        "No QA failures are converted into validated measurements; nominal recovery retained for diagnostics.",
        "Sample mean is over selected candidate locations, not survey area or UCD population completeness."]),indent=2))
    try:charts(out,tab)
    except Exception: (out/"plot_error.txt").write_text(traceback.format_exc())
    say(pd.DataFrame(summary).to_string(index=False))
    say("CANDIDATE TEMPLATE COMPLETENESS COMPLETE")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--out",type=Path,default=ROOT/"Dave125_PM_candidate_completeness")
    p.add_argument("--repeats",type=int,default=100)
    p.add_argument("--train-repeats",type=int,default=30)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if not a.self_test:
        if a.repeats<20 or a.train_repeats<10:p.error("Insufficient repeats")
        main(a)
