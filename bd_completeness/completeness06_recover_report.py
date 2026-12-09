#!/usr/bin/env python3
"""Recover stage06 report from completed trial files; no image reads/injections.
Original frozen run and its failure receipt remain unchanged. Requires the
stage06 output corresponding to reviewed archive with 268266 pair trials.
"""
import argparse, json, hashlib, shutil, zipfile, traceback
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd

BANDS=("F444W","F356W","F410M")
MUS=(0.,23.,35.,50.,57.6,100.)
def need(x,msg):
    if not x: raise ValueError(msg)
def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def js(p,x):p.write_text(json.dumps(x,indent=2,default=str)+"\n")
def run(a):
    src=a.source.resolve();out=a.out.resolve()
    need(src!=out and src not in out.parents,"Use a separate new output directory")
    files=("fixed_sites.csv","physical_scenarios.csv","matched_pair_plan.csv",
        "matched_site_audit.csv","stationary_QA.csv","PSF_product_audit.csv",
        "coverage_counts.csv","PSF_heldout_growth.csv","gaia_input_audit.json",
        "product_audit.csv","failure.txt")
    for f in files:need((src/f).is_file(),"Missing "+f)
    sites=pd.read_csv(src/"fixed_sites.csv")
    sc=pd.read_csv(src/"physical_scenarios.csv")
    P=pd.read_csv(src/"matched_pair_plan.csv")
    audit=pd.read_csv(src/"matched_site_audit.csv")
    Q=pd.read_csv(src/"stationary_QA.csv")
    psf=pd.read_csv(src/"PSF_product_audit.csv")
    need(len(sites)==278 and sites.site.is_unique and sites.kind.value_counts().to_dict()=={"area_test":178,"area_train":94,"candidate":6},"Wrong site roster")
    need(len(sc)==42 and sc.scenario.is_unique,"Wrong scenarios")
    keys=["site","band_second"]
    need(len(P)==len(audit)==834 and not P.duplicated(keys).any() and not audit.duplicated(keys).any(),"Invalid pair/audit roster")
    need(set(map(tuple,P[keys].to_numpy()))==set(map(tuple,audit[keys].to_numpy())),"Audit/plan mismatch")
    need(int(audit.n_trials.sum())==268266,"Wrong reviewed run trial count")
    need("assignment destination is read-only" in (src/"failure.txt").read_text(),"Unexpected failure receipt")
    fp=src/"all_trials.csv.gz"
    need(fp.is_file(),"Missing saved all_trials.csv.gz; do not rerun injections until checked")
    t=pd.read_csv(fp)
    need(len(t)==268266 and not t.duplicated(keys+["scenario","mu","repeat"]).any(),"Saved trial rows incomplete or duplicated")
    for k in ("hit","nominal_hit","QA_pass","det_ref","det_second","det_both","matched","detected"):
        need(t[k].isin([True,False]).all(),"Bad boolean "+k)
        t[k]=t[k].astype(bool)
    expected=audit[audit.status.eq("TESTED")].set_index(keys).n_trials.astype(int).sort_index()
    actual=t.groupby(keys).size().sort_index()
    need(actual.equals(expected),"Trial counts differ from successful site audit")
    need(set(t.mu)==set(MUS) and set(t.scenario)==set(sc.scenario),"Unexpected motion/scenario values")
    check=t.merge(Q[["band_second","scenario","QA_pass"]],on=["band_second","scenario"],how="left",suffixes=("","_receipt"),validate="many_to_one")
    need((check.QA_pass==check.QA_pass_receipt).all(),"QA flags differ from receipt")
    need(Q.groupby("band_second").QA_pass.sum().to_dict()=={"F356W":25,"F410M":0,"F444W":0},"Wrong QA receipt")
    # Determine actual trial repetitions from saved rows rather than rerun.
    area=t[t.kind.isin(["area_train","area_test"])]
    n=area.groupby(keys+["scenario","mu"]).size().reset_index(name="n")
    need(set(n[n.mu.eq(0)].n)=={8} and set(n[~n.mu.eq(0)].n)=={3},"Nonuniform repeats")
    a.null_repeats=8;a.repeats=3
    for f in files:shutil.copy2(src/f,out/f)
    print("Verified 268266 saved pair trials; no image/injection work",flush=True)
    test=t[t.kind=="area_test"].copy();test["validated_hit"]=test.hit.astype(float).where(test.QA_pass)
    metrics=["det_ref","det_second","det_both","matched","nominal_hit","validated_hit"]
    # Fixed denominator: 178 held-out sites. Zero only if no pair with the
    # fixed reference, not if product missing or registration/QA failed.
    field=[];base=sites[sites.kind=="area_test"].site.to_numpy(int)
    for b in BANDS:
        no=set(P[(P.band_second==b)&(P.geometry_status!="PAIR_PLANNED")].site)
        for sid in sc.scenario:
            for mu in MUS:
                g=test[(test.band_second==b)&(test.scenario==sid)&(test.mu==mu)]
                for met in metrics:
                    x=g.groupby("site")[met].mean().reindex(base).to_numpy(dtype=float,copy=True);x[np.isin(base,list(no))]=0
                    unk=~np.isfinite(x)
                    field.append(dict(band_second=b,scenario=sid,mu=mu,metric=met,n_sites=len(base),n_unknown=int(unk.sum()),lower=float(np.nan_to_num(x,nan=0).mean()),upper=float(np.where(unk,1,x).mean())))
    pd.DataFrame(field).to_csv(a.out/"fixed_roster_recovery_bounds.csv",index=False)
    # Matched support at the individual trial level. Same site, spectrum,
    # motion, direction, repetition. Compare only identical available rows.
    # QA-passing subset is shared across all compared bands; nominal
    # percentages remain labelled diagnostic, never presented as validated.
    from itertools import combinations
    common=[]
    for bands in (*combinations(BANDS,2),BANDS):
        for met in metrics:
            wide=test.pivot(index=["site","scenario","mu","repeat"],columns="band_second",values=met).reindex(columns=list(bands)).dropna()
            for (sid,mu),v in wide.groupby(level=["scenario","mu"]):
                for b in bands:common.append(dict(comparison="+".join(bands),band_second=b,scenario=sid,mu=mu,metric=met,n_trials=len(v),n_sites=v.index.get_level_values("site").nunique(),fraction=float(v[b].astype(float).mean())))
    pd.DataFrame(common,columns=["comparison","band_second","scenario","mu","metric","n_trials","n_sites","fraction"]).to_csv(a.out/"matched_common_support.csv",index=False)
    # All 272 area sites, including the calibration sites, for explicitly
    # descriptive nominal recovery, never used as held-out validation.
    # The six targeted candidates have their own source-specific spectra.
    allarea=t[t.kind.isin(["area_train","area_test"])]
    allbase=sites[sites.kind.isin(["area_train","area_test"])].site.to_numpy(int)
    descriptive=[]
    for b in BANDS:
        no=set(P[(P.band_second==b)&(P.geometry_status!="PAIR_PLANNED")].site)
        for (sid,mu),g in allarea[allarea.band_second==b].groupby(["scenario","mu"]):
            for met in ("det_ref","det_second","det_both","matched","nominal_hit"):
                v=g.groupby("site")[met].mean().reindex(allbase).to_numpy(dtype=float,copy=True)
                v[np.isin(allbase,list(no))]=0;miss=~np.isfinite(v)
                descriptive.append(dict(band_second=b,scenario=sid,mu=mu,metric=met,n_sites=len(allbase),n_unknown=int(miss.sum()),lower=float(np.nan_to_num(v,nan=0).mean()),upper=float(np.where(miss,1,v).mean())))
    pd.DataFrame(descriptive).to_csv(a.out/"all272_descriptive_recovery.csv",index=False)
    cdesc=[]
    for bands in (*combinations(BANDS,2),BANDS):
        for met in ("det_both","matched","nominal_hit"):
            wide=allarea.pivot(index=["site","scenario","mu","repeat"],columns="band_second",values=met).reindex(columns=list(bands)).dropna()
            for (sid,mu),v in wide.groupby(level=["scenario","mu"]):
                for b in bands:cdesc.append(dict(comparison="+".join(bands),band_second=b,scenario=sid,mu=mu,metric=met,n_trials=len(v),n_sites=v.index.get_level_values("site").nunique(),fraction=float(v[b].astype(float).mean())))
    pd.DataFrame(cdesc,columns=["comparison","band_second","scenario","mu","metric","n_trials","n_sites","fraction"]).to_csv(a.out/"all272_matched_descriptive.csv",index=False)
    # Union over the same injected source, including missing/QA states as
    # lower/upper bounds; no addition of overlapping filter percentages.
    union=[]
    for sid in sc.scenario:
        for mu in MUS:
            v=test[(test.scenario==sid)&(test.mu==mu)].pivot(index=["site","repeat"],columns="band_second",values="validated_hit")
            reps=a.null_repeats if mu==0 else a.repeats
            idx=pd.MultiIndex.from_product([base,range(reps)],names=["site","repeat"])
            v=v.reindex(index=idx,columns=BANDS)
            for b in BANDS:
                no=set(P[(P.band_second==b)&(P.geometry_status!="PAIR_PLANNED")].site)
                v.loc[v.index.get_level_values("site").isin(no),b]=0.
            z=v.to_numpy(float);lo=np.any(z==1,axis=1);hi=lo|np.isnan(z).any(axis=1)
            union.append(dict(scenario=sid,mu=mu,n_trials=len(z),lower=float(lo.mean()),upper=float(hi.mean()),n_indeterminate=int((hi&~lo).sum())))
    pd.DataFrame(union).to_csv(a.out/"matched_union_bounds.csv",index=False)
    t[t.kind=="candidate"].groupby(["site","band_second","scenario","mu","QA_pass"]).agg(n=("hit","size"),both_detection=("det_both","mean"),association=("matched","mean"),nominal_PM=("nominal_hit","mean"),calibrated_PM=("hit","mean")).reset_index().to_csv(a.out/"candidate_site_recovery.csv",index=False)

    # Additional compact report: identical scenario roster, two explicitly
    # different estimands. Nominal performance across the fixed 272 field
    # sites vs QA-validated performance across the fixed 178 evaluation sites.
    d=pd.read_csv(out/"all272_descriptive_recovery.csv")
    h=pd.read_csv(out/"fixed_roster_recovery_bounds.csv")
    rows=[]
    for label,table,metric in (("all272_nominal",d,"nominal_hit"),("heldout178_nominal",h,"nominal_hit"),("heldout178_validated",h,"validated_hit")):
        w=table[table.metric.eq(metric)&table.mu.gt(0)]
        # Keep all 42 scenarios for nominal; for the validated curve report
        # only QA-passing scenarios, NEVER interpret missing QA as a zero.
        if label.endswith("_validated"):
            w=w.merge(Q[["band_second","scenario","QA_pass"]],on=["band_second","scenario"],validate="many_to_one")
            w=w[w.QA_pass]
        for (b,mu),g in w.groupby(["band_second","mu"]):
            rows.append(dict(estimand=label,band_second=b,mu=mu,n_scenarios=g.scenario.nunique(),
                n_sites=int(g.n_sites.iloc[0]),median_lower=float(g.lower.median()),median_upper=float(g.upper.median()),
                median_unknown_sites=float(g.n_unknown.median())))
    r=pd.DataFrame(rows);r.to_csv(out/"meeting_recovery_summary.csv",index=False)
    # Conditional per-band measured-site recovery: different spatial support,
    # included separately and not interpreted as a controlled band comparison.
    cond=[]
    for (b,sid,mu),g in test.groupby(["band_second","scenario","mu"]):
        cond.append(dict(band_second=b,scenario=sid,mu=mu,n_sites=g.site.nunique(),n_trials=len(g),
                         both_detection=g.det_both.mean(),correct_association=g.matched.mean(),
                         nominal_PM=g.nominal_hit.mean(),validated_PM=g.validated_hit.mean(),QA_pass=bool(g.QA_pass.all())))
    pd.DataFrame(cond).to_csv(out/"conditional_measured_site_recovery.csv",index=False)
    # False-motion union at mu=0 is not a moving-source recovery estimate.
    ub=pd.read_csv(out/"matched_union_bounds.csv")
    ub["quantity"]=np.where(ub.mu.eq(0),"stationary_false_motion_union","moving_source_recovery_union")
    ub.to_csv(out/"matched_union_bounds.csv",index=False)
    # Figure only for all-roster nominal comparison, with missing-site bounds.
    # A validated three-way curve is impossible for this reviewed run.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(5.6,3.8),layout="constrained")
    for b,style,marker in zip(BANDS,("-","--",":"),("o","s","^")):
        w=r[(r.estimand=="all272_nominal")&(r.band_second==b)].sort_values("mu")
        x=w.mu.to_numpy(float);lo=w.median_lower.to_numpy(float)*100;hi=w.median_upper.to_numpy(float)*100
        ln,=ax.plot(x,lo,ls=style,marker=marker,label="F444W–"+b)
        ax.fill_between(x,lo,hi,color=ln.get_color(),alpha=.12)
    ax.set(xlabel="Injected proper motion (mas/yr)",ylabel="Nominal recovery / fixed 272 sites (%)",ylim=(0,100))
    ax.legend(frameon=False,fontsize=8)
    fig.savefig(out/"fixed_roster_nominal_recovery.png",dpi=250)
    fig.savefig(out/"fixed_roster_nominal_recovery.pdf")
    plt.close(fig)
    w=audit.assign(ok=audit.status.eq("TESTED")).pivot(index=["kind","site"],columns="band_second",values="ok")
    summary=dict(status="RECOVERED_REPORT_NO_NEW_INJECTIONS",source=str(src),trial_sha256=digest(fp),
        n_pair_trials=len(t),n_sites=278,n_field_sites=272,n_calibration_sites=94,n_heldout_sites=178,n_candidate_sites=6,
        tested_pairs=audit[audit.status.eq("TESTED")].groupby("band_second").size().to_dict(),
        common_three_way_tested_sites=int(w.all(axis=1).sum()),
        qa_pass_by_band=Q.groupby("band_second").QA_pass.sum().to_dict(),
        n_gaia_controls_by_band=psf.groupby("filter").n_gaia_controls.sum().to_dict(),
        n_hybrid_psfs_validated=int(psf.status.eq("GAIA_HYBRID_RELATIVE_GROWTH_VALIDATED").sum()),
        notes=["Original scientific trial files and original failed reporting run preserved.",
        "Same 272 field sites for nominal bounds; 178 held-out sites for calibrated/QA report; six candidates separate.",
        "Zero means no geometric pair for fixed reference; unavailable images, registration failure and QA failure are unknown for relevant metrics.",
        "Bounds reflect missing sites, not statistical confidence intervals. Fixed roster is not an unbiased full-field area sample.",
        "No validated three-filter curve; only one common tested site. All trials use EE proxy PSFs.",
        "Median across scenarios is descriptive, not a physical population weighting."])
    js(out/"summary.json",summary)
    print(json.dumps(summary,indent=2),flush=True)
    print(r.to_string(index=False),flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--source",required=True,type=Path);p.add_argument("--out",required=True,type=Path);a=p.parse_args()
    a.out=a.out.resolve()
    a.out.mkdir(parents=True,exist_ok=False)
    rc=0
    try:run(a)
    except Exception:
        rc=1;traceback.print_exc();(a.out/"recovery_failure.txt").write_text(traceback.format_exc())
    finally:
        with zipfile.ZipFile(a.out/"review_Dave_matched_recovered.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in (".csv",".json",".txt",".png",".pdf"):z.write(f,f.name)
        print("REVIEW_ZIP="+str(a.out/"review_Dave_matched_recovered.zip"),flush=True)
    raise SystemExit(rc)
if __name__=="__main__":main()
