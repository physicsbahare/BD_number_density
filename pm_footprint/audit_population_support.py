"""Audit why the exact Dave population fold is unsupported; reuse all existing products.

No new imaging, no change to QA thresholds or atmosphere weights. The original
fold treated any NaN corner of a linear interpolation cell as completely
unknown. Propagate [0,1] through the same linear interpolation instead, so
only the actual weight of missing corners is unknown. Never extrapolate.
Report disjoint missing-support causes and weighted population histograms.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator as RGI
from .population_pm_fold import KEY,KIN,SOLAR,ROOT,interpolator,parallax_rate,model_draw_summary

CAUSES=["no_pair","missing_site","outside_mag","outside_ratio","outside_motion","qa_or_missing_corner","supported"]
COLS=["N_geo","old_lower","old_upper","old_unsupported","partial_lower","partial_upper","partial_unknown"]+CAUSES
EDGES={"mag":[-np.inf,18,20,22.2,24.2,25.2,26.2,27.2,28,29,np.inf],
       "ratio":[0,.001,.003,.01,.03,.1,.3,1,3,10,np.inf],
       "mu":[0,10,20,35,50,75,100,200,400,800,1200,2000,np.inf]}

def bound_interpolators(it):
    z=it.values
    finite=np.isfinite(z)
    low=RGI(it.grid,np.where(finite,np.clip(z,0,1),0.),bounds_error=False,fill_value=0.)
    unknown=RGI(it.grid,(~finite).astype(float),bounds_error=False,fill_value=1.)
    return low,unknown

def self_test():
    it=RGI(([0.,1.],[0.,1.]),np.array([[.4,np.nan],[.8,.6]]),bounds_error=False,fill_value=np.nan)
    lo,unk=bound_interpolators(it)
    assert np.isclose(lo([[.5,.5]])[0],.45)
    assert np.isclose(unk([[.5,.5]])[0],.25)
    assert np.isclose(lo([[0.,0.]])[0],.4) and unk([[0.,0.]])[0]==0.
    assert lo([[2.,.5]])[0]==0. and unk([[2.,.5]])[0]==1.
    print("Partial interpolation bound tests passed",flush=True)

def run(a):
    out=a.out;out.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((a.population/"population_manifest.json").read_text())
    summary=json.loads((a.grid/"summary.json").read_text())
    if manifest.get("source_type")!="EXACT_DAVE26P2_NOTEBOOK" or manifest.get("status")!="BASELINE_REPRODUCED" or not manifest.get("spatial_histogram_exact"):
        raise ValueError("Require exact validated Dave export")
    if summary.get("status")!="QA_SCREENED_CONDITIONAL_GRID":raise ValueError("Require screened grid")
    if hashlib.sha256((a.population/"photometric_models.csv").read_bytes()).hexdigest()!=manifest["photometric_models_sha256"]:raise ValueError("Model checksum mismatch")
    base=pd.read_csv(a.population/"photometric_models.csv")
    sites=pd.read_csv(a.phase2/"site_audit.csv").query("kind=='area_test'").set_index("site")
    audit=pd.read_csv(a.grid/"audit.csv").set_index("site")
    recovery=pd.read_csv(a.grid/"site_recovery.csv.gz").query("kind=='area_test'")
    inter={}
    for q,g in recovery.groupby("site"):
        if q not in sites.index or q not in audit.index or audit.loc[q,"status"]!="TESTED":raise ValueError("Grid site mismatch")
        it,same=interpolator(g)
        lo,unk=bound_interpolators(it)
        s=sites.loc[q];u=audit.loc[q]
        inter[q]=(it,lo,unk,same,g.band_second.iloc[0],parallax_rate(s.ra_deg,s.dec_deg,u.mjd_ref,u.mjd_second))
    rng=np.random.default_rng(20261206)
    vels={c:rng.normal(0,np.asarray(sig),size=(a.nvel,3))+np.array([0,lag,0])-SOLAR for c,(sig,lag) in KIN.items()}
    hist={}; rec=[];byband=[];seen=0
    model_n=base.groupby(["teff_lo","teff_hi","component"]).model_id.nunique().to_dict()
    for x in pd.read_csv(a.population/"population_nodes.csv.gz",chunksize=50000):
        if not x.site.isin(sites.index).all():raise ValueError("Unknown population site")
        x[COLS]=0.;x["N_geo"]=x.weight
        for (q,comp),g in x.groupby(["site","component"]):
            ids=g.index;w=g.weight.to_numpy()
            if sites.loc[q,"status"]=="NO_PAIR":
                x.loc[ids,"no_pair"]=w;continue
            if q not in inter:
                x.loc[ids,["old_upper","old_unsupported","partial_upper","partial_unknown","missing_site"]]=np.repeat(w[:,None],5,axis=1)
                continue
            it,lo,unk,same,band,(e,n,px)=inter[q]
            v=vels[comp];tang=np.c_[v@e,v@n]
            mu=np.linalg.norm((1000/4.74047*tang[None,:,:]+px[None,None,:])/g.distance_pc.to_numpy()[:,None,None],axis=2)
            ratio=np.ones(len(g)) if same else g["ratio_"+band.lower()].to_numpy()
            mm=np.broadcast_to(g.m444.to_numpy()[:,None],mu.shape)
            rr=np.broadcast_to(np.log(ratio)[:,None],mu.shape)
            pts=np.stack([mm,rr,mu],axis=-1)
            pr=it(pts);bad=~np.isfinite(pr)
            low=np.where(bad,0.,np.clip(pr,0,1));high=np.where(bad,1.,np.clip(pr,0,1))
            pl=np.clip(lo(pts),0,1);pu=np.clip(unk(pts),0,1)
            if np.any(pl+pu>1+1e-9):raise AssertionError("Invalid interpolated bounds")
            if np.any(pl+1e-9<low) or np.any(pl+pu>high+1e-9):raise AssertionError("Partial bounds must refine original")
            for c,val in [("old_lower",low),("old_upper",high),("old_unsupported",bad),
                          ("partial_lower",pl),("partial_upper",pl+pu),("partial_unknown",pu)]:
                x.loc[ids,c]=w*val.mean(axis=1)
            # Disjoint priority order; joint failures go to first failing axis.
            bm=(mm<it.grid[0][0])|(mm>it.grid[0][-1])
            br=(rr<it.grid[1][0])|(rr>it.grid[1][-1])
            bv=(mu<it.grid[2][0])|(mu>it.grid[2][-1])
            masks=[bm,~bm&br,~bm&~br&bv,~bm&~br&~bv&bad,~bad]
            for c,val in zip(CAUSES[2:],masks):x.loc[ids,c]=w*val.mean(axis=1)
            # Equal weight per sampled atmospheric model within each bin/component.
            ww=w/np.array([model_n[k] for k in g[KEY[:3]].itertuples(index=False,name=None)])
            for var,vals in [("mag",g.m444.to_numpy()),("ratio",ratio),("mu",mu.ravel())]:
                weight=np.repeat(ww/a.nvel,a.nvel) if var=="mu" else ww
                h=np.histogram(vals,bins=EDGES[var],weights=weight)[0]
                key=(band,var)
                hist[key]=hist.get(key,np.zeros(len(h)))+h
            b=x.loc[ids,CAUSES+["N_geo","partial_unknown"]].copy()
            b["band"]=band;b["model_weight"]=ww/w.clip(min=1e-300)
            for c in CAUSES+["N_geo","partial_unknown"]:b[c]*=b.model_weight
            byband.append(b.groupby("band")[CAUSES+["N_geo","partial_unknown"]].sum())
        if not np.allclose(x[CAUSES].sum(axis=1),x.weight,rtol=1e-7,atol=1e-13):
            raise AssertionError("Support causes do not partition population weight")
        rec.append(x.groupby(KEY,as_index=False)[COLS].sum());seen+=len(x)
        print("Audited nodes",seen,flush=True)
    if seen!=manifest["nodes"]:raise ValueError("Population node count mismatch")
    vals=pd.concat(rec,ignore_index=True).groupby(KEY,as_index=False).sum()
    models=base.merge(vals,on=KEY,how="left",validate="one_to_one").fillna(0.)
    models.to_csv(out/"support_by_model.csv",index=False)
    bybin=model_draw_summary(models,["N_phot"]+COLS,int(manifest["seed"]))
    bybin.to_csv(out/"support_by_teff.csv",index=False)
    # Sums of bin medians reproduce original reporting, but medians need not add.
    report={c:float(bybin[c+"_p50"].sum()) for c in ["N_phot"]+COLS}
    report["old_unsupported_fraction_of_geo"]=report["old_unsupported"]/report["N_geo"]
    report["partial_unknown_fraction_of_geo"]=report["partial_unknown"]/report["N_geo"]
    old=a.previous/"population_pm_summary.json"
    if old.is_file():
        previous=json.loads(old.read_text())
        if previous["n_velocity_draws"]!=a.nvel:raise ValueError("Previous comparison has different velocity count")
        for c,key in [("N_phot","N_phot"),("N_geo","N_geo"),("old_lower","N_pm_lower"),("old_upper","N_pm_upper"),("old_unsupported","N_unsupported")]:
            if not np.isclose(report[c],previous[key],rtol=1e-7,atol=1e-9):raise RuntimeError("Original fold not reproduced: "+c)
        report["original_fold_reproduced"]=True
    # Model-grid means are additive, unlike sum-of-bin medians.
    report["additive_model_grid_mean"]={c:float(models.groupby(KEY[:3])[c].mean().sum()) for c in ["N_phot"]+COLS}
    report["n_velocity_draws"]=a.nvel
    report["notes"]=["Bounds conditional on original linear interpolation model, no extrapolation.",
        "Missing-corner interpolation propagates [0,1], not an assumed value.",
        "Cause priority: missing site, magnitude, color, motion, QA/missing corner; overlaps assigned once.",
        "The histograms and band weights use additive means across sampled atmosphere models, not bin medians.",
        "No change to QA thresholds or underlying astrometric tests."]
    (out/"support_summary.json").write_text(json.dumps(report,indent=2))
    if byband:pd.concat(byband).groupby(level=0).sum().to_csv(out/"support_by_band.csv")
    rows=[]
    for (band,var),h in hist.items():
        for i,value in enumerate(h):
            rows.append(dict(band=band,parameter=var,lo=EDGES[var][i],hi=EDGES[var][i+1],mean_expected_weight=value))
    pd.DataFrame(rows).to_csv(out/"weighted_population_histograms.csv",index=False)
    print(json.dumps(report,indent=2),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--population",type=Path,default=ROOT/"Dave125_PM_exact_population/export")
    p.add_argument("--grid",type=Path,default=ROOT/"Dave125_PM_stage4/grid_screened")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--previous",type=Path,default=ROOT/"Dave125_PM_exact_population/fold32")
    p.add_argument("--out",type=Path,default=ROOT/"Dave125_PM_support_audit")
    p.add_argument("--nvel",type=int,default=32)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if not a.self_test:run(a)
