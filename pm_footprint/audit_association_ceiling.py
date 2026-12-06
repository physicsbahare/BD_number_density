"""Diagnostic ceiling on recovery from correctly associated Stage-5 trials.

No new injections, no changed detection policy, no relaxation of QA. A correctly
recovered moving injection is necessarily correctly associated. At rejected grid
vertices, replace the old [0,1] *empirical interpolation allowance* by [0,k/n],
where k/n is the correctly-associated fraction in the original injection trials.
This is NOT a statistical upper confidence bound on the true recovery probability:
there are only three injections per site/cell. Keep the original [0,1] audit as
the primary conservative result. Untested sites and out-of-grid parameters retain
the full [0,1] allowance. The original validated lower estimate is unchanged.
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator as RGI
from . import audit_population_support as audit

ROOT=Path("/mnt/E_202/JWST")
KEY=["site","band_second","mag","ratio","mu"]

def validated_matches(raw,screened):
    cols=KEY+["kind","repeat","detected","matched","hit"]
    t=pd.read_csv(raw,usecols=cols)
    t=t[t.kind.eq("area_test")].copy()
    if t.duplicated(KEY+["repeat"]).any():
        raise ValueError("Duplicate original injection keys")
    for c in ("detected","matched","hit"):
        if not t[c].isin([True,False]).all():
            raise ValueError("Invalid boolean trial column "+c)
    t["correct"]=t.detected & t.matched
    if ((t.mu>0)&t.hit&~t.correct).any():
        raise ValueError("Moving hit not correctly associated")
    v=t.groupby(KEY,as_index=False).agg(n_raw=("correct","size"),
        matched_fraction=("correct","mean"),raw_hit=("hit","mean"))
    s=pd.read_csv(screened)
    s=s[s.kind.eq("area_test")].copy()
    z=s.merge(v,on=KEY,how="outer",validate="one_to_one",indicator=True)
    if not z._merge.eq("both").all() or not (z.n==z.n_raw).all():
        raise ValueError("Raw trials and screened grid do not have identical keys/counts")
    if not np.allclose(z.recovery,z.raw_hit,rtol=0,atol=1e-10):
        raise ValueError("Raw hit fraction differs from screened grid")
    if not (z.n_raw==3).all():
        raise ValueError("Expected exact Stage-5 three-repeat design")
    if not z.matched_fraction.between(0,1).all():
        raise ValueError("Invalid association fraction")
    return z

def ceiling_grid(g,it,same):
    h=g.copy()
    if same:
        # Match the original equal-weight pooling of ratios for same-band
        # injections (all have identical sample counts).
        h["ratio"]=1.
        h=h.groupby(["mag","ratio","mu"],as_index=False).matched_fraction.mean()
    idx=pd.MultiIndex.from_product([it.grid[0],np.exp(it.grid[1]),it.grid[2]],
                                   names=["mag","ratio","mu"])
    # Ratio values reconstructed from log grid may differ by floating
    # rounding. Match the original sorted ratio coordinates, not a float
    # round-trip through exp(log(r)).
    ratios=np.sort(h.ratio.unique())
    if len(ratios)!=len(it.grid[1]) or not np.allclose(np.log(ratios),it.grid[1],rtol=0,atol=1e-12):
        raise ValueError("Association/recovery color axes differ")
    idx=pd.MultiIndex.from_product([it.grid[0],ratios,it.grid[2]],names=["mag","ratio","mu"])
    if h.duplicated(["mag","ratio","mu"]).any():
        raise ValueError("Duplicate association cells")
    c=h.set_index(["mag","ratio","mu"]).matched_fraction.reindex(idx).to_numpy().reshape(it.values.shape)
    if not np.isfinite(c).all():
        raise ValueError("Association ceiling grid incomplete")
    c=np.clip(c,0,1)
    c[:,:,it.grid[2]==0]=0.
    known=np.isfinite(it.values)
    if np.any(it.values[known]>c[known]+1e-10):
        raise ValueError("Correct recovery exceeds association ceiling")
    return c

def bounds(it,cap):
    z=it.values; known=np.isfinite(z)
    lo=RGI(it.grid,np.where(known,np.clip(z,0,1),0.),
           bounds_error=False,fill_value=0.)
    allowance=RGI(it.grid,np.where(known,0.,cap),
                  bounds_error=False,fill_value=1.)
    return lo,allowance

def self_test():
    it=RGI(([25.,26.],np.log([.1,.3]),[0.,50.]),
           np.array([[[0.,.6],[0.,.8]],[[0.,np.nan],[0.,.4]]]),
           bounds_error=False,fill_value=np.nan)
    cap=np.array([[[0.,1.],[0.,1.]],[[0.,1/3],[0.,1.]]])
    lo,u=bounds(it,cap)
    pts=[[26.,np.log(.1),50.],[25.,np.log(.1),50.],[28.,np.log(.1),50.]]
    assert np.allclose(lo(pts),[0.,.6,0.])
    assert np.allclose(u(pts),[1/3,0.,1.])
    # Known and unknown vertices contribute their actual linear weights.
    mid=[[25.5,(np.log(.1)+np.log(.3))/2,50.]]
    assert np.isclose(lo(mid)[0],.45)
    assert np.isclose(u(mid)[0],1/12)
    print("Association-ceiling interpolation tests passed",flush=True)

def main(a):
    audit.self_test()
    self_test()
    src=a.grid.parent/"grid"/"trials.csv.gz"
    summary=json.loads((a.grid/"summary.json").read_text())
    if summary.get("maxmu")!=100 or summary.get("n_trials")!=220320:
        raise ValueError("Require exact Stage-5 narrow-search grid")
    if summary.get("status")!="QA_SCREENED_CONDITIONAL_GRID":
        raise ValueError("Require original QA screened grid")
    z=validated_matches(src,a.grid/"site_recovery.csv.gz")
    caps={int(q):g for q,g in z.groupby("site")}
    original_interpolator=audit.interpolator
    original_bounds=audit.bound_interpolators
    def wrapped_interpolator(g):
        it,same=original_interpolator(g)
        q=int(g.site.iloc[0])
        it.association_ceiling=ceiling_grid(caps[q],it,same)
        return it,same
    def wrapped_bounds(it):
        return bounds(it,it.association_ceiling)
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"DIAGNOSTIC_ONLY.txt").write_text(__doc__)
    q=z[(z.mu>0)&z.calibration.ne("CALIBRATED")]
    q.groupby(["band_second","mag","ratio","mu"],as_index=False).agg(
        sites=("site","nunique"),trials=("n_raw","sum"),
        mean_correct_association=("matched_fraction","mean"),
        mean_nominal_hit=("raw_hit","mean")).to_csv(a.out/"rejected_cell_association.csv",index=False)
    try:
        audit.interpolator=wrapped_interpolator
        audit.bound_interpolators=wrapped_bounds
        audit.run(a)
    finally:
        audit.interpolator=original_interpolator
        audit.bound_interpolators=original_bounds
    p=a.out/"support_summary.json"
    r=json.loads(p.read_text())
    original=json.loads((a.previous.parent/"support_audit"/"support_summary.json").read_text())
    if r.get("original_fold_reproduced") is not True:
        raise ValueError("Original strict Stage-5 fold not reproduced")
    for name in ("N_phot","N_geo","partial_lower"):
        if not np.isclose(r[name],original[name],rtol=1e-7,atol=1e-9):
            raise ValueError("Original Stage-5 estimate changed: "+name)
    if r["partial_upper"]>original["partial_upper"]+1e-9:
        raise ValueError("Association ceiling did not refine original allowance")
    r["status"]="EMPIRICAL_ASSOCIATION_CEILING_DIAGNOSTIC"
    r["original_partial_upper"]=original["partial_upper"]
    r["original_partial_unknown"]=original["partial_unknown"]
    r["association_ceiling_upper"]=r["partial_upper"]
    r["association_ceiling_allowance"]=r["partial_unknown"]
    r["notes"]=[
        "Diagnostic only: correctly matched empirical fractions bound the hits of the actual sampled injections, not the true completeness probability.",
        "At QA-rejected vertices use [0, empirical correct association fraction]; QA flags unchanged.",
        "Three repeats per cell; sampling uncertainty, spatial correlation and PSF model uncertainty are not covered.",
        "The original partial lower is preserved. Original [0,1] allowance remains the primary conservative result.",
        "The partial_unknown fields in this output are remaining empirical allowance, NOT the fraction of population with unknown calibration.",
        "No extrapolation. Missing sites/out-of-grid motion retain [0,1].",
        "No new images or injections; original population/velocities and QA thresholds unchanged."]
    p.write_text(json.dumps(r,indent=2))
    print(json.dumps(r,indent=2),flush=True)
    print("ASSOCIATION CEILING DIAGNOSTIC COMPLETE",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--population",type=Path,default=ROOT/"Dave125_PM_exact_population/export")
    p.add_argument("--grid",type=Path,default=ROOT/"Dave125_PM_stage5/grid_screened")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--previous",type=Path,default=ROOT/"Dave125_PM_stage5/fold32")
    p.add_argument("--out",type=Path,default=ROOT/"Dave125_PM_stage5_association_ceiling")
    p.add_argument("--nvel",type=int,default=32)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    else:main(a)
