"""Prospective QA screens for the staged ablation and extended grid.

These are operational quality gates, NOT a claim of calibrated 5-sigma tails.
A rejected grid stratum becomes unknown in the population fold; never zero.
"""
import argparse,json,shutil
from pathlib import Path
import pandas as pd
import numpy as np

def ablation_gate(path):
    t=pd.read_csv(path/"trials.csv.gz")
    s=json.loads((path/"summary.json").read_text())
    keys=["site","mag","ratio","mu","repeat"]
    counts=t.groupby(keys).variant.nunique()
    if counts.min()!=3 or counts.max()!=3 or t.duplicated(keys+["variant"]).any():
        raise RuntimeError("Ablation variants do not share identical complete trial keys")
    n=t[(t.kind=="area_test")&(t.variant=="ee_consistent")&(t.mu==0)]
    if len(n)==0:raise RuntimeError("No independent stationary evaluation")
    rate=float(n.hit.mean())
    central=n[(n.ratio==.3)]
    checks=dict(site_coverage=s["completed_sites"]/s["attempted_sites"]>=.95,
        stationary_false_motion_le_1pct=rate<=.01,
        central_training_calibrated=bool(len(central) and (central.calibration=="CALIBRATED").all()))
    report=dict(passed=all(checks.values()),checks=checks,n_stationary=len(n),
         false_motion=int(n.hit.sum()),false_motion_fraction=rate,
         matched_stationary_false_motion=int((n.hit&n.matched).sum()),
         note="A predeclared engineering screen to decide whether to spend compute on expanded grid, not a publication significance calibration.")
    (path/"gate.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
    return report["passed"]

def grid_gate(path,out):
    t=pd.read_csv(path/"trials.csv.gz")
    summary=json.loads((path/"summary.json").read_text())
    if summary["mode"]!="grid":raise ValueError("Require grid mode")
    n=t[(t.kind=="area_test")&(t.mu==0)]
    rows=[]
    for (band,mag,ratio),g in n.groupby(["band_second","mag","ratio"]):
        calibrated=bool((g.calibration=="CALIBRATED").all())
        # Absolute false-motion rate is a coarse QA check. Small groups
        # cannot establish reliability and are kept unsupported.
        passed=bool(calibrated and len(g)>=60 and g.site.nunique()>=20
                    and g.hit.mean()<=.01)
        rows.append(dict(band_second=band,mag=mag,ratio=ratio,n=len(g),
              n_sites=g.site.nunique(),false_motion=int(g.hit.sum()),
              false_motion_fraction=float(g.hit.mean()),matched_false_motion=int((g.hit&g.matched).sum()),
              calibrated=calibrated,qa_pass=passed))
    q=pd.DataFrame(rows)
    if q.empty:raise RuntimeError("No grid nulls")
    out.mkdir(parents=True,exist_ok=True);q.to_csv(out/"grid_qa.csv",index=False)
    d=pd.read_csv(path/"site_recovery.csv.gz")
    d=d.merge(q[["band_second","mag","ratio","qa_pass"]],on=["band_second","mag","ratio"],how="left",validate="many_to_one")
    rejected=~d.qa_pass.eq(True)
    d.loc[rejected,"calibration"]="QA_REJECTED_OR_UNSUPPORTED"
    d.drop(columns="qa_pass").to_csv(out/"site_recovery.csv.gz",index=False)
    shutil.copy2(path/"audit.csv",out/"audit.csv")
    summary.update(status="QA_SCREENED_CONDITIONAL_GRID",source_grid=str(path),
         supported_strata=int(q.qa_pass.sum()),total_strata=len(q),
         rejected_site_grid_rows=int(rejected.sum()),
         qa_note="Band-specific training null calibration and held-out false-motion screen; rejected strata remain unknown. This is not an empirical 5-sigma tail.")
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    print(q.to_string(index=False))
    return bool(q.qa_pass.any())

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ablation",type=Path);p.add_argument("--grid",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args()
    if a.ablation: ok=ablation_gate(a.ablation)
    elif a.grid and a.out:ok=grid_gate(a.grid,a.out)
    else:p.error("Specify --ablation, or --grid and --out")
    raise SystemExit(0 if ok else 3)
