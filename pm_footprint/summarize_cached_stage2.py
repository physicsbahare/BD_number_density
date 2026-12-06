"""Rebuild stage-2 reports only; never downloads or reruns injections."""
import argparse
import hashlib
import inspect
import json
from pathlib import Path
import numpy as np
import pandas as pd
from . import empirical_pm_recovery as s

def fixed_summary(sites, trials, info, out):
    # Keep the original science module bytes unchanged: they key the cache.
    source = inspect.getsource(s.summarize)
    old = 'v=tests.site.map(vals).to_numpy(dtype=float)'
    if source.count(old) != 1:
        raise RuntimeError("Unexpected summarizer version; inspect before recovery")
    source = source.replace(old, 'v=tests.site.map(vals).to_numpy(dtype=float, copy=True)')
    namespace = dict(vars(s))
    exec(compile(source, "<cached-stage2-summary>", "exec"), namespace)
    namespace["summarize"](sites, trials, info, out)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1", type=Path, default=s.ROOT/"Dave125_PM_revision")
    p.add_argument("--out", type=Path, default=s.ROOT/"Dave125_PM_stage2")
    p.add_argument("--repeats", type=int, default=3)
    a = p.parse_args()
    out = a.out.resolve()
    info = json.loads((a.phase1/"summary.json").read_text())
    if info["status"] != "CONDITIONAL_PROXY_COMPLETE_INPUTS":
        raise RuntimeError("Stage 1 incomplete")
    plan_path = out/"site_plan.csv"
    signature = hashlib.sha256(plan_path.read_bytes() +
        Path(s.__file__).read_bytes() + str(a.repeats).encode() +
        info["grid_signature"].encode()).hexdigest()[:16]
    cache = out/("work_"+signature)/"sites"
    if not cache.is_dir():
        raise RuntimeError("Matching cache not found: "+str(cache))
    plan = pd.read_csv(plan_path)
    sites = pd.read_csv(out/"site_audit.csv")
    if (not plan.site.is_unique or not sites.site.is_unique or
        len(sites)!=len(plan) or not sites[plan.columns].equals(plan)):
        raise RuntimeError("Site audit does not match plan")
    if sites.status.isna().any() or not sites.status.isin(["TESTED","UNKNOWN","NO_PAIR"]).all():
        raise RuntimeError("Audit is incomplete; do not summarize")
    expected = {(float(m),float(r),float(mu),k)
        for m,r in s.SCENARIOS for mu in s.MOTIONS for k in range(a.repeats)}
    frames=[]
    for row in sites.itertuples(index=False):
        if row.status != "TESTED":
            continue
        q=int(row.site)
        meta=json.loads((cache/(str(q)+".json")).read_text())
        if meta["site"] != q or meta["status"] != "TESTED":
            raise RuntimeError("Cache metadata mismatch for "+str(q))
        t=pd.read_csv(cache/(str(q)+".csv"))
        keys=set(zip(t.mag,t.ratio,t.mu,t.repeat))
        if len(t)!=len(expected) or keys!=expected or not t.site.eq(q).all() or not t.kind.eq(row.kind).all():
            raise RuntimeError("Incomplete or inconsistent cached trials for "+str(q))
        for col in ["matched","detected"]:
            if not t[col].isin([True,False]).all():
                raise RuntimeError("Invalid boolean flags for "+str(q))
            t[col]=t[col].astype(bool)
        frames.append(t)
    print("Matched cache:",cache,flush=True)
    print(sites.groupby(["kind","status"]).size().to_string(),flush=True)
    if not frames:
        raise RuntimeError("No tested sites; inspect site_audit.csv")
    trials=pd.concat(frames,ignore_index=True)
    print("Validated cached trial rows:",len(trials),flush=True)
    fixed_summary(sites,trials,info,out)
    print("SUMMARY COMPLETE: no FITS downloads or injection reruns",flush=True)

if __name__=="__main__":
    main()
