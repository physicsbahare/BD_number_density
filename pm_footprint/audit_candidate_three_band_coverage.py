"""Read-only candidate-level coverage audit for the next injection experiment.
Uses the validated Stage-1 i2d noise caches; no FITS downloads or injections.
All 125 candidates retained. Coverage is limited to the original archive,
>=365-day i2d pair selection and valid Stage-1 sampled noise.
"""
from pathlib import Path
import argparse
import json
import zipfile
import numpy as np
import pandas as pd
from . import empirical_pm_recovery as old

BANDS = ("F356W", "F410M", "F444W")

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1", type=Path, default=old.ROOT/"Dave125_PM_revision")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    info, rows, pairs, keep, grid, cand, ra, dec = old.reconstruct(a.phase1)
    if len(cand) != 125 or not cand.candidate_id.is_unique:
        raise ValueError("Unexpected candidate roster")
    ids = np.arange(len(grid), len(grid)+len(cand))
    a.out.mkdir(parents=True, exist_ok=False)
    err = {}
    for i in sorted(keep):
        f = a.phase1/"cache"/(rows[i]["obs_id"]+"_"+info["grid_signature"]+".npz")
        with np.load(f, allow_pickle=False) as z:
            ix, e = z["ix"], z["err"]
            if len(ix)!=len(e) or np.any(np.diff(ix)<=0) or np.any(~np.isfinite(e)) or np.any(e<=0):
                raise ValueError("Invalid noise cache: "+str(f))
            k = np.searchsorted(ix, ids)
            ok = k<len(ix)
            ok[ok] &= ix[k[ok]]==ids[ok]
            v = np.full(len(ids), np.nan)
            v[ok] = e[k[ok]]
            err[i] = v
    images, eligible = [], []
    for i, v in err.items():
        r = rows[i]
        if r["band"] not in BANDS:
            continue
        for j in np.flatnonzero(np.isfinite(v)):
            images.append(dict(candidate_id=int(cand.candidate_id.iloc[j]), band=r["band"],
                obs_id=r["obs_id"], filename=r["filename"], t0_mjd=r["t0"], t1_mjd=r["t1"],
                stage1_noise_proxy=v[j]))
    for i,j in pairs:
        r,s=rows[i],rows[j]
        if r["band"]!="F444W" or s["band"] not in BANDS:
            continue
        dt=max(r["t0"]-s["t1"],s["t0"]-r["t1"])/365.25
        for k in np.flatnonzero(np.isfinite(err[i]) & np.isfinite(err[j])):
            eligible.append(dict(candidate_id=int(cand.candidate_id.iloc[k]), second_band=s["band"],
                ref_obs=r["obs_id"], second_obs=s["obs_id"], ref_file=r["filename"], second_file=s["filename"],
                baseline_gap_year=dt, ref_noise_proxy=err[i][k], second_noise_proxy=err[j][k]))
    im=pd.DataFrame(images,columns=["candidate_id","band","obs_id","filename","t0_mjd","t1_mjd","stage1_noise_proxy"])
    ep=pd.DataFrame(eligible,columns=["candidate_id","second_band","ref_obs","second_obs","ref_file","second_file","baseline_gap_year","ref_noise_proxy","second_noise_proxy"])
    tab=cand[["candidate_id","ra_deg","dec_deg"]].copy()
    for b in BANDS:
        ni=im[im.band.eq(b)].groupby("candidate_id").size()
        pp=ep[ep.second_band.eq(b)]
        npair=pp.groupby("candidate_id").size()
        gap=pp.groupby("candidate_id").baseline_gap_year.max()
        tab["n_images_"+b]=tab.candidate_id.map(ni).fillna(0).astype(int)
        tab["n_pairs_"+b]=tab.candidate_id.map(npair).fillna(0).astype(int)
        tab["max_gap_year_"+b]=tab.candidate_id.map(gap)
    tab["any_pair"]=tab[["n_pairs_"+b for b in BANDS]].gt(0).any(axis=1)
    tab.to_csv(a.out/"candidate_coverage.csv",index=False)
    im.to_csv(a.out/"candidate_images.csv.gz",index=False)
    ep.to_csv(a.out/"candidate_pairs.csv.gz",index=False)
    summary=dict(n_candidates=len(tab),n_any_pair=int(tab.any_pair.sum()),
        n_candidates_by_second_band={b:int(tab["n_pairs_"+b].gt(0).sum()) for b in BANDS},
        n_images_by_band={b:int(tab["n_images_"+b].gt(0).sum()) for b in BANDS},
        scope="Original validated Stage-1 i2d cache and 365-day minimum gap; not complete archive or forced photometry.",
        next_step="Measure individual fluxes and uncertainties in covered bands before injections; retain missing/upper limits distinctly.")
    (a.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2),flush=True)
    with zipfile.ZipFile(a.out/"coverage_review.zip","w",compression=zipfile.ZIP_DEFLATED) as z:
        for name in ("candidate_coverage.csv","candidate_images.csv.gz","candidate_pairs.csv.gz","summary.json"):
            z.write(a.out/name,name)

if __name__=="__main__":
    main()
