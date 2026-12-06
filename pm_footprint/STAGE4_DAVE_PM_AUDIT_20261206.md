# Stage 4: Dave PM recovery and population integration audit (2026-12-06)

## Observed Stage 3 issue

Uploaded `Dave125_PM_stage3_ALL_results.tar.gz` and Stage 2 raw injections:
m444=26.2, Fsecond/F444=0.1, mu=50 mas/yr, held-out test (534 trials).

| Quantity | Stage 2 | Stage 3 EE |
|---|---:|---:|
| Detected/associated | 469 | 131 |
| Truth-matched | 455 | 109 |
| Recovered apparent motion | 377 | 36 |
| Median recorded second SNR | 7.0827 | 5.8921 |

Stage 3 reasons: SECOND_MISSING=385, REF_MISSING_OR_AMBIGUOUS=8, MASKED=7, AMBIGUOUS_SECOND=3, ACCEPTED=131. Stage 3 null scale=1.423627 vs 1.0 Stage 2. On the same Stage 3 injected images, the old Gaussian fitting/brightest-peak pipeline recovered 16/534; this excludes new source matching as the sole explanation.

Analytic white-noise calculation using the Stage 3 pixel-integrated circular EE proxy and background-projected fitting stamp gives EE/Gaussian norm ratio about 0.44–0.45 for F356W (30/60 mas sampling). This is a model calculation, not a measured JWST PSF throughput. The EE profile is nonunique. The Stage 3 approximate noise throughput conversion is not equivalent to direct noise calibration of the fitted PSF flux. The new ablation separates the PSF change and noise-estimator change, using common injected positions/flux/motion and independent held-out null evaluation.

## Original 387132 detector exposure set

Frozen source: proper_motion_86 commit 84c4d30f94a6c8725a6eaa1d39fac6fa1ea68eef, scripts/export_387132_original_cal_stamps.py. Four F444W CALs jw01727139001_04101_0000[1-4]_nrcblong_cal.fits and two F410M CALs jw06434296001_06201_0000[1-2]_nrcalong_cal.fits. Reuse pinned existing full-epoch estimator (86914cddb088cd0172d43eaeb9c527cf7ed7cef4). No substitute i2d exposure is accepted. Request 100 clean sites; report actual achieved site number and all failures.

## Original Dave photometric baseline

Saved run manifest: 573 joint catalog-derived depth zones, 0.5304 deg2, 2.003 expected photometric passes, measured m444<26.2. Corrected total f_*/new_e_* system, no additional EE. The original notebook is Dave_ZhenKai_UCD_NumberDensity_F444W_26p2.ipynb; archived inventory locates it under /home/bahareh/Downloads on the original laptop, not necessarily Vertecs. The 573-zone input is zhenkai_joint_fourband_depth_zones.csv. The zone histogram alone has no spatial match to the PM sample; exact spatial depth weights are still required. No forcing a substitute model to 2.003.

## Execution

```bash
conda activate phd
cd ~/BD_number_density
git pull --ff-only origin main
mkdir -p /mnt/E_202/JWST/Dave125_PM_stage4
nohup bash pm_footprint/run_pm_stage4.sh > /mnt/E_202/JWST/Dave125_PM_stage4/run.log 2>&1 &
```

Outputs: stage4 step_status.tsv, ablation tables/QA, exact CAL results, screened expanded grid and density input inventory. Final or partial report: ~/Dave125_PM_stage4_results.tar.gz. A fold runs only if a validated original population export exists. The engineering QA rate thresholds are not a publication-level tail calibration. Grid search to 800 mas/yr is a separately calibrated policy, not a claim that the manuscript originally searched that range. All unsupported cells remain unknown in the fold.

New code requires server validation; the synthetic tests precede any new image-based computation. Existing stage 1–3 outputs remain unchanged.
