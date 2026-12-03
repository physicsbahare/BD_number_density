# Brown_Dwarf_Search 479: number-density progress

Date: 2026-12-03. **BLOCKED at real-data preflight and frozen-selection reproduction. No scientific count has been calculated or adopted.**

## Scope and provenance

This is the F444W-detected Zhen-Kai v13 (historical 3,280,023-row parent catalog), 479 primary measured-color candidates. Stages 2765 -> 1505 -> 479 are supplied targets, not reproduced here. Keep the 42 positive weak-F277W candidates; do not add 653 upper-limit objects. Not Ali45, Dave125, Shabgard, or the separate 2,266,339-row LW catalog.

Reference commit: 4faf8b67f00d8c6571ffc8ca032164d41223d8af on feat/ali-f814w-real-data-20261126. All six requested documentation paths and twelve source/data paths retrieved through GitHub; the source function inventories and full Galactic-density/radial-integration implementations were inspected. No upstream code changed. Separate branch feat/brown-dwarf-search-479-number-density was created from the pinned commit. All new files are under brown_dwarf_search_479/. The separate Brown_Dwarf_Search repository lookup returned 404, so this branch is the authorized alternative. Code commits: ebc4189f96d93f1012fd384525039fd8b74d6db9 (selection); 43692367b4e03aed4d70d55be696c7296064b967 (preflight).

The local project reference Brown_Dwarf_ML_PROJECT_REFERENCE(1).md, especially sections 4, 5, 7 and 10, distinguishes the F444W and LW catalogs and records that the final morphology rule is not calibrated. The transferred candidate table's hash differs from the historical freeze manifest; verify exact identities against the original primary roster, not just row count.

## Actual execution status

- The available execution environment was an isolated container, not Vertecs. Neither project checkout nor E_202 was mounted; SSH unavailable; direct git remote lookup failed DNS. GitHub connector worked. No raw files downloaded.
- Executed bds_selection.py locally: PASS (100,000 synthetic positive-flux rows agree with direct magnitude-space selection; strict F444W S/N and magnitude, inclusive F115W S/N, positive weak F277W, rejection of nonpositive color flux and failed quality mask, monotonic 4/5/6-sigma reach). This is NOT real catalog reproduction or recovery validation.
- Executed preflight.py locally: exit 2 (missing project paths, survey images and astropy). FITS header reading has not been tested on real files. Its JSON is a discovery inventory, not a scientific acceptance report.
- Original frozen selection script, exact quality conditions (including F150W and F277W validity), original 479 ID list, actual adaptive uncertainty reconstruction, image masks and depths, and SEP notebook remain inaccessible. No substitute quality rule or count inferred. Do not multiply marginal probabilities of the two Chen inequalities; evaluate one measured flux vector jointly.

## Scientific decisions pending real-data validation

Retain the upstream Kirkpatrick et al. (2024) 300–2250 K, 150-K bins; local total density partition and thick/thin=0.02, halo/thin=0.0025; disk L/H=2600/187 and 3600/900 pc; halo q=0.64, n=2.77. Reuse upstream density functions, not a rewritten Galactic model. Lower-limit bins 300–450 and 2100–2250 K incomplete; no extrapolation below 300 K. Use committed solar-metallicity median d25 table for benchmark, then verify joint SED/radius grid and quantify per-model versus median-reach selection. No population benchmark replay executed.

Provisional intrinsic parent domain: true total F444W flux >= max(F27,k*empirical total-flux background sigma444), F27=10**((31.4-27)/2.5) nJy, k=5 with 4/6 alternatives. F115W >=2 sigma enters measured selection; evaluate an intrinsic joint-band domain separately if justified. This is not all-distance catalog completeness. Confirm domain with calibrated data. No arbitrary distance cap; all-distance noise floor over an untruncated r^-2.77 halo diverges as R^0.23. Do not tune to 479.

Calibrate adaptive corrected total flux and errors on native catalog and image backgrounds; avoid double aperture/EE correction. Use shared empirical residual vectors with covariance, PSF/subpixel response, source photon noise and actual error estimator. Forced-photometry recovery differs from full extraction/association/quality completeness; existing morphology-only F444W injections cannot validate this selection.

No footprint, intrinsic count, photometric count, surface density, component/bin counts, cold T/Y counts, efficiency curves, uncertainty, publication plots or final manuscript claims yet. No morphology count. No original candidate rows, raw FITS, old outputs or manuscripts modified.

## Resume on the authenticated server

Use actual resolved project/data/Python paths. Clone only code into a new directory, not the survey. Keep local inventory private or redact paths before sharing publicly.

```bash
BD=/mnt/bahareh/projects/Brown_Dwarf_Search
ZK=/mnt/E_202/JWST/Zhenkai
PY=/mnt/bahareh/miniforge3/envs/phd/bin/python
BR=feat/brown-dwarf-search-479-number-density
hostname; free -h; df -h "$BD" "$ZK"
REF="$BD/number_density_reference_479"
git clone --single-branch --branch "$BR" https://github.com/physicsbahare/BD_number_density.git "$REF"
RUN="$BD/results/number_density_479_preflight_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$RUN"
"$PY" "$REF/brown_dwarf_search_479/bds_selection.py"
"$PY" "$REF/brown_dwarf_search_479/preflight.py" --project "$BD" --data-root "$ZK" --data-root "$BD/psf" --out "$RUN/preflight.json"
```

Next gate: inspect inventory and original selection script/notebook, reproduce full-catalog exact 479 IDs and stages, compare corrected photometry, then calibrate footprint/depth and targeted injection, and integrate finite domain using preserved population model. Do not treat header inventory as WCS or calibration validation. Record output paths, commits, tests and scientific status here. No changes to the Ali branch or manuscript.


## Update: 2026-12-03, Vertecs preflight received

User executed bootstrap on Vertecs successfully. Confirmed 62 GiB physical RAM, 29 TiB free, required Python modules installed and every required survey filename located. Actual FITS parent has 3,280,023 rows, 285 columns, HDU 1, nJy flux columns and all new_e_* columns. Two 479-row roster filenames and prior freeze/injection manifests are located; their contents and IDs are not yet checked. Original extraction notebook and frozen selection script were not found by filename in the first inventory. Synthetic boundary self-test passed on Vertecs.

All eight mosaics have dimensions 109890 x 115593. The three bluer SCI/ERR header reference pixels differ dramatically from F444W SCI despite equal dimensions; F444W ERR and WHT have a third header definition. Need sparse real-source aperture comparison to establish pixel-index correspondence; do not reproject based only on headers or infer actual misregistration. F444W ERR lacks BUNIT and PIXAR_SR. Its 50,810,061,960-byte size equals the expected float32 payload plus one 2880-byte header block; missing 1080 bytes appears consistent with FITS padding only, pending BITPIX/data-offset and last-pixel check. No raw files altered.

Added catalog_audit.py (commit 98b263ed8c25bae5987f59a38aa87b703c5d4f4e). It scans the whole parent catalog in chunks, compares multiple predeclared quality hypotheses to both rosters by exact ID, audits flux/magnitude and corrected/raw error ratios, searches for original scripts/notebooks, checks FITS payload lengths and sparse aperture/header registration and PSF hashes. These are diagnostics, not selection adoption; no matching-count rule is chosen automatically. Real FITS execution of this new script remains pending.

Resume from project root:
```bash
BD=/mnt/bahareh/projects/Brown_Dwarf_Search
REF="$BD/number_density_reference_479"
PY=/mnt/bahareh/miniforge3/envs/phd/bin/python
git -C "$REF" pull --ff-only
"$PY" "$REF/brown_dwarf_search_479/catalog_audit.py" --project "$BD" --zk /mnt/E_202/JWST/Zhenkai --out "$BD/results/number_density_479_catalog_audit_$(date +%Y%m%d_%H%M%S)/catalog_audit.json"
```

Next gate: inspect actual ID differences, original selection provenance, corrected uncertainties and sparse WCS diagnostics. No science count yet.
