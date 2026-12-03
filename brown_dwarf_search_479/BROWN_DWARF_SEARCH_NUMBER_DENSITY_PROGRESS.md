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


## Update: 2026-12-03, real full-catalog audit received

Audit SHA256 eee3d4b0b9fef353e1ccd4ab0d29803e273c47042c28e1218836c29f35b4c3ba. Full 3,280,023 unique parent IDs scanned. Positive measured color-band flux, catalog AB colors, use_phot==1, F444W<27, corrected SNR115>=2 and SNR444>5 reproduce all 479 IDs in BOTH frozen rosters (zero missing/extra), including all 42 weak F277W sources. Omitting use_phot returns 531, i.e. 52 extras. Requiring valid positive errors in all four or three color bands gives the same final roster; historical quality distinctions not identified from final IDs alone. Intermediate audit counts 288805 -> 6613 -> 479 differ from historical 2765 -> 1505 -> 479 because early F444W SNR requirement likely applied earlier; test order explicitly, not tune thresholds. Original selection script still not recovered. Crossmatch roster hash agrees exactly with 02A historical manifest (1c988534ce895a245a7e8fd73c8a4a3b5b602708048dcd9c32cb24b5e2f664de); stellar-locus roster hash differs from its old freeze manifest but ID sets are identical.

Millions of matching adaptive aperture flux comparisons per band and positive flux magnitudes had zero mismatches. Sampled new_e/e p16/median/p84 constant factors F115W 1.48, F150W 1.49, F277W 2.74, F444W 2.42; not independently calibrated empirical background noise yet. Notebook found at F444W_catalog_update/JWST_photometry_v13_F444W_detection_NTHU.ipynb; source content still needed.

F444W ERR confirmed float32 payload complete, last pixel readable, zero bytes after payload; only required 1080 bytes padding absent. F444W SCI-to-ERR header transform max 0.14845 pixel on 25 grid positions; three blue bands header offsets (-44052,-51230) pixels, but sparse aperture checks at identical catalog/F444W pixel indices give median recovered/catalog raw aperture ratios 0.691/0.696/0.662/0.665, whereas own blue WCS gives near zero. Supports common array indexing with erroneous blue WCS header; not precision photometry registration proof. Do not physically shift maps using erroneous headers. Three PSF copies byte-identical; sum 0.9999998387. Prior morphology experiment 9215 injected / 1843 blanks was fixed-center single-band, no source photon noise or blind extraction; cannot import its completeness. F444W ERR units and WHT meaning remain unresolved. No mask, calibrated depth or scientific count adopted.

Added depth_pilot.py in commit d8b0bb23255f982550de51826941a98ba593a042: export notebook source only, repeat stage counts with F444W SNR first, sample preliminary common valid pixel area (80k), sample up to 2400 joint blank residual vectors and separate real catalog controls, measure PSF encircled energy. Assumed .32/.48 aperture diameters and provisional F444W ERR conversion explicitly labeled, no final mask or completeness. Real run pending. Resume from project root:

```bash
git -C number_density_reference_479 pull --ff-only
/mnt/bahareh/miniforge3/envs/phd/bin/python number_density_reference_479/brown_dwarf_search_479/depth_pilot.py --project "$PWD" --zk /mnt/E_202/JWST/Zhenkai --out "$PWD/results/number_density_479_depth_pilot_$(date +%Y%m%d_%H%M%S)"
```

Review notebook_sources.json and depth_pilot.json before adopting a measurement model. Keep NPZ residuals and control arrays on server for later calibration. No science count yet.


## Update: 2026-12-03, original extraction notebook source recovered

User supplied all 68 notebook cells via notebook_sources.json, original notebook SHA256 1047f875cd5476804ab9c71e639468eb4abe3d067ffc87ad9cd75cd3b0a97733. Source inspected without executing notebook (contains full-field extraction and download calls). No survey data altered.

- Cells 0, 6–20: original module is sep_pjw, not necessarily stock sep. Detection image is F444W background-subtracted times sqrt(WHT), with WHT<=0 masked. Gaussian kernel sigma 2.05253 pixels, threshold 1.2 on normalized image, minarea 5, deblend_nthresh 32, deblend_cont .0001, clean=False, extract pixstack 50M, sub-object limit 10000. Threshold is not corrected aperture SNR. Original brightest-star exclusion is a local mask in y=66000:69000,x=16500:19500, built from thresh=100 detection (largest segment), disk dilation 10 pixels, manual rectangle y=1550:1800,x=1300:1550 in cutout, then dilation 100 pixels. Need recover mask by targeted reproduction.
- Cells 28–29,42: detection photometry uses optavg and inverse-sqrt WHT error. Four-band circular photometry uses original SCI, ERR**2 variance, SCI==0 as extraction mask, SEP sum_circle subpix=0, same catalog x/y and F444W header in every filter. Thus common pixel grid is explicitly intentional; erroneous blue WCS must not be used to shift data. Notebook treats zero science values as photometry masked, NOT as standalone survey coverage criterion. Distinguish physical finite/positive ERR+WHT support from native extraction-mask acceptance. Original SCI photometry has no extra annular background subtraction in the shown call. Reproduce exact raw aperture values before using local background-subtracted diagnostics. F444W ERR interpreted as standard deviation by original code; common SCI conversion supports same flux units, verify against catalog.
- Cells 45–47: dered_flux applies CSFD EBV/G23 Rv=3.1 to FLUX* columns including errors. This explains why raw image comparisons need dereddening. use_phot=1 iff low_snr_flag + bad_pixel_lw_flag + artifacts_near_badpixels_flag == 0. Low SNR is native _LW 0.32 arcsec flux/error <3 or negative error or NaN, not new_e. Bad-pixel flag uses 0< F444W aperture .70/.32 flux ratio <1.14 and .70 mag<26; artifact flag within 3 arcsec of centers of small optmask components with 10<npix<1000. These must be modeled in completeness, not reduced to uniform area.
- Cells 2,50,51: aperture diameters .32,.48,.70,1.00,1.40 arcsec; select largest permitted by equivalent isophotal diameter (divide by 1.2 for flagged Kron/blend), default .32. Common band total correction from detection Kron flux/PSF fraction relative to aperture, lower bounded by inverse PSF fraction, circle fallback. Native curve of growth rescaled at 1 arcsec to Encircled_Energy_LW_ETCv2.txt and joined to ETC EE beyond 1 arcsec. Need locate EE table and measure actual correction distribution; simple normalized PSF EE is not identical. Flux and error multiply same total factor. Do not multiply aperture correction twice. Note implementation, not comments, controls behavior; no independent claim that blended total correction=1.
- Cells 61–63: factors by aperture diameter (rows .32,.48,.70,1.0,1.4, columns F115W,F150W,F277W,F444W): [1.48,1.49,2.74,2.42]; [1.71,1.75,3.15,2.68]; [2.00,2.06,3.58,3.00]; [2.37,2.45,4.08,3.37]; [2.72,2.91,4.62,3.63]. Source attributes to Vijarnwannaluk et al. (2025). new_e=e*factor. Earlier sampled ratios only demonstrated typical .32 factors, not universal constants.
- Existing pilot is executing on Vertecs, not here. User observed PID 265665 in D state, read_bytes increased 477938180096 -> 478871822336 in 5 seconds, evidence of active I/O (~187 MB/s); no final depth output received. Random sparse pixel reads cause substantial disk amplification. Do not restart running job solely for this notebook finding. Future footprint/depth passes should use row-contiguous chunk scans with progress/checkpoints and cache compact outputs; pilot noise/area estimates not final, including its provisional annular subtraction and variance weighting. No new population prediction yet.

Next: check sep_pjw, dust_extinction, skimage availability, locate original EE and segmentation files, inspect completed depth_pilot.json and retained NPZ before writing native cutout calibration. Reproduce native aperture photometry on independent real sources, including extinction and correction factors, and implement targeted detection/quality recovery with random-association controls. No full-field SEP rerun.


## Update: 2026-12-03, sequential I/O pilot replacement

Vertecs dependency check: sep_pjw and dust_extinction unavailable in phd environment; stock sep and skimage available. Two Encircled_Energy_LW_ETCv2.txt copies located (Zhenkai root and F444W_catalog_update); segmentation FITS not located by filename search. Do not assume stock SEP exactly reproduces the modified fork or omit extinction corrections; these remain native recovery prerequisites.

User requested stopping slow pilot. PID 265665 had continued I/O in D state; prior read_bytes ~479 GB before completing the sparse phase. Asked user to interrupt with Ctrl-C/SIGINT and confirm process exit; actual exit not yet verified. Old run and data preserved.

New depth_pilot_fast.py commit 93c8531cae2253a6a6f315aed1770f1a004c6160 preserves original 80,000 uniform random centers, catalog control generation/seed and final random choice of up to 2400 isolated common-coverage centers, including rejection of unsupported stamps. Precomputes compact per-map stamp measurements for eligible centers, so each of nine maps is read once in sequential 1024-row strips with 24-row halos instead of repeated random page faults. Approximately 0.47 GB raw buffer per strip; no complete image in memory. One map at a time; ~9*50.8 GB plus strip overlap still requires substantial sequential I/O, speedup not yet measured. Progress per ~10% of rows. Completed maps cached atomically with input metadata and sample hashes; same output directory resumes completed maps (interrupted map restarts). Uses original pilot estimators, not final native extraction, area mask, or calibrated noise. No scientific thresholds relaxed. A small synthetic FITS test commit 8e89db382a2d59e130adeed298bc35b8a025ca95 checks exact center values, halo crossings, SCI zeros, ERR/WHT positivity, NaN rejection and cache replay. Local container lacks astropy and photutils, so actual test and real run must execute on Vertecs. Do not claim speed or accuracy validation until returned outputs. New run must be separate from old output and launched only after old PID exits.

Resume from project root:
```bash
git -C number_density_reference_479 pull --ff-only
PY=/mnt/bahareh/miniforge3/envs/phd/bin/python
CODE="$PWD/number_density_reference_479/brown_dwarf_search_479"
RUN="$PWD/results/number_density_479_depth_fast_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$RUN"
"$PY" "$CODE/test_depth_pilot_fast.py" && nohup "$PY" -u "$CODE/depth_pilot_fast.py" --project "$PWD" --zk /mnt/E_202/JWST/Zhenkai --out "$RUN" > "$RUN/run.log" 2>&1 < /dev/null &
```
Use same RUN path to resume. Do not run concurrent instances into same output directory. No completed science count.


## Update: 2026-12-03, sequential depth pilot completed on Vertecs

Received depth_pilot.json SHA256 55f25f2a9e195daf7181256a37df65ffae2c99c05e299d3ec689da6c524b2630, io_method strip-pilot-v2. Full historical stages reproduced: 574383 F444W corrected SNR>5 before quality, 2765 with measured colors and use_phot, 1505 with m444<27, 479 with F115W SNR>=2, 42 weak F277W. Combined with prior exact ID match, final selection and historical count stages are empirically reproduced. Historical selection script itself still not located; redundant F150W/F277W validity requirements cannot be identified by IDs alone.

Uniform sampled physical coverage: 48473/80000 common centers, 0.5344869778 +/- 0.0015239949 deg2 (MC SE only); 1924.1531 arcmin2. Per band F115W 0.5360748, F150W 0.5358102, F277W 0.5348619, F444W 0.5345090 deg2. WHT inclusion did not change intersection. This is center coverage before bright-star/quality mask and aperture support, not final selection-matched footprint.

2336/2400 isolated blank stamps valid. Local-annulus robust sigma at .32 aperture: 9.5529,6.9129,3.5766,4.5015 nJy; .48:17.6711,12.6629,6.3852,7.6397. Raw flux median .32: -3.1596,-2.2721,0.2759,0.4908 nJy. Normalized local Pearson correlation .32: r115,277=.7863; r115,444=.7472; r277,444=.9017. Strong positive covariance may include confusion/outlier effects; do not interpret as instrument covariance alone. Use native raw aperture residuals and joint empirical vectors; evaluate trimming and spatial split. Do not replace catalog corrected SNR denominators with empirical scatter without modeling both separately.

1138 independent catalog controls: raw aperture flux recovered/catalog median .98482,.99022,.99658,.99837; raw ERR quadrature/catalog error .95429,.95985,.96730,.96807. Tight differences plausibly due to foreground extinction and SEP variance convention (not yet isolated). Local annulus subtraction broadens differences and is not the native convention. Total correction median 1.51907754 in .32 controls, p84 2.36591; normalized PSF .32 encircled fraction .70186017, so simple inverse fraction 1.4248 is not catalog correction. Need ETC EE normalization and Kron variation. PSF has negative pixels; cannot directly use signed PSF as Poisson intensity.

Added native_validation.py (debff59bd49f68ad265d88e3e8c3addebadd24aa), reuses compact cached vectors, checks raw/local and trimmed covariance by depth and spatial parity, reconstructs original EE normalization, and measures five apertures with sep_pjw on 48 catalog controls and 96 cached blank locations via contiguous 55-row reads only. Computes G23 extinction correction from existing catalog EBV; does not fetch dust maps. It requires locally missing packages; install into separate project dependency directory with no dependency updates, not into shared environment. sep-pjw 1.3.8 is available publicly (original notebook exact installed version unknown); validate numerical equivalence before calling it native-equivalent. Real run pending. No full-field rescan or injection or population count in this step.

Next gate: native flux/error ratios, actual raw residual distributions, EE correction and package compatibility. Further work: exact masks including native artifact rule, area-weighted depth map with cached blocks, targeted injection/detection and population benchmark. Final counts remain uncomputed.


## Update: 2026-12-03, native photometry validation completed

Both uploaded files read directly and cross-checked in the local runtime. native_validation.json SHA256 6d24438a54f385a4f389affe190ef50d3c786e0b5dd403cb3b088b107032da1c; native_vectors.npz SHA256 5ae8d29ec3e75595928e3364f159f81a58e7e57132eb3f68e3b618f0ae781392. SEP-PJW 1.3.8 executed successfully. Arrays 144 x 5 x 4 (48 real controls + 96 blanks, five apertures, four bands); all 2880 aperture flags zero. Independent array arithmetic: max abs(recovered_dered/catalog - 1) 8.01035e-8 for flux and error across 960 control measurements each. Native aperture photometry, extinction factors, pixel correspondence and ERR numerical convention validated for these controls. Not proof of full detection/deblend/adaptive correction equivalence.

Native minimum total corrections .32/.48/.70/1.0/1.4 = 1.51907754,1.34617211,1.19598800,1.16031021,1.11130845; agrees with prior catalog minimum. From native .32 blank errors times original correction factors and minimum total correction (before dereddening), median total sigma nJy = 19.1181,15.5144,6.4013,6.7942; illustrative median 5-sigma AB depths 26.449,26.676,27.637,27.572. Isolated 96-point sample, not area-weighted depth or detection completeness. Native robust residual sigma / corrected ERR across apertures/bands ranges .779–1.071; keep original SNR convention. Raw cache F277W/F444W Pearson .9845 drops to .2657 after joint 5-MAD trimming (70/2336 removed); .48 drops .9887 to .3292 (78 removed). Joint tails matter; cannot identify their origin solely from correlation. Full vs trimmed residual sensitivity separate; do not discard tails in baseline real-image recovery.

Added injection_pilot.py commit 1e10c3ba6dc0a5eb459ad1abf4de1c2b04d22887. Replays exact pilot random sampling from compact map caches, checks sampled pixel values against images, samples 128 uniformly from common-center coverage without isolation rejection, collects 201-pixel real stamps of four SCI/ERR pairs plus F444W WHT/BKG via grouped row reads. Uses pinned median solar ELFOWL ratios for all 13 bins and six magnitude values (24,25,26,26.5,27,27.5); 9984 trials at 128 positions, not independent trials within a position. Original SEP detection parameters, subpixel source shifts, ETC-normalized PSF, catalog-nearest EBV, native aperture measurement, approximate local Kron/adaptive aperture and quality logic, blind versus forced selection, baseline match control. Explicit limitations: no calibrated source shot noise, no full-field segmentation equivalence, local artifact components only, original bright-star region flagged unsupported pending actual mask reconstruction, representative bin spectra only. No morphology cut. Cutout extraction still requires substantial I/O; no full-field re-scan of images intended. Code committed but not executed/tested on Vertecs yet. Output image bank and recovery vectors retained locally. This is real-image pilot, not final completeness/count.

Next: verify pilot recovery diagnostics, full-grid atmosphere model availability, calibrate source noise and area-weighted depth/quality masks, integrate finite-domain population model with uncertainty. No final population expectation yet.


## Update: 2026-12-03, first empirical recovery and conditional population benchmark

Received original injection_pilot.json (SHA256 32487d524e998be8f63049867a24e797a5c9520c48533558715380707432199d) and recovery_vectors.npz (1d0020b57bcb28c60c1c2194c4a40f043330c04a912edc0164e96615e8d71835). Both read in local Python. All 9984 unique trials and all 78 JSON summary rows verified against NPZ; 128 positions supported for every combination. Same 2 positions have baseline associations; 128 independent spatial units, not 9984. F444W detection counts per magnitude 24,25,26,26.5,27,27.5: 125,127,128,124,123,117. Blind selection peaks around 750–1350 K; 900–1050 K recovery 124,123,124,111,42,2. F444W measured/true median among matched detections at m=24,25,26,26.5,27,27.5: 1.0085,1.0215,1.0485,1.0706,1.0955,1.1627 (m27 p16/p84 .9786/1.3940). Bias may reflect selection, blending, adaptive total correction; not automatically corrected. No final completeness claims.

Independent local numerical quadrature using pinned solar median d25 per temperature bin, original Galactic geometry (l=236.829291,b=42.118922 deg), fixed Kirkpatrick densities and sampled area .5344869778 deg2. Define explicitly conditional TRUE F444W<27 parent, measured selection from per-position recovery, linear interpolation in true magnitude, constant recovery brighter than 24. Blind total 77.7676452 (thin 52.3056986, thick 18.2157299, halo 7.2462167); forced 79.2125955; blind excluding baseline matches 76.1649385. Tested interval 24<=m<=27 contributes 60.4113811; constant bright extrapolation contributes 17.3562641; actual bright contribution is not yet measured (all-pass geometric upper bound 43.7088555). Extending intrinsic parent to m27.5 adds 3.7967787 blind, not a final faint-domain decision. F444W-only geometric parent count 197.1801730 in same illustrative m<27 domain. Conditional surface density 145.499607 deg^-2 (not local number density). Paired bootstrap over positions, 10000 replicates seed 20261203: SD 1.41854, p16/p50/p84 76.38535/77.82074/79.19488; independent quoted density-error propagation SD 5.16784, endpoint lower limits treated fixed, no model/systematic errors included. Per-bin blind expectation [0.072348,4.378581,10.721034,12.066937,12.296461,13.109221,22.722179,1.925105,.449810,.025969,0,0,0]. Not a final prediction; only solar median representative colors/absolute flux, no metallicity distribution, full atmosphere grid, source photon noise, global mask or complete deblending validation; not a measured brown dwarf fraction of 479. No arbitrary radial cut used. True magnitude boundary is a named sensitivity domain, not the final physically calibrated domain.

Added population_pilot.py commit 84c478b5958614a96e31054323287ec74b149e64 to reproduce conditional integration on Vertecs using repository model directly; optional per-position calibrated catalog depth k=4,5,6 domain sensitivity. The above independent quadrature ran in local Python, but committed CLI itself not yet executed on Vertecs. Added injection_refine.py commit 8a138b955e2500cff26bf8bae614725b27cdcefb reuses image_bank.npz with map-center checks, same 128 positions and subpixel RNG, adds bright and threshold grid (20,21,22,23,24,24.5,25,25.5,26,26.25,26.5,26.75,27,27.25,27.5). Produces per-position native .32 aperture total catalog sigma (EE and extinction corrected) and 24960 trials. No large mosaic reads. Recheck shared magnitude outputs exactly; no new sky positions, source shot-noise model or atmospheric diversity yet. Both scripts pending real server run. Next compare refined magnitude integral with initial pilot, verify depth-boundary sensitivity, then extend atmospheric grid and calibrated injection/masks. User should retain image bank on server.
