# COSMOS-Web Brown Dwarf Number Density

Research code for predicting brown-dwarf / ultracool-dwarf counts in the COSMOS-Web field.


## Dave manuscript revision — current handover (2026-12-11)

**PASP-102747. Read this section before editing the manuscript or running anything else.** The original manuscript is Kumar et al., *A Deep JWST Search for Extreme F444W-only Sources in COSMOS-Web: Astrometric Evidence for Galactic Origins in Two Ultra-Cool Brown Dwarf Candidates*. The revision deadline is 31 December 2026. The author team's agreed scientific structure is now **125 initial photometric detections → 20 within the stellar locus → 7 retained morphological candidates → 3 with significant astrometric motion**. Do not silently return to the original two-object narrative, remove the other four candidates, or treat all 125 objects as brown dwarfs.

This is an internal-workflow-style technical handover in a public repository, not a submitted rebuttal or a revised manuscript. The five referee concerns are paraphrased below in their original order. The verbatim confidential report is retained by the authors separately; do not post it or the editorial correspondence publicly without their explicit approval of public disclosure. Status labels distinguish analysis complete, writing pending and genuinely uncompleted work. The earlier general density-project README remains below.

### Source of truth and revision workflow

- Latest scientific decisions supersede earlier exploratory outputs. The three-mover result is supported by the targeted CAL audit; the 711005 low-control-count follow-up is a subsequently reported calculation and still needs an archived reproducibility receipt (see below).
- Parent catalog: `/mnt/E_202/JWST/Zhenkai/F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits` (3,280,023 rows). Original notebook: `JWST_photometry_v13_F444W_detection_NTHU.ipynb`, SHA256 `1047f875cd5476804ab9c71e639468eb4abe3d067ffc87ad9cd75cd3b0a97733`. Native PSF-matched mosaics: `/mnt/E_202/JWST/Zhenkai/{FILTER}_psf_matched_F444W_SCI_v13.fits`; F444W background-subtracted SCI and WHT also available.
- Working server Vertecs, `~/BD_number_density`, conda environment `phd`; data are on /mnt (do not put large files under HOME or download entire mosaics again). The pinned CAL engine is [proper_motion_86 at 86914cdd](https://github.com/physicsbahare/proper_motion_86/tree/86914cddb088cd0172d43eaeb9c527cf7ed7cef4), with the existing `/mnt/E_202/JWST/Dave125_PM_stage4/exact_repo` and `cal_env/bin/python`. No blanket rerun or new pipeline is needed to start manuscript editing.
- Compact evidence referenced here was inspected in the authors' local review ZIPs/CSVs, not all of which are tracked in this repository. Use the named source outputs for exact values; do not invent missing quantities. The attached review-letter companion is needed for exact referee wording. The manuscript source has not been edited by this README update.

### 1. Referee concern: scientific motivation and the extreme-red-source degeneracy

**Status: writing pending; no new numerical analysis needed for this comment.**

The referee asks for a broader motivation for F444W-only detections and a correction of the claim that ordinary z > 10 galaxies imitate very cool brown dwarfs. Discuss dusty/faint lower-redshift emission-line galaxies, other extreme-red sources, and instrumental/photometric contamination when appropriate. Hypothetical extremely luminous z > 30 Lyman-break galaxies and proposed z ~ 16 pair-instability supernovae are particular examples, not the default explanation. Do not imply that typical spectroscopically confirmed z = 10–14 galaxies have the same colors as late-T/Y dwarfs. Distinguish LRDs, earlier dwarf types and the much cooler population targeted here. Explain the value of astrometric evidence for Galactic origins independently of an exaggerated high-redshift contamination argument.

**Proposed response (after making the edits):** We have revised the Introduction and Discussion to place F444W-only sources in the broader context of possible Galactic, extragalactic and observational origins. We distinguish the colors of typical confirmed cosmic-dawn galaxies from those of ultracool dwarfs and discuss the specific hypothetical extreme-redshift scenarios separately. Our motivation is to establish the nature of these unusual sources using photometry, morphology and multi-epoch astrometry.

Before submission: verify the original Gandolfi/Capotauro, Hainline, Bradac, Langeroodi and Ferrara references and amend the actual text (especially original Section 7). Do not assert that these edits or citation checks have already been made.

### 2. Referee concern: comparison to published catalogs and previous identifications

**Status: COSMOS2025 ID crossmatch completed for the seven retained sources; full published-photometry and literature comparison pending.**

The F444W-selected v13 catalog is not the published COSMOS2025 detection catalog. Reproduce the former selection using corrected errors and compare with the latter; do not switch catalogs in the middle of the analysis. Crossmatches are given in the candidate table below, verified from `125_crossmatch_photometry (1).csv` and `Dave125_morphology_final.csv`. COSMOS2025 match separations for the seven are 0.006–0.037 arcsec (rounded). The original two have COSMOS2025 IDs 333719 and 726310; the new mover is 245240.

**Proposed response:** We have crossmatched the retained sources with COSMOS2025 and provide the corresponding identifiers and match separations. The initial 125 objects were selected from the independent F444W-detection catalog. A comparison of their measured fluxes against published photometry and a search for previously reported counterparts will be included.

**NOT DONE / verify before claiming:** Chen et al. and Festin et al. crossmatch for the full parent sample and prior identifications of the movers; consistent four-band flux/error comparison to COSMOS2025 (aperture, units, error conventions); confirmation whether any of the three were reported before. Do not claim novelty of any individual source until these are checked. Having an ID in COSMOS2025 is not evidence of a previous brown-dwarf identification. The supplied crossmatch CSV contains F770W catalog flux/error and archive URLs, not a complete comparison of four-band fluxes.

### 3. Referee concern: sample definition, multi-epoch coverage, motions, upper limits and comparison to the literature

**Status: principal analysis complete; updated seven-object table below; literature comparison and archiving of the low-control 711005 result pending.**

#### 3.1 Exact selection and morphology

Photometric parent selection: use corrected `new_e_*` flux uncertainties and `use_phot == 1`; F444W signed S/N > 5; signed S/N < 2 in F115W, F150W and F277W; F444W/F277W > 30; m_F444W < 26.2 AB. For nonpositive measured F277W flux, the denominator of the ratio is 2 times its corrected uncertainty, not the measured negative flux. Full-catalog verification gives 2997 → 335 → 125 exactly, including the same 125 IDs. See [verified catalog stage counts](pm_footprint/results/v13_full_catalog_paper_stages_20261031.json), [selection code](pm_footprint/v13_full_catalog_paper_stages.py), and [original notebook audit](pm_footprint/V13_NOTEBOOK_NOISE_AND_ALIGNMENT_AUDIT.md). The original extraction uses SEP (custom sep_pjw), adaptive apertures and empirical correlated-noise corrections. The independent morphology analysis uses SExtractor/PSFEx.

SExtractor matched 122/125; 76 below, 20 within, 26 above the frozen stellar locus, 3 unmatched. Keep only WITHIN plus noise-normalized PSF residual < 1.5, yielding seven, including all three movers. Use the existing magnitude-dependent stellar locus from the frozen control sample; do not replace it by an arbitrary fixed FWHM cut. The source table is `Dave125_morphology_final.csv`; selection table `priority_7.csv`; detailed source audit `priority_7_individual_evidence.csv`. Do not call all sources rejected by these cuts artifacts or galaxies. The cut is a morphology-based prioritization, not a proof of substellar nature or a calibrated population completeness.

**PSF residual definition:** [dave125_morphology_audit.py](pm_footprint/dave125_morphology_audit.py), function `fit_one`, column `rms_residual_over_local_mad`. The native F444W background-subtracted image stamp is 61 × 61 pixels at 0.03 arcsec/pixel. The 201 × 201 `psf_F444W_003.fits` is cropped to 61 × 61 and shifted using cubic interpolation. Fit M_i = A P_i(dx,dy) + B with free amplitude and constant background via least squares, and Powell optimization of subpixel centroid within ±1.2 pixels of catalog seed in each axis. The objective uses finite pixels within 13 pixels (0.39 arcsec) of the original catalog-centered stamp position; at least 400 finite pixels required. R_PSF = sqrt(mean[(I_i − M_i)^2]) / sigma_local, with sigma_local = 1.4826 × median(|I_j − median(I_j)|) in the 19–28-pixel annulus (0.57–0.84 arcsec). R_PSF < 1.5 means RMS subtraction residual smaller than 1.5 times local robust background noise. It is dimensionless, not reduced chi-square or a Gaussian significance threshold. The 0.03 arcsec sampling is explicitly used in the original notebook cell 50; matching PSF SHA256 is `15295b441c7fb8b6ac63667cad816c2c6117e771d6401b928fa3f3cb4be9f7a9`. Full empirical PSF validation for the injection experiment is separate and still pending.

| v13 ID | COSMOS2025 ID | F444W AB | FWHM arcsec | R_PSF | Match arcsec |
|---|---:|---:|---:|---:|---:|
| 387132 | 333719 | 26.198 | 0.160696 | 0.957718 | 0.031835 |
| 1651050 | 726310 | 25.180 | 0.169336 | 1.068177 | 0.010034 |
| 423357 | 245240 | 25.064 | 0.166477 | 1.040627 | 0.019996 |
| 1038406 | 50745 | 26.051 | 0.162823 | 0.884682 | 0.020150 |
| 920430 | 50699 | 25.026 | 0.166060 | 1.487146 | 0.019800 |
| 711005 | 85480 | 25.381 | 0.170408 | 1.074245 | 0.037358 |
| 268944 | 157320 | 25.321 | 0.184006 | 1.146057 | 0.005689 |

#### 3.2 Final common-denominator geometric coverage

Use [completeness07_filter_geometry.py](bd_completeness/completeness07_filter_geometry.py), commit `a23bbf95008d0e0054f74db4b708795a4ea0f448`, outputs `review_Dave_filter_geometry.zip`, `coverage_by_filter.csv`, `exclusive_overlap.csv`, `observing_programs.csv`, `dated_i2d_coverage.pdf/png`. The reference positive WHT mask is 48,022 equal-area grid cells (12 arcsec sampling) = 0.53357778 deg². Conservative separation between observing intervals ≥365 d. Main table uses dated observation-level i2d geometry anchored on COSMOS-Web F444W PID 1727, with F356W, F410M or F444W companion. F277W is excluded from operational astrometry geometry because of the blue nondetection selection; it remains a photometric selection band. Overlapping pair masks are unions, not additive.

| Pair | Area deg² | Full field % | Parent 125 | Final seven |
|---|---:|---:|---:|---:|
| F444W–F444W | 0.028489 | 5.3392 | 0 | 0 |
| F444W–F356W | 0.308456 | 57.8089 | 62 | 6 |
| F444W–F410M | 0.025511 | 4.7811 | 7 | 2 |
| At least one of three | 0.311033 | 58.2920 | 62 | 6 |
| None | 0.222544 | 41.7080 | 63 | 1 |
| All three simultaneously | 0.006200 | 1.1620 | 0 | 0 |

Of the union, 99.1712% has F356W, 8.2021% F410M, 9.1594% same-F444W. Older all-public-archive definition (includes F277W) = 59.4998% (0.317478 deg²); all-public-archive excluding F277W = 59.0271% (0.314956 deg²). F277W-only extra = 0.4727 percentage points. All-public-archive individual masks differ (F444W 7.2654%, F356W 58.5523%, F410M 11.8175%). Do not confuse scopes or confuse coverage with recovery. Main result: 58.29%; none of the 125 have eligible same-filter F444W long-baseline coverage. The F410M CAL support for 423357 is additional to the restricted i2d footprint, not a reason to manually change the i2d counts.

**Programs relevant to actual candidate coverage:** PID 1727 F444W reference (2023–2024, 125/125, 7/7); PID 5893 F356W 2024-11-24 to 2026-05-26 UTC (60/125, 6/7); PID 6434 F356W 2025-04-14 to 2025-05-25 (2/125, 0/7); PID 6434 F410M 2025-04-06 to 2025-05-09 (7/125, 2/7 i2d). The complete 21 program/filter rows including zero-candidate areas are in the geometry ZIP's observing_programs.csv. Use the actual observation dates for each individual candidate, not the entire program date range as its baseline.

#### 3.3 Astrometric results (adopted seven-object table)

All reference epochs are PID 1727 F444W. Rates in mas/yr; reported uncertainties are marginal nominal errors. The 2D score is the quadrature of component-to-error ratios, not an empirically calibrated Gaussian-tail sigma. The original CAL engine uses DQ-aware two-dimensional Gaussian centroiding, local field registration, and groups exposures within an epoch rather than counting dithers as independent epochs.

| ID | Companion PID/filter | Reference UTC | Companion UTC | Baseline yr | mu_RA*cosDec | mu_Dec | Amplitude | Nominal score | Outcome |
|---|---|---|---|---:|---:|---:|---:|---:|---|
| 387132 | 6434 F410M | 2023-04-12 | 2025-04-08 | 1.992 | −22.90 ± 4.10 | +2.40 ± 5.80 | 23.00 | 5.58 | Significant |
| 1651050 | 5893 F356W | 2024-01-06 | 2025-05-17–23 | 1.362 | −55.20 ± 11.50 | +16.40 ± 10.00 | 57.60 | 5.06 | Significant |
| 423357 | 5893 F356W | 2023-04-11 | 2025-04-28 (CAL) | 2.047782 | +22.79 ± 3.85 | −18.77 ± 5.10 | 29.52 | 6.97 | Significant |
| 1038406 | 5893 F356W | 2023-04-10 | 2025-05-07–08 | 2.075465 | +9.58 ± 7.13 | −12.46 ± 9.49 | 15.72 | 1.88 | Below threshold; systematics flag |
| 920430 | 5893 F356W | 2023-04-09 | 2025-05-09 | 2.083416 | −53.45 ± 24.50 | +124.31 ± 67.27 | 135.31 | 2.86 | Large uncertainty; partial archive access |
| 711005 | 6434 F410M | 2023-04-09 | 2025-05-08–09 | 2.082 | −12.78 ± 6.78 | −15.53 ± 8.23 | 20.11 | 2.67 | Below threshold; low-control translation follow-up* |
| 268944 | None suitable | 2023-04-11 | — | — | — | — | — | — | No eligible long-baseline pair in examined data |

*711005: Tomo suggested minimum three reference sources. Previously the six-control affine registration failed; existing CAL files have two usable F444W and two usable F410M exposures. A subsequent chat reported a translation-only registration with minimum three, counts 4, 4, 8 in non-reference registrations, LOO amplitude range 18.02–20.97, and affine sensitivity amplitude 24.21 with larger uncertainty. F356W alternative (PID 5893, 2025-05-11, baseline 2.089 yr): +101.53 ± 30.27, −29.98 ± 46.34, 105.86, score 3.42; only one usable faint F356W exposure, S/N ~3.32, Gaussian/COM disagreement. Adopt F410M as primary, not the largest-motion solution. These follow-up numeric results are reported from the previous conversation, not independently reproduced from a saved new output in this README update. Before final submission, archive/reproduce the exact low-control translation implementation, matched controls and leave-one-out errors using the existing epoch measurements/controls in `Copy of review_Dave7_real_pm.zip` under `candidate_711005/epochs/`. Do not lower the affine threshold to three and use its near-zero fit residual as an error estimate. Three control points can solve a translation with redundancy; three noncollinear points merely determine a full affine fit with no residual degrees of freedom. The classification remains below threshold either way.

Six of seven have geometric opportunity and (including the reported 711005 follow-up) measurable apparent motion; three significant, three below threshold, one no eligible companion. Without the archived 711005 follow-up receipt the earlier CAL audit has five measured, one registration failure and one no eligible pair. Keep all seven in the paper. The two low-significance CAL solutions in the prior archive have nominal 95% simultaneous component-rectangle norm upper bounds: 1038406 = 42.3225 mas/yr; 920430 = 295.6638 mas/yr. With the same marginal-error convention applied to the reported 711005 F410M errors, an approximate bound is 43.9 mas/yr (recompute from the exact receipt before using). Formula: norm(|mu components| + 2.2414027 × marginal sigma components), Bonferroni simultaneous nominal 95%; these are not population completeness or calibrated confidence bounds. Do not report a PM bound from missing coverage or a failed association.

For the parent-sample referee question: original one-selected-pair F356W audit had 59 tested candidates, 35 reference-image failures, 18 second-image failures, 4 matched below threshold, 2 nominal leads (1651050 and 423357); 63 had no selected pair and 3 were unknown in that operational audit. Separate F410M and CAL checks add other information. Do not label failed detections as zero-motion measurements or conflate 59 tested sites with 59 successful target centroids. Parent geometry 62/125 is unchanged. New final sample is seven, not 125.

#### 3.4 Third mover: exact targeted CAL evidence

Candidate 423357 discovery F356W i2d amplitude 31.27 mas/yr; same data remeasured in individual CALs gives primary amplitude 29.52385 mas/yr and nominal score 6.9712, classification MOVING. Additional F410M PID 6434, UTC 2025-04-08, baseline 1.993328 yr: +13.90473 ± 2.64139, −21.34239 ± 3.10353, amplitude 25.47232, score 8.66038. F410M has a color-systematic flag and is supporting evidence, not a second independently confirmed motion measurement. Both pairs share the early F444W epoch; CAL and i2d share photons. The 2DG pair direction fraction is 1 in both. Preserve the distinction between significant apparent motion / evidence of a Galactic origin and spectroscopic brown-dwarf confirmation. Parallax can contribute to cross-epoch displacement.

[Targeted code](pm_footprint/validate_423357_centroid_methods.py), commit `4135bda473b68c5a50f6765693b4f91298ffa757`, no recursive disk scan. Source report `review_423357_centroid.zip`, `observed_F356W.json`, `observed_F410M.json`, `centroid_method_comparison.csv`, `paired_centroid_errors.csv`, `joint_pair_diagnostic.csv`, `trials.csv`. Nine exact CALs (2 F444W, 3 F356W, 4 F410M), 100 sites each with stationary and moving sources, injected truth (+22.494128, −21.726109) mas/yr, matched positions across methods and pairs. Median moving vector error Gaussian versus COM: F356W 8.00 vs 17.64 mas/yr (Gaussian smaller at 84.04% of 94 paired cases); F410M 6.55 vs 14.11 (88% of 100). Gaussian stationary amplitude ≥ observed: F356W 6/93 measured; F410M 0/100; joint both 0/93, versus 85/94 moving sources reaching both observed amplitudes with same direction hemisphere. COM observed amplitude 9.09 and 11.41 mas/yr, scores 1.22 and 2.50. Thus use the Gaussian estimator, whose moving-source recovery is empirically better. Null tail counts are finite-sample diagnostics, not 5–7 sigma calibration; the earlier one-pair tests are not substitutes for these joint results.

#### 3.5 Injection recovery and depth (use only the correct estimands)

Native depth: [04B](bd_completeness/completeness04b_native_field_depth.py), `review_completeness04b.zip`: 518/532 sampled field cells; 2,072 measured site/filter pairs; median 5σ AB depth F115W 26.82, F150W 27.07, F277W 28.03, F444W 27.59. Blue WCS header offsets fixed in memory using validated 01C2 audit; no changes to FITS. F444W uses empirical noise, not unvalidated formal ERR units. Detection [05CD](bd_completeness/completeness05cd_psf_native_detection.py), `review_completeness05cd.zip`: 37,296 trials, 518/532 sites, 6,216 per magnitude, measured field weight 97.1034%. At 26.2 AB, conditional F444W point-source detection 97.8864%, full-field unknown-site bounds 95.0511–97.9476%. At 24.2,25.2,27.2,27.6,28.2, conditional recovery 98.0426%,98.2544%,92.9471%,57.9773%,7.0727%. This is position-conditioned PSF-filter detection using an EE proxy, not the full SEP catalog/dropout/morphology selection completeness.

**Latest matched three-filter experiment:** [06](bd_completeness/completeness06_matched_three_filters.py) and [recovered report](bd_completeness/completeness06_recover_report.py); original trial commit `420fa523c44f3fb9a0c96a312f93873658f0d8fa`, report fix `59f290e1b019d8e328a0291b9bbac3826b24cb4a`. Source `/mnt/E_202/JWST/Dave_matched_runs/Dave_matched_20261208_230331`; original trial SHA256 `ef1c0c4b76356402ebd961c4d9e6fa8a1fdbf0f138dc4ec7fa20eca88228f563`. `review_Dave_matched_recovered.zip` status RECOVERED_REPORT_NO_NEW_INJECTIONS. 268,266 pair trials, 42 color/brightness spectral scenarios (not 42 unique objects), 278 sites (272 field locations: 94 calibration, 178 held-out; plus six candidate positions). Same fixed sites, with valid geometry and availability tested separately. Field locations with pair geometry 271 F356W, 16 F410M, 16 F444W; measured 246,13,12 (with candidate sites 251,14,12). Only one common three-way measured location. 25/42 F356W scenarios pass QA; zero of 42 in F410M/F444W, where only 9/8 independent held-out measured sites are insufficient. In F356W QA-passing scenarios 163/32200 = 0.5062% stationary false flags. Do not claim a validated three-filter ranking or substitute fixed-roster fractions for sky area.

| Injected mu (mas/yr) | F356W median held-out validated recovery bounds (%) | Conditional measured-site median (%) |
|---:|---:|---:|
| 23 | 27.72–37.27 | 30.64 |
| 35 | 61.80–71.35 | 68.32 |
| 50 | 80.15–89.70 | 88.61 |
| 57.6 | 83.15–92.70 | 91.93 |
| 100 | 85.58–95.13 | 94.62 |

These are across 25 QA-passing scenarios, fixed 178 held-out sites; bounds handle unmeasured sites, not statistical confidence intervals; conditional rates exclude unavailable sites. No population weighting. The 272-site roster is not an unbiased sample of the entire survey footprint. Earlier 05A (216,432 trials, 30/42 F356W QA pass, 0.4624% false) is superseded for headline curves by matched 06. Earlier 05B F410M restricted diagnostic is not a population-wide validated comparison. In particular the original 387132 F410M CAL injection and low detectability in F356W reflect filter/color dependence, not a contradiction.

**Proposed response:** We have expanded the astrometry section to explain the initial and morphologically retained samples, present observing programs and dates, quantify the available multi-epoch geometry, and report measured motions and non-detections separately. We identify a third significant mover and report why the other four retained sources do not meet the significance criterion. Injection-recovery experiments quantify the dependence of sensitivity on brightness, color, baseline and local image quality. No same-filter F444W long-baseline pair is available for the parent sources, making cross-filter measurements important. The additional measurements and tests strengthen the evidence for Galactic origins.

**Still pending:** comparison of actual motions, temperatures and distances with Hainline, Bradac, Liu (use verified references; no fabricated values); insert tables/figures in the manuscript; finalize 711005 reproducibility receipt; revise original claims about 123 other sources. Empirical PSF validation and full dropout/morphology completeness are additional follow-up work, not necessary to mislabel existing results as complete. Use the existing figures for the requested astrometry discussion with exact axis/estimand labels.

### 4. Referee concern: additional photometry, SED fits and uncertainty calibration

**Status: partial. Model/spectrum synthetic photometry and four-band compatibility completed; final extra-band brown-dwarf and galaxy SED fits and parameter validation NOT done.**

The four primary COSMOS-Web filters were used for the initial selection. F356W/F410M/F770W are supplemental, not newly imposed discovery cuts. The existing `photometry_long.csv`, `archive_387132.csv`, `archive_1651050.csv`, `attempts.csv` and `site_audit.csv` were prepared for the original two sources. Obtain the files from the authors and inspect actual flags, photometric system, aperture corrections and uncertainties before fitting. Earlier forced fluxes at stationary positions are diagnostics, not automatically calibrated SED photometry for moving sources. In the verified crossmatch CSV, COSMOS2025 F770W AUTO flux ± error in microJy: 387132 0.006206 ± 0.019570, 1651050 0.049303 ± 0.025900, 920430 0.135591 ± 0.025593; other four retained sources lack recorded F770W in that file. Do not equate missing values with zero or a non-detection; preserve signed fluxes and uncertainties, and document actual coverage. Obtain extra-filter photometry for the new third mover too.

Synthetic photometry: `review_completeness02b.zip`, `review_completeness02c.zip`, `review_completeness03.zip`. Model library under `/mnt/E_202/Brown_Dwarf_Models`; server-only synthetic library and compatibility tables. 157,455 theoretical templates + 17 empirical spectra in fit pool (157,472 total); 20 empirical spectra parsed. Four native bands only, positive fitted scaling, signed fluxes with corrected errors provisionally nJy, nominal chi-square cutoff 7.8147 (3 degrees of freedom); all seven have compatible theoretical/empirical templates. Counts reflect grid sampling, not posterior probabilities or population weights. The synthetic colors supplied 42 representative scenarios for recovery simulations. For example 387132 compatible empirical F356W/F444W range 0.1256–0.2560, F410M/F444W 0.8331–1.1271. These are predictions, not measured fluxes. No revised T_eff, distance or uncertainty estimates yet.

**Proposed response (partial):** We have generated synthetic NIRCam photometry for atmosphere models and published brown-dwarf spectra and examined the range of SEDs compatible with the original four-band measurements. We will incorporate available supplemental measurements into the brown-dwarf and galaxy fits and test how the inferred physical parameters change when the photometric constraints are restricted to the discovery bands.

**NOT DONE:** final F356W/F410M/(where valid F770W) flux/error table for all retained objects; refit both brown-dwarf and galaxy hypotheses with available extra bands; repeat four-band versus augmented-band parameter inference and test against published spectra with known spectral-fit T_eff/distance, including plausible model/measurement error and degeneracies. Do not claim that four-band compatibility already tests the accuracy of temperature/distance. Report upper limits only where sensitivity exists. Update Figures 4–6 and their uncertainties after the fits, including 423357 if appropriate. This is the highest-priority remaining scientific requirement of the referee.

### 5. Referee concern: expected number counts versus photometric and astrometric samples

**Status: conceptual answer and original photometric prediction established; final manuscript wording and any new morphology/PM selection-folded population estimate pending.**

Original photometric model result N_UCD = 2.00278 (~2), model/scenario spread approximately 1.31–2.97, for the original photometric selection over 0.5304 deg² catalog depth-zone area. It did NOT include the availability of multi-epoch imaging, motion recovery or the later morphology filter. 0.5304 deg² is distinct from the 0.53358 deg² WHT-positive geometric denominator. The earlier ~1.164 expected within overlap used a previous geometry/population diagnostic; do not present it as the latest calibrated PM-selected prediction. A prediction of about two is a statistical expectation, not a hard upper bound. Finding three significant apparent movers is not by itself inconsistent with that order of magnitude; do not claim a formal probability of agreement, or that all three are spectroscopically classified UCDs. The remaining four retained candidates cannot be assigned a UCD probability from the expected total alone. Parent contamination is likely high; the morphology cut makes the final sample more useful without turning the 125 or seven into a confirmed population.

**Proposed response:** The predicted number of approximately two ultracool dwarfs refers to the photometric selection over the survey area, not to the 125 initial detections or a sample selected by measurable proper motion. We clarify this distinction and separately present the seven morphologically retained candidates, three of which have significant astrometric displacements. The geometric availability of multi-epoch data and the conditional motion recovery are distinct from the photometric number-count prediction. The revised result remains consistent in scale with a small Galactic ultracool-dwarf population.

**NOT DONE:** new population-weighted joint morphology/dropout/astrometry selection calculation. A fixed-roster or template median recovery is not a population-folded completeness. Do not multiply N_UCD by the 58.29% geometry and an unrelated median recovery and call it a validated forecast. If requested, calculate with a matched population distribution and consistent areas only after the full selection completeness is known. Otherwise keep the original photometric expectation and explain the distinction. See original model code `src/galactic_density.py`, `pm_footprint/population_pm_fold.py` and `pm_footprint/export_exact_dave_population.py`.

### Additional agreed work: PSF and joint selection completeness

- Native PSF validation: [08A](bd_completeness/completeness08a_native_psf_validation.py), commit `3dba50277380bcc7174db423b3a92154b9fb8ad1`. Code prepared, no successful result archive received/verified. Validate supplied PSF against independently identified Gaia/DEIMOS stars; split by star before fit/holdout. Existing compact-control growth comparison is not independent stellar validation; latest matched experiment only 13 usable Gaia profiles (5 F356W, 1 F410M, 7 F444W) and zero validated hybrid PSFs. Native matched coadd PSFs do not validate dated i2d/CAL PSFs. Check STPSF with detector/filter/epoch/drizzle treatment if needed. Do not claim PSF validation completed based on the targeted Gaussian-versus-COM test.
- Original catalog replay: exact SEP pipeline, use_phot flag, adaptive aperture, original correction factors and WCS/error treatment need baseline reproduction on real cutouts before new four-band injection. Then inject physically consistent four-band spectra and evaluate exact photometric selection; separately test stellar-locus and residual <1.5 cut using same morphology pipeline. No results yet. Do not label 97.89% as completeness of the 125 or seven.
- These additional completeness tasks were agreed to improve the work, not explicitly requested by the referee at this scale. Do not let them delay writing sections whose analysis is already sufficient. Prioritize SED fits, catalog comparison and paper edits.

### Recommended manuscript editing sequence / handover for a new chat

1. Read this README, the original manuscript source and the verbatim referee-letter companion. Preserve the team's chosen seven-candidate morphology selection. Do not ask the author to repeat completed analyses or switch to the separate BD212 project.
2. Rewrite selection/morphology and astrometry (original Sections 2–3) first, including all seven, three significant movers, updated 711005 status with reproducibility check, observational programs/dates, and revised 58.29% geometric coverage. Update Abstract, Title, all mentions of two movers/123 others and Conclusions consistently; do not describe three spectroscopically confirmed dwarfs.
3. Include concise figures/tables: final seven candidate morphology and PM table, program/date/coverage table, clean geometry map, F444W point-source detection curve, validated F356W recovery curve. Optional targeted 423357 diagnostic in appendix. Do not imply direct three-filter completeness comparison. Reuse existing results instead of re-running.
4. Resolve pending published-catalog crossmatches and literature comparison. Complete supplemental photometry and SED parameter validation before writing physical-parameter conclusions. Revise original Sections 5–7 accordingly.
5. Keep original N_UCD photometric interpretation separate from astrometry and morphology. Complete Intro/Discussion changes, then draft final rebuttal using exact referee text from the private companion. Verify every claim, updated table/figure label, reference and line number against final manuscript. Do not invent a completed task or present this handover as journal-ready.
6. Prepare tracked-change PDF and clean source plus point-by-point response and supplementary files as required by the journal. No manuscript revision, reference review, new execution or submission was performed by this README update.

**Artifact locations for new chat:** authors have `Dave_PASP-102747_Response_Seven_Candidates.docx` (older draft; 711005 still marked registration failure; do not reuse unchanged), `Dave125_morphology_final.csv`, `125_crossmatch_photometry (1).csv`, `priority_7_individual_evidence.csv`, `review_Dave_filter_geometry.zip`, `review_Dave_matched_recovered.zip`, `review_423357_centroid.zip`, `Copy of review_Dave7_real_pm.zip`, `review_completeness03.zip`, `review_completeness04b.zip`, `review_completeness05cd.zip`, and plots `Dave_dated_i2d_coverage.pdf`, `Dave_F444W_detection_completeness.png`, `Dave_F356W_validated_recovery.png`. These review files are local author outputs, not asserted to exist on GitHub. Review scripts and prior catalog-audit evidence are tracked. For exact data needed in editing, use author-provided files; never substitute fabricated numeric results.

---

## Original number-density project documentation

## Scientific goals

This repository separates two quantities that must not be mixed:

1. **Intrinsic field counts / surface density**: expected Galactic UCDs in the COSMOS-Web line of sight as a function of spectral type, effective temperature, and apparent magnitude.
2. **Selection-matched counts**: expected subset that would pass a specific brown-dwarf/dropout selection used by Bahareh, Dave, or Ali.

The first target is the intrinsic population. Selection functions are applied only afterward.

## Baseline models

- FC-ENZO / Innala et al. (2026): Juric Galactic thin+thick+halo model, Aganze et al. scale heights, Kirkpatrick et al. local densities, synthetic Sonora spectra.
- Chen et al. (2025): COSMOS-Web empirical benchmark and Ryan & Reid (2016) double-exponential prediction.

## COSMOS-Web baseline

- Center: RA ~150.12 deg, Dec ~+2.2 deg (exact footprint treatment will be added)
- NIRCam: F115W, F150W, F277W, F444W
- Full survey nominal area: ~0.54-0.6 deg^2 depending on definition/data product
- Depth is spatially non-uniform, so final calculations must integrate over depth/coverage zones rather than assume one limiting magnitude.

## Status

Initial audit started 2026-09-26. Do not use preliminary outputs for a paper until the validation tests in `docs/methodology_audit.md` pass.


## Current validated baseline (2026-09-26)

See `docs/results_2026-09-26.md` and `data/preliminary_cosmosweb_teff_counts.csv`.

Key reference points:
- Literature conventional-T benchmark: Ryan & Reid prediction quoted by Chen et al. (2025): 21.4 T0-T5 dwarfs over 0.54 deg2; 13.1 +/- 7.9 over Chen's 0.243 deg2 search area at F115W=27.45.
- Cold-population baseline using official COSMOS-Web depth zones + Elf Owl reach + Kirkpatrick (2024) Teff-bin densities: about 52.5 detectable 450-750 K objects, and >=62.2 in 300-750 K, before project-specific selection/completeness cuts.
- Public FC-ENZO implementation discrepancies/bugs are documented and are not silently inherited.


## Independent UNCOVER audit (corrected 2026-10-05)

UNCOVER/A2744 is an independent validation target using Li et al. (2026).

- Observed: 5 T dwarfs over 53.4 arcmin^2 (0.094 arcmin^-2).
- Li et al. define the density depth using the faintest object at
  **F277W=29.24 AB**. F115W=28.03 is an auxiliary magnitude for that object.
- The repository does not yet contain atmosphere-based `d25_F277W_pc`
  values, so the **primary matched-depth validation is pending**.
- The previous 2.88-object result is retained only as an F115W proxy and must
  not be labelled a successful UNCOVER validation.
- Using Li et al.'s own late-T d_max values gives a separate
  Galactic-density/geometry cross-check of about 1.10 predicted versus
  4 observed objects in 450-1050 K.

See `docs/uncover_validation_2026-10-05.md`,
`data/uncover_validation_2026-10-05.csv`, and run
`python -m src.validate_uncover`.

Next requirement: generate F277W synthetic reach from the atmosphere grid,
then forward-model the Li et al. colour/SED selection before making a
selection-matched validation claim.
