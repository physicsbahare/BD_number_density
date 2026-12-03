# Cold extension: 50–300 K

## Scope and scientific basis

Do not change the frozen 479 catalogue selection or the 300–2250 K
reference of 78.8595887. This extension is a separate conditional model,
not an observed space-density determination. Below 300 K there are two
distinct unknowns: the cooling-derived present-day local density and
the selected volume for the resulting atmosphere/radius distribution.

References:

- Mang et al. (2026), Sonora Flame Skimmer, arXiv:2608.06454,
  doi:10.3847/1538-4357/ae9609, release doi:10.5281/zenodo.20030439.
  Atmospheric and evolution grids extend to 50 K in the published
  atmosphere grid; verify actual mass-age support from the local tables.
  Cloud-free models are not necessarily reliable in the water-cloud regime.
- Raghu et al. (2024), ApJ 974, 222, doi:10.3847/1538-4357/ad62fc,
  arXiv:2406.09690. Motivates the IMF + birthrate + evolution method,
  alpha approximately 0.5 and a low mass cutoff <=0.005 solar masses.
  Our quadrature and sensitivity priors are new implementations, not their
  exact simulation or a fitted joint mass-age posterior.
- Kirkpatrick et al. (2024), ApJS 271,55, Table 17. Retain measured
  150 K bins in the old analysis; 300–450 K and 2100–2250 K are lower
  limits, not symmetric Gaussian normalization points.

## 1. Local file inventory (ready to run)

cold_flame_inventory.py inspects local filenames, compact archive member
lists and the first lines of tables, and selected official notebook source.
It does not download data, extract archives, execute notebooks, or read
survey images. For very large compressed tar archives it records the
filename only. The public release explicitly includes evolution models
and photometry_tables.zip, but the installed local filenames, magnitude
system, reference radius, data orientation and column units must be
established before conversion. If only spectra are installed, record that
fact; obtain only missing compact release products if authorized.

Run:
    python cold_flame_inventory.py --root /mnt/E_202/Brown_Dwarf_Models --root /mnt/bahareh/projects/Brown_Dwarf_Search/data --out NEW_RUN/flame_inventory.json

## 2. Density synthesis (core implemented, actual release adapter pending)

cold_population_synthesis.py consumes a canonical CSV with one fixed
evolutionary composition and chemistry, fields mass_msun, age_gyr, teff_K,
radius_rjup, optional logg_cgs. No unit inference. Require provenance JSON
containing canonical_schema_verified=true, source_files, units, composition,
and canonical_sha256. The verified adapter will be defined after reading
the actual local file headers and official notebook instructions. The
synthetic self-test is independent of the release:

    python cold_population_synthesis.py --self-test

After verified conversion:
    python cold_population_synthesis.py --tracks TRACKS.csv --provenance PROVENANCE.json --out NEW_RUN/density

The reference is a conditional field population with alpha=.5, M_min=5
Jupiter masses, M_max=.075 solar masses, constant birthrate over .1–10 Gyr.
The 5 MJ cutoff is an illustrative value near the published <=.005 Msun
constraint, not an exact measured cutoff. Alternate cutoffs 1/3/10 MJ,
slopes .3/.6/.8, age minimum .01 Gyr and an old-weighted age prior
(dN/dage proportional to age, not Raghu's late-burst function) quantify
assumption sensitivity. Fit normalization over 450–1050 K and test
450–1350 K. These windows are chosen here, not prescribed by the references.
Retain fit residuals and the 300–450 lower-limit check; a poor fit or lower
limit violation is a model diagnostic, not an invitation to tune away
disagreement. Treat the measured-bin uncertainties as independent for
the formal amplitude error only.

The numerical integrals use analytic IMF and age cell weights and
midpoint log mass/age interpolation on physical tracks, at 512x512 and
1024x1024 resolutions by default. PCHIP along log age, linear in log mass
between tracks; no extrapolation. Require complete track support at
scenario bounds; unsupported scenarios are explicitly listed. Validate
mass/radius/gravity consistency if tabulated log g is available. Save
mass-age-temperature-radius-gravity joint cold cells and density weights
for later atmosphere matching. Report 50–100,100–150,150–200,200–250,
250–300 K densities and track probability below 50 K separately. These
are densities of modeled substellar/free-floating planetary-mass objects;
the lowest cutoffs do not distinguish formation channels.

## 3. Atmosphere and effective volume gate (not yet implemented)

Use actual Flame Skimmer four-band AB photometry or integrate released
surface spectra with original JWST throughput. Verify AB vs Vega,
wavelength units, surface flux convention (F_lambda vs F_nu, pi factors),
and reference radius; apply each evolutionary radius exactly once.
Interpolate only within supported T/logg/composition grid, document
missing cells without renormalizing them away. Compare 300–450 K overlap
to old Elf Owl and WISE 0855 observational benchmark, optionally Lacy &
Burrows cloudy models. Do not force agreement. The grid's 50 K minimum
does not imply validated near-infrared spectra down to that temperature.

Reuse the 512 cached image stamps, original quality and measured-color
selection. Extend bright grid below m444=20 if needed; quantify remaining
bright integral with a strict all-pass upper bound and verify saturation.
For extremely faint true blue fluxes, quantify false association/noise
selection floor rather than assume every matched centroid is source-driven.
Report separately the F444W true-magnitude parent (m444<27), selected
count, effective volume per local density, and actual selection efficiency.
Keep alternative dropouts separate from the frozen 479 selection. Use
existing Galactic assumptions as reference and separate structural
sensitivities. A solar track shape distributed by fixed local component
fractions is only a first scenario; old age/metallicity dependence
must be explored explicitly, not implied to be calibrated. No arbitrary
distance cap or all-distance noise-tail integration.

## Status

Only inventory and density core are committed at present. No release-specific
adapter, four-band cold selection or sub-300 K result has been executed.
No new survey downloads. No modification of Ali/Dave or 300–2250 K counts.
