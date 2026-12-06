#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
OUT=/mnt/E_202/JWST/Dave125_PM_stage3
mkdir -p "$OUT"
# Inventory only: no raw images or existing results modified.
{
  echo "Final Dave model and atmosphere grid candidates (inspect exact provenance):"
  find /mnt/E_202/JWST "$HOME" -maxdepth 7 \
    \( -type d \( -name '.git' -o -name '.cache' -o -name 'miniforge3' -o -name 'work_*' -o -name 'cache' -o -name 'patches' \) -prune \) -o \
    \( -type f \( -iname '*Dave*ipynb' -o -iname '*number*density*ipynb' -o -iname '*dave*selection*counts*.csv' -o -iname '*zhenkai*depth*' -o -iname '*joint*depth*cells*.csv*' -o -iname 'flux_zp25_JWST_m*.dat' \) -print \) 2>/dev/null || true
  echo
  echo "Recent forced-photometry header:"
  PHOTO=/mnt/E_202/JWST/Dave125_Comment4/forced_photometry/photometry_long.csv
  if [ -f "$PHOTO" ]; then head -n 1 "$PHOTO"; else echo "Not present: $PHOTO"; fi
} > "$OUT/density_inputs.txt"
python -u -m pm_footprint.population_pm_fold --self-test
python -u -m pm_footprint.refine_pm_recovery --self-test
python -u -m pm_footprint.refine_pm_recovery --out "$OUT" \
  --mode compare --psf ee --repeats 3
python -u -m pm_footprint.refine_pm_recovery --out "$OUT" \
  --mode targets --psf ee --target-repeats 100 --download-targets \
  --target-colors pm_footprint/target_color_proxy_20261206.csv
# Package only final reports; preserve FITS, cutouts and per-site cache.
(
  cd "$OUT"
  find . -maxdepth 2 -type f \( -name 'summary.json' -o -name 'audit.csv' \
    -o -name 'area.csv' -o -name 'paired_comparison.csv' -o -name 'trials.csv.gz' \
    -o -name 'site_recovery.csv.gz' -o -name 'target_trials.csv.gz' \
    -o -name 'target_recovery.csv' -o -name 'run.log' -o -name 'density_inputs.txt' \) \
    -print0 | tar --null -czf "$HOME/Dave125_PM_stage3_results.tar.gz" -T -
)
echo "REPORT READY: $HOME/Dave125_PM_stage3_results.tar.gz"
