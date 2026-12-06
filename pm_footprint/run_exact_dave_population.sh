#!/usr/bin/env bash
# Reproduce the original Dave baseline independently of the running Stage 4.
# Once the screened Stage 4 grid is available, fold it without restarting it.
set -uo pipefail
cd "$(dirname "$0")/.."
BASE=/mnt/E_202/JWST
OUT="$BASE/Dave125_PM_exact_population"
S4="$BASE/Dave125_PM_stage4"
INPUT="$HOME/Dave26p2_original_inputs"
CAT="$BASE/Zhenkai/F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits"
mkdir -p "$OUT"
STATUS="$OUT/step_status.tsv"
printf 'step\tstatus\texit_code\n' > "$STATUS"
pack() {
  (
    cd "$OUT" || exit 1
    find . -maxdepth 2 -type f \( -name '*.json' -o -name '*.log' -o -name '*.tsv' \
      -o -name 'baseline_reproduction.csv' -o -name 'depth_histogram_check.csv' \
      -o -name 'photometric_site_match.csv' -o -name 'independent_selection_audit.csv' \
      -o -name 'photometric_models.csv' -o -name 'population_model_counts.csv' \
      -o -name 'population_pm_by_teff.csv' \) -print0 |
      tar --null -czf "$HOME/Dave125_exact_population_results.tar.gz" -T -
  )
}
trap pack EXIT
step() {
  local n="$1"; shift
  echo "STEP $n"
  if "$@" > "$OUT/$n.log" 2>&1; then
    printf '%s\tCOMPLETE\t0\n' "$n" >> "$STATUS"
    echo "COMPLETE $n"; return 0
  else
    local rc=$?
    printf '%s\tFAILED_OR_GATED\t%s\n' "$n" "$rc" >> "$STATUS"
    echo "FAILED_OR_GATED $n ($rc); see $OUT/$n.log"; return "$rc"
  fi
}
if [ ! -f "$CAT" ]; then echo "Missing exact v13 catalog: $CAT"; exit 2; fi
step export python -u -m pm_footprint.export_exact_dave_population \
  --notebook "$INPUT/Dave_ZhenKai_UCD_NumberDensity_F444W_26p2.ipynb" \
  --zones "$INPUT/zhenkai_joint_fourband_depth_zones.csv" \
  --catalog "$CAT" --out "$OUT/export" --atmos-dir "$OUT/atmosphere_tables" \
  --ndistance 32 || exit $?
pack
echo "Waiting for existing Stage 4 screened grid if still running..."
while [ ! -s "$S4/grid_screened/summary.json" ]; do
  if [ -f "$S4/step_status.tsv" ] && grep -Eq '^grid(_gate)?[[:space:]]+(FAILED_OR_GATED|BLOCKED)' "$S4/step_status.tsv"; then
    printf 'fold\tBLOCKED_BY_GRID_QA\t-\n' >> "$STATUS"; exit 3
  fi
  if ! pgrep -f '(^|/)bash[[:space:]]+pm_footprint/run_pm_stage4\.sh|python.*pm_footprint\.audit_red_pm_recovery.*--mode grid' >/dev/null; then
    printf 'fold\tWAITING_FOR_SCREENED_GRID\t-\n' >> "$STATUS"
    echo "No existing grid run detected. Population export is preserved."
    exit 4
  fi
  sleep 60
done
# Never overwrite the old stage4 population outputs.
step fold32 python -u -m pm_footprint.population_pm_fold \
  --population "$OUT/export" --grid-run "$S4/grid_screened" \
  --out "$OUT/fold32" --nvel 32 || exit $?
step fold128 python -u -m pm_footprint.population_pm_fold \
  --population "$OUT/export" --grid-run "$S4/grid_screened" \
  --out "$OUT/fold128" --nvel 128 || exit $?
echo "EXACT DAVE POPULATION WORKFLOW COMPLETE; inspect unsupported-weight bounds and convergence."
