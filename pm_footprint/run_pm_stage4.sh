#!/usr/bin/env bash
# Independent tasks continue after a failure; never alter stage1/2/3 caches.
# An EXIT trap packages compact reports even if a scientific gate fails.
set -uo pipefail
cd "$(dirname "$0")/.."
BASE=/mnt/E_202/JWST
OUT="$BASE/Dave125_PM_stage4"
mkdir -p "$OUT"
STATUS="$OUT/step_status.tsv"
printf 'step\tstatus\texit_code\n' > "$STATUS"
pack() {
  (
    cd "$OUT" || exit 1
    find . \( -type d \( -name sites -o -name cal_env -o -name exact_repo -o -name __pycache__ -o -name target_downloads \) -prune \) -o \
      \( -type f \( -name '*.csv' -o -name '*.csv.gz' -o -name '*.json' -o -name '*.log' \
       -o -name '*.txt' -o -name '*.tsv' -o -name '*.ipynb' -o -name '*.png' \) -print0 \) |
       tar --null -czf "$HOME/Dave125_PM_stage4_results.tar.gz" -T -
  )
  echo "REPORT: $HOME/Dave125_PM_stage4_results.tar.gz"
}
trap pack EXIT
step() {
  local n="$1"; shift
  echo "STEP $n"
  if "$@" > "$OUT/$n.log" 2>&1; then
     printf '%s\tCOMPLETE\t0\n' "$n" >> "$STATUS"
     echo "COMPLETE $n"
     return 0
  else
     local rc=$?
     printf '%s\tFAILED_OR_GATED\t%s\n' "$n" "$rc" >> "$STATUS"
     echo "FAILED_OR_GATED $n ($rc); see $OUT/$n.log"
     return "$rc"
  fi
}
skip() { printf '%s\t%s\t-\n' "$1" "$2" >> "$STATUS"; echo "$1: $2"; }
step inventory python -u -m pm_footprint.find_dave_density_sources --out "$OUT" || true
if step synthetic python -u -m pm_footprint.audit_red_pm_recovery --self-test; then
  if step ablation python -u -m pm_footprint.audit_red_pm_recovery \
       --out "$OUT" --mode ablation --repeats 3; then
    step ablation_gate python -u -m pm_footprint.stage4_quality_gates --ablation "$OUT/ablation"
    ABLATION_OK=$?
  else ABLATION_OK=1; fi
else ABLATION_OK=1; fi

# Use pinned original repository in a fresh directory, not the user's clone.
# Only install dependencies in a private virtualenv if needed.
exact_cal() {
  local repo="$OUT/exact_repo"
  local pin=86914cddb088cd0172d43eaeb9c527cf7ed7cef4
  if [ ! -d "$repo/.git" ]; then
    git init "$repo" || return
    git -C "$repo" remote add origin https://github.com/physicsbahare/proper_motion_86.git || return
  fi
  if ! git -C "$repo" cat-file -e "$pin^{commit}" 2>/dev/null; then
    git -C "$repo" fetch --depth=1 origin "$pin" || return
  fi
  git -C "$repo" checkout --detach "$pin" || return
  local py
  py="$(command -v python)"
  if ! "$py" -c 'import astropy,astroquery,photutils,gwcs,asdf_astropy, fsspec,aiohttp; from stdatamodels import asdf_in_fits'; then
     local env="$OUT/cal_env"
     "$py" -m venv "$env" || return
     "$env/bin/python" -m pip install -r "$repo/requirements.txt" || return
     py="$env/bin/python"
  fi
  PYTHONPATH="$repo/src" "$py" -u -m pm_footprint.run_exact_387132_cal \
       --repo "$repo" --out "$OUT/exact_387132" --trials 100
}
step exact_cal exact_cal || true
# Package partial results before a potentially expensive extended grid.
pack
if [ "$ABLATION_OK" -eq 0 ]; then
  if step grid python -u -m pm_footprint.audit_red_pm_recovery \
       --out "$OUT" --mode grid --search-max 800 --repeats 3; then
    step grid_gate python -u -m pm_footprint.stage4_quality_gates \
       --grid "$OUT/grid" --out "$OUT/grid_screened"
    GRID_OK=$?
  else GRID_OK=1; fi
else
  skip grid BLOCKED_BY_ABLATION_QA
  GRID_OK=1
fi
if [ "$GRID_OK" -eq 0 ]; then
  # Only fold an independently validated exact Dave population export.
  # No substitution of the older 3.99 model or the separate Ali model.
  POP="$(python - "$OUT/density_inputs.json" <<'PY'
import json,sys
from pathlib import Path
p=Path(sys.argv[1])
if p.exists():
    a=json.loads(p.read_text()).get("validated_weight_candidates",[])
    if len(a)==1:print(a[0])
PY
)"
  if [ -n "$POP" ]; then
    step population_fold python -u -m pm_footprint.population_pm_fold \
       --population "$POP" --grid-run "$OUT/grid_screened" \
       --out "$OUT/population_32" --nvel 32 || true
    step population_convergence python -u -m pm_footprint.population_pm_fold \
       --population "$POP" --grid-run "$OUT/grid_screened" \
       --out "$OUT/population_128" --nvel 128 || true
  else
    skip population_fold BLOCKED_MISSING_OR_AMBIGUOUS_VALIDATED_DAVE_WEIGHTS
  fi
else
  skip population_fold BLOCKED_BY_GRID_QA
fi
cat "$STATUS"
echo "STAGE4 WORKFLOW FINISHED; inspect each step status, not just exit code."
