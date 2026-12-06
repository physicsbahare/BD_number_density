#!/usr/bin/env bash
# Independent bounded final checks. Never overwrite old PM/morphology outputs.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
BASE=/mnt/E_202/JWST
OUT="$HOME/Dave125_final_evidence"
if [ "$#" -gt 0 ]; then OUT="$1"; fi
OLD="$BASE/Dave125_PM_final_validation"
PM="$BASE/Dave125_PM_stage4/exact_repo"
MORPH="$HOME/Dave125_morphology_audit_v2"
PY="$(command -v python)"
CALPY="$PY"
if [ -x "$BASE/Dave125_PM_stage4/cal_env/bin/python" ]; then
  CALPY="$BASE/Dave125_PM_stage4/cal_env/bin/python"
fi
mkdir -p "$OUT"
exec 9>"$OUT/.run.lock"
flock -n 9 || { echo "Already running in $OUT"; exit 1; }
pack() {
  (
    cd "$OUT" || exit 1
    find . \( -type d \( -name downloads -o -name patch_cache -o -name __pycache__ \) -prune \) -o \
      \( -type f \( -name '*.csv' -o -name '*.json' -o -name '*.png' -o -name '*.txt' -o -name '*.log' -o -name '*.tsv' \) -print0 \) |
      tar --null -czf "$HOME/Dave125_final_evidence.tar.gz.tmp" -T -
  ) && mv "$HOME/Dave125_final_evidence.tar.gz.tmp" "$HOME/Dave125_final_evidence.tar.gz"
}
trap pack EXIT
printf 'step\tstatus\texit_code\n' > "$OUT/step_status.tsv"
step() {
  local name="$1"; shift
  echo "STEP $name"
  "$@" > "$OUT/$name.log" 2>&1
  local rc=$?
  local state=COMPLETE
  if [ "$rc" -ne 0 ]; then state=FAILED; fi
  printf '%s\t%s\t%s\n' "$name" "$state" "$rc" >> "$OUT/step_status.tsv"
  echo "$name $state ($rc)"
  return "$rc"
}
step preflight "$PY" -m py_compile \
  pm_footprint/validate_423357_cal.py \
  pm_footprint/final_artifact_evidence.py \
  pm_footprint/final_artifact_cal_audit.py || exit 1
step candidate_423357 "$CALPY" -u pm_footprint/validate_423357_cal.py \
  --repo "$PM" \
  --inventory "$OLD/cal_validation/candidate_423357/archive_inventory.csv" \
  --out "$OUT/candidate_423357" \
  --trials 100 || true
step morphology "$PY" -u -m pm_footprint.final_artifact_evidence \
  --out "$OUT/morphology" --morphology "$MORPH" || true
if [ -s "$OUT/morphology/f444w_product_plan.csv" ] && \
   [ -s "$OUT/morphology/candidate_evidence_NO_CUT.csv" ]; then
  step artifact_cal "$CALPY" -u pm_footprint/final_artifact_cal_audit.py \
    --repo "$PM" \
    --metadata pm_footprint/results/mast_observations.csv \
    --plan "$OUT/morphology/f444w_product_plan.csv" \
    --evidence "$OUT/morphology/candidate_evidence_NO_CUT.csv" \
    --prior "$BASE/Dave125_PM_real_followup/real_candidate_astrometry.csv" \
    --out "$OUT/artifact_cal" --max-downloads 80 --per-target 3 || true
else
  printf 'artifact_cal\tBLOCKED_MISSING_PLAN\t-\n' >> "$OUT/step_status.tsv"
fi
mkdir -p "$OUT/native_galleries"
find "$MORPH" -maxdepth 1 -name 'native_gallery_*.png' -exec cp -n {} "$OUT/native_galleries/" \;
step review_table "$PY" - "$OUT" <<'PY'
from pathlib import Path
import sys
import pandas as pd
o=Path(sys.argv[1])
p=o/"morphology/candidate_evidence_NO_CUT.csv"
if not p.is_file():raise FileNotFoundError(p)
d=pd.read_csv(p)
q=o/"artifact_cal/cal_candidate_summary.csv"
if q.is_file():d=d.merge(pd.read_csv(q),on="candidate_id",how="left",validate="one_to_one")
assert len(d)==125 and d.candidate_id.nunique()==125
cols=["candidate_id","mag_F444W","MAG_AUTO","FWHM_arcsec","R50_arcsec","CLASS_STAR",
      "match_status","locus_status","stellar_locus_z","rms_residual_over_local_mad",
      "residual_reference_status","spike_beats_psf","n_planned","n_measured","n_unknown",
      "n_epoch_groups","n_groups_with_comparable_peak","n_groups_all_strong_discrepancy",
      "n_cal_attempted","n_cal_measured","n_cal_positive_ge5","n_cal_strong_discrepancy",
      "n_cal_masked_or_edge","evidence_status"]
d=d[[c for c in cols if c in d]].copy()
d["visual_detection"]="UNREVIEWED"
d["visual_morphology"]="UNREVIEWED"
d["artifact_evidence"]="UNREVIEWED"
d["review_notes"]=""
d.to_csv(o/"review_125_NO_CUT.csv",index=False)
PY
cat "$OUT/step_status.tsv"
echo "FINAL EVIDENCE RUN FINISHED; check scientific summaries, not exit code alone."
