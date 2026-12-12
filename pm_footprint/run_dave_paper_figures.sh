#!/usr/bin/env bash
# Run the plotting-only manuscript workflow from an existing checkout.
# Optional first argument: a NEW output directory.
set -uo pipefail
cd "$(dirname "$0")/.."
ROOT="${DAVE_ROOT:-/mnt/E_202/JWST}"
OUT="${1:-$ROOT/Dave_PASP_figures_$(date +%Y%m%d_%H%M%S)}"
PY="${DAVE_FIGURE_PYTHON:-python}"
CAL_REPO="${DAVE_CAL_REPO:-$ROOT/Dave125_PM_stage4/exact_repo}"
CAL_PY="${DAVE_CAL_PYTHON:-$ROOT/Dave125_PM_stage4/cal_env/bin/python}"
if [[ -e "$OUT" ]]; then echo "Output already exists; supply a new directory: $OUT" >&2; exit 2; fi
mkdir -p "$OUT" || exit 2
OUT="$(cd "$OUT" && pwd)"
echo "Output: $OUT"
"$PY" -u pm_footprint/dave_paper_figures.py --root "$ROOT" --out "$OUT" 2>&1 | tee "$OUT/figures.log"
RC1=${PIPESTATUS[0]}
if [[ -x "$CAL_PY" ]]; then
    "$CAL_PY" -u pm_footprint/dave_paper_cal_panels.py --root "$ROOT" --out "$OUT" --repo "$CAL_REPO" 2>&1 | tee "$OUT/cal_panels.log"
    RC2=${PIPESTATUS[0]}
else
    echo "CAL environment not found: $CAL_PY" | tee "$OUT/cal_panels.log"
    echo "Set DAVE_CAL_PYTHON to the existing CAL environment Python. No environment installed or changed."
    RC2=2
fi
"$PY" - "$OUT" "$RC1" "$RC2" <<'PY'
import sys,zipfile,json
from pathlib import Path
p=Path(sys.argv[1])
(p/"run_status.json").write_text(json.dumps({"figures_exit":int(sys.argv[2]),"cal_panels_exit":int(sys.argv[3])},indent=2)+"\n")
with zipfile.ZipFile(p/"Dave_PASP_all_figures.zip","w",zipfile.ZIP_DEFLATED) as z:
    for f in sorted(p.iterdir()):
        if f.is_file() and f.suffix in {".pdf",".json",".log"}:z.write(f,f.name)
print("\nPDFs:",*[f.name for f in sorted(p.glob("*.pdf"))],sep="\n")
print("\nREVIEW_ZIP="+str(p/"Dave_PASP_all_figures.zip"))
PY
RC3=$?
echo "Exit status: main=$RC1 CAL=$RC2 archive=$RC3"
if [[ $RC1 -ne 0 || $RC2 -ne 0 || $RC3 -ne 0 ]]; then
    echo "Some figures could not be generated; review the logs/receipts. Successful outputs are preserved."
    exit 1
fi
