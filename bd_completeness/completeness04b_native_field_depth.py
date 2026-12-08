#!/usr/bin/env python3
"""04B: extend reviewed native depth method to every 120 arcsec cell.
Same WCS, masks, PSF estimator and noise rule. No new downloads or source cuts.
One sampled location per cell; not a pixel-complete map.
"""
import argparse,sys,traceback,zipfile
from pathlib import Path
import completeness01c_native_depth as native

def main(a):
    native.self_test()
    old=native.measure_site
    n=0
    def measured(*args,**kw):
        nonlocal n
        try:return old(*args,**kw)
        finally:
            n+=1
            if n%25==0:print(f"Native local-depth sites attempted (all bands): {n}",flush=True)
    native.measure_site=measured
    a.spacing=120.;a.max_cells=0;a.proposals=4096;a.half_arcsec=15.
    a.reference_grid=a.jwst/"Dave125_PM_revision/reference_grid.csv.gz"
    native.main(a)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("plan","wcs-audit","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--jwst",type=Path,default=Path("/mnt/E_202/JWST"))
    a=p.parse_args()
    if a.out.exists():p.error("Fresh output required")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        with zipfile.ZipFile(a.out/"review_completeness04b.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in {".csv",".json",".txt",".png"}:z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        print("REVIEW_ZIP="+str(a.out/"review_completeness04b.zip"),flush=True)
    raise SystemExit(rc)
