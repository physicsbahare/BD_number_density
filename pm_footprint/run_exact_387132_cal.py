"""Run the existing full-epoch real-CAL injection estimator on the exact
six detector products used in the 387132 publication figure. No alternative
i2d pair may replace a missing or rejected original exposure.

Run with PYTHONPATH=<pinned proper_motion_86>/src; the original estimator is
loaded from that repository. Preserve all outputs, including negative/null
results. The same-source fluxes and empirical PSF stamps are the originals,
not the earlier provisional i2d color ratios.
"""
import argparse, hashlib, importlib.util, json, subprocess, sys
from pathlib import Path
import pandas as pd

PIN="86914cddb088cd0172d43eaeb9c527cf7ed7cef4"
EARLY=[f"jw01727139001_04101_{i:05d}_nrcblong_cal.fits" for i in range(1,5)]
LATE=[f"jw06434296001_06201_{i:05d}_nrcalong_cal.fits" for i in range(1,3)]

def products(names):
    return pd.DataFrame([dict(productFilename=x,dataURI="mast:JWST/product/"+x,
                             productType="SCIENCE") for x in names])

def run(repo,out,trials):
    repo=repo.resolve();out=out.resolve();out.mkdir(parents=True,exist_ok=True)
    sha=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip()
    if sha!=PIN:raise RuntimeError("Unexpected original estimator revision "+sha)
    sys.path[:0]=[str(repo/"src"),str(repo/"first26"),str(repo/"scripts")]
    source=repo/"scripts/real_cal_injection_pilot.py"
    spec=importlib.util.spec_from_file_location("original_real_cal_pilot",source)
    pilot=importlib.util.module_from_spec(spec);spec.loader.exec_module(pilot)
    # Exact archive filenames from publication-pm-parallax-audit-20261008:
    # scripts/export_387132_original_cal_stamps.py (84c4d30).
    pilot.query_candidate_inventory=lambda *args:None
    pilot.choose_frozen_pair=lambda *args:{"status":"PAIR_FOUND"}
    pilot.get_pair_products=lambda pair:(products(EARLY),products(LATE))
    original_load=pilot.load_covering_cutouts
    audit=[]
    def exact_load(cid,ra,dec,epoch,band,table):
        exposures,rows=original_load(cid,ra,dec,epoch,band,table)
        audit.extend(rows);pd.DataFrame(audit).to_csv(out/"exact_coverage.csv",index=False)
        expected=EARLY if epoch=="early" else LATE
        if sorted(e.filename for e in exposures)!=sorted(expected):
            raise RuntimeError("Missing exact original CAL exposure(s): "+str(set(expected)-{e.filename for e in exposures}))
        if any(e.filter_name!=band for e in exposures):raise RuntimeError("Original filter mismatch")
        return exposures,rows
    pilot.load_covering_cutouts=exact_load
    original_usable=pilot.target_is_usable
    def exact_usable(obs):
        if not original_usable(obs):
            raise RuntimeError("One of the six original exposures now fails the original centroid quality gate: "+str(obs))
        return True
    pilot.target_is_usable=exact_usable
    (out/"input_manifest.json").write_text(json.dumps(dict(candidate_id=387132,
        estimator_commit=sha,estimator_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        original_early=EARLY,original_late=LATE,requested_sites=trials,
        exposure_source_commit="84c4d30f94a6c8725a6eaa1d39fac6fa1ea68eef"),indent=2))
    pilot.install()
    # Existing real CAL code uses a common clean-site selection and the actual
    # original recenter, reference detection, registration and motion fit.
    pilot.run(387132,trials,out,full_epoch=True)
    r=json.loads((out/"result.json").read_text())
    if sorted(r["used_exposures"])!=sorted(EARLY+LATE):
        raise RuntimeError("Output does not use all six exact original exposures")
    r["exact_exposure_set_verified"]=True
    r["interpretation"]="Recovery of the frozen apparent-motion vector on the six original CALs; not a new intrinsic proper-motion or Gaussian-tail significance."
    (out/"result.json").write_text(json.dumps(r,indent=2))
    print("EXACT SIX-CAL TEST COMPLETE",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--trials",type=int,default=100)
    a=p.parse_args()
    if a.trials<20:p.error("Require >=20 requested sites")
    try:run(a.repo,a.out,a.trials)
    except Exception:
        import traceback
        a.out.mkdir(parents=True,exist_ok=True)
        (a.out/"fatal.txt").write_text(traceback.format_exc())
        raise
