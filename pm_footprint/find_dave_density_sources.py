"""Find the exact published Dave 26.2 model, not an Ali/older mosaic substitute.

The hashes and paths originate from the saved original run manifest and
research-code inventory (2026-10-08). No notebook code is executed by this
inventory. The 573-zone histogram alone lacks the spatial association needed
for a position-dependent PM selection function.
"""
import argparse, hashlib, json, os, shutil
from pathlib import Path
import pandas as pd

NAMES={
 "Dave_ZhenKai_UCD_NumberDensity_F444W_26p2.ipynb":"0b6af1d124853a8fd040ce4ce41008373f9ee7c3a2b18c3c13217068af6d5631",
 "zhenkai_joint_fourband_depth_zones.csv":"b4ac66d6c64a511508460caf3ba625a04f7e011514a130332a354b21c2401b2b",
 "run_manifest_dave26p2.json":None,
 "COSMOSWeb_UCD_contamination_Ali_Dave_RESEND.ipynb":"237613bca8e52a4f5815c12eadec39f9f4802cc8d3f83c4eb22675a33f180426"
}
SKIP={".git",".cache",".local","miniforge3","miniconda3","anaconda3","node_modules",
      "patches","downloads","target_downloads","target_patches","site-packages","__pycache__","NIRCam_mosaics",
      "segmentation_maps","envs","raw","venv","sites","psf_cache"}
def main(roots,out):
    out.mkdir(parents=True,exist_ok=True); copies=out/"model_sources";copies.mkdir(exist_ok=True)
    matches=[]; weights=[]
    for root in roots:
        if not root.is_dir():continue
        for dirname,sub,files in os.walk(root,followlinks=False):
            sub[:]=[x for x in sub if x not in SKIP and not x.startswith(("work_",".","Dave125_PM_stage"))]
            for f in files:
                p=Path(dirname)/f
                if f=="population_manifest.json":
                    try:
                        j=json.loads(p.read_text())
                        if (j.get("status")=="BASELINE_REPRODUCED" and "selection_audit" in j
                            and (p.parent/"population_nodes.csv.gz").is_file()
                            and (p.parent/"photometric_models.csv").is_file()):
                            weights.append(str(p.parent))
                    except Exception:pass
                if f not in NAMES and not (f.startswith("zhenkai") and "depth" in f.lower()
                   and ("cell" in f.lower() or "spatial" in f.lower()) and f.endswith((".csv",".csv.gz",".npz",".parquet"))):
                    continue
                try:
                    size=p.stat().st_size
                    row=dict(path=str(p),name=f,size=size,sha256=None,exact_match=None)
                    if f in NAMES and size<20*1024*1024:
                        sha=hashlib.sha256(p.read_bytes()).hexdigest();row["sha256"]=sha
                        row["exact_match"]=(sha==NAMES[f]) if NAMES[f] else None
                        # Save only the three original small research sources;
                        # no raw catalog or data maps. Keep differing versions.
                        dest=copies/(sha[:10]+"_"+f)
                        if not dest.exists():shutil.copy2(p,dest)
                    matches.append(row)
                except Exception as ex:
                    matches.append(dict(path=str(p),error=str(ex)))
    report=dict(original_count=2.003,original_area_deg2=.5304,original_depth_zones=573,
        original_laptop_notebook="/home/bahareh/Downloads/Dave_ZhenKai_UCD_NumberDensity_F444W_26p2.ipynb",
        original_laptop_depth_zones="/home/bahareh/Desktop/Projects/Dropout_Project/Results/Zhenkai_Dave125_UCD_density/zhenkai_joint_fourband_depth_zones.csv",
        matches=matches,validated_weight_candidates=sorted(set(weights)),
        notes=["The original zone histogram is not a sky-coordinate depth grid.",
               "A spatial match or exact reconstruction is needed before a population-weighted PM estimate.",
               "Do not renormalize any substitute model to 2.003."])
    (out/"density_inputs.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--roots",type=Path,nargs="+",default=[Path.home(),Path("/mnt/E_202/JWST"),Path("/mnt/bahareh")])
    a=p.parse_args();main(a.roots,a.out)
