#!/usr/bin/env python3
"""Shared BD completeness preflight, phase 0. Read-only except new report.
No download, FITS pixel reads, candidate re-selection, SED fit or injection.
Report file discovery separately from scientific readiness.
"""
import argparse
import collections
import csv
import hashlib
import importlib.metadata as md
import json
import os
from pathlib import Path
import re
import shutil
import socket
import subprocess
import sys
import time
import traceback
import zipfile

import numpy as np
import pandas as pd
from astropy.io import fits

BD=Path("/mnt/bahareh/projects/Brown_Dwarf_Search")
JWST=Path("/mnt/E_202/JWST")
MODELS=Path("/mnt/E_202/Brown_Dwarf_Models")
DAVE_IDS={387132,1651050,423357,711005,920430,1038406,268944}
BASE_BANDS={"F115W","F150W","F277W","F356W","F410M","F444W"}
BAND_RE=re.compile(r"(?<![A-Z0-9])F\d{3,4}[WMN](?![A-Z0-9])",re.I)
PRODUCT=re.compile(r"^jw.+_(?:cal|i2d)\.fits(?:\.gz)?$",re.I)
FAMILIES={
    "ATMO":r"atmo",
    "LOWZ":r"lowz",
    "SAND":r"(?:^|[/_. -])sand(?:$|[/_. -])",
    "Sonora_Bobcat":r"bobcat",
    "Sonora_Elf_Owl":r"elf[ _-]?owl|elfowl",
    "Sonora_Flame_Skimmer":r"flame[ _-]?skimmer|flameskimmer",
    "Morley":r"morley",
}
SPECTRUM_EXT={".fits",".fit",".nc",".nc4",".h5",".hdf5",".txt",".dat",".ascii",".sed",".spec",".flx",".mod",".ecsv",".csv",".npy",".npz",".sav",".out",".sp"}
EXACT_NAMES={"candidates_212.csv","PM212_cached_screen.csv","PM212_screen.csv","refined_candidate_exposure_plan.csv","refined_unique_exposures.csv","candidate_refined_opportunity.csv","primary_pairs.csv","candidate_exposure_plan.csv","unique_exposures.csv","step12_overall_best_bd_solution.csv","step12_all_family_best_fits.csv","step12_bd_fit_summary_compact.csv","step12_candidate_photometry_78.csv","step12_run_manifest.json","photometry_long.csv","archive_387132.csv","archive_1651050.csv","program_geometric_coverage.csv","exposure_download_plan.csv","site_run_audit.csv","real_candidate_astrometry.csv","regular_recovery_map.png","cell_recovery.csv","dave125_combined_review_NO_CUT.csv"}
PRUNE={".git",".cache","__pycache__","miniforge3","anaconda3","pm212_env","cal_env","site-packages","node_modules","checkpoints","native_images","core_images","lost+found",".Trash","proc","sys","dev"}
FROZEN_HASHES={
 "data/02_479_v13_COSMOS2025_sersic_Re_crossmatch_NO_CUT.csv":"1c988534ce895a245a7e8fd73c8a4a3b5b602708048dcd9c32cb24b5e2f664de",
 "data/stellar_locus/results_v1/controls_primary.csv":"bba0072b013c01b8d1fed6ad124b911f6708a2529de40d9d75c77ad9fa5cdc78",
 "data/stellar_locus/results_v1/candidates_primary_479_NO_CUT.csv":"1c69986689c9386a849600f756304ff2218211a08f12a4e554b4a8921e163eb5",
 "results/step05as_monotonic_20261130_053738/monotonic_locus.csv":"1fe9fd5846e9276ddd3e28a405a0a4e6c97ffc121098ec5377015030ed58f8fd",
 "results/step05as_monotonic_20261130_053738/summary.json":"82e565c3c9d9e5473bf95379aa567c01bafd2863d52f6135c04383f58059f699",
}
def say(s): print(s,flush=True)
def js(p,v): p.write_text(json.dumps(v,indent=2,default=str)+"\n")
def tab(p,rows,cols=None):
    pd.DataFrame(rows,columns=cols).to_csv(p,index=False)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
    return h.hexdigest()
def flags(s):
    v=s.astype(str).str.strip().str.lower().map({"true":True,"false":False,"1":True,"0":False,"1.0":True,"0.0":False})
    if v.isna().any(): raise ValueError("Invalid boolean")
    return v.astype(bool)
def integer_ids(s):
    t=s.astype(str).str.strip()
    if not t.str.fullmatch(r"[0-9]+").all(): raise ValueError("Non-integer candidate ID")
    return t.map(int)
def archive(p):
    return p.name.lower().endswith((".tar.gz",".tar.bz2",".tar.xz",".tgz",".zip",".tar",".7z",".rar"))
def spectra(p):
    return p.suffix.lower() in SPECTRUM_EXT or (p.suffix.lower()==".gz" and Path(p.stem).suffix.lower() in SPECTRUM_EXT)
def family(p):
    v=str(p).lower()
    return [f for f,pat in FAMILIES.items() if re.search(pat,v,re.I)]
def describe(p):
    r=dict(path=str(p),exists=p.exists(),is_file=p.is_file(),bytes=0)
    if p.is_file(): r["bytes"]=p.stat().st_size
    return r
def git_info(p):
    try:
        def git(*x):return subprocess.check_output(["git","-C",str(p),*x],text=True,stderr=subprocess.DEVNULL,timeout=10).strip()
        if not p.is_dir():return {"path":str(p),"status":"NOT_FOUND"}
        return {"path":str(p),"status":"FOUND","head":git("rev-parse","HEAD"),"branch":git("rev-parse","--abbrev-ref","HEAD"),"dirty":bool(git("status","--porcelain","--untracked-files=no"))}
    except Exception as e:return {"path":str(p),"status":"NOT_A_VERIFIED_CHECKOUT","reason":str(e)}
def fit_header(p):
    # Header-only. A plausible FITS layout is not a checksum or pixel QC.
    r=describe(p)
    try:
        with fits.open(p,memmap=True,lazy_load_hdus=False) as h:
            r["hdus"]=";".join(x.name for x in h)
            r["filter"]=str(h[0].header.get("FILTER",""))
            r["program"]=str(h[0].header.get("PROGRAM",""))
            r["mjd_start"]=h[0].header.get("EXPSTART",h[0].header.get("MJD-BEG"))
            r["mjd_end"]=h[0].header.get("EXPEND",h[0].header.get("MJD-END"))
            if "SCI" in h:
                r["bunit"]=h["SCI"].header.get("BUNIT")
                r["sci_shape"]=str(h["SCI"].shape)
                r["has_err"]="ERR" in h
                r["has_mask"]="DQ" in h or "WHT" in h
            spans=[(x.fileinfo() or {}) for x in h]
            end=max((int(z.get("datLoc") or 0)+int(z.get("datSpan") or 0) for z in spans),default=0)
            r["status"]="HEADER_OK" if p.suffix.lower()==".gz" or end<=r["bytes"] else "TRUNCATED_LAYOUT"
    except Exception as e:r.update(status="HEADER_ERROR",reason=repr(e))
    return r

def scan(root,limit,seconds,depth,skip,report):
    start=time.monotonic();n=0
    rec=dict(root=str(root),status="COMPLETE",files=0,depth=depth,limit=limit,seconds=seconds,pruned_depth_dirs=0,skipped_nested_roots=0,errors=[])
    report.append(rec)
    if not root.is_dir():rec["status"]="ROOT_NOT_FOUND";return
    def onerr(e):rec["errors"].append(str(e))
    for dirpath,dirs,files in os.walk(root,onerror=onerr,followlinks=False):
        d=Path(dirpath);level=len(d.relative_to(root).parts)
        if level>=depth:
            rec["pruned_depth_dirs"]+=sum(x not in PRUNE and not x.startswith(".") for x in dirs)
            dirs[:]=[]
        else:
            nextdirs=[]
            for x in sorted(dirs):
                q=d/x
                if x in PRUNE or x.startswith(".") or q.is_symlink():continue
                if q.resolve() in skip:
                    rec["skipped_nested_roots"]+=1
                    continue
                nextdirs.append(x)
            dirs[:]=nextdirs
        for x in sorted(files):
            n+=1
            if n>limit or time.monotonic()-start>seconds:
                rec.update(status="CAPPED",files=n-1);return
            rec["files"]=n
            yield d/x
        if time.monotonic()-start>seconds:rec.update(status="CAPPED",files=n);return
    if rec["errors"] or rec["pruned_depth_dirs"]:rec["status"]="BOUNDED_OR_PARTIAL"

def filter_hint(p):
    v=str(p).lower()
    if not spectra(p) or not re.search(r"throughput|bandpass|filter.?curve|nircam.?filter|filter.?response|/filters/|jwst[._-]nircam|nircam[._-]f\d{3}",v):return []
    if PRODUCT.match(p.name) or re.search(r"mosaic|_sci_|_wht_|_err_|psf",p.name,re.I):return []
    return sorted(set(x.upper() for x in BAND_RE.findall(p.name)))
def sample_model(p):
    r=describe(p)
    try:
        if archive(p):
            r["status"]="ARCHIVE_ONLY_UNVERIFIED"
        elif p.suffix.lower() in {".fits",".fit"}:r.update(fit_header(p))
        elif p.suffix.lower() in {".nc",".nc4",".h5",".hdf5"}:
            import h5py
            with h5py.File(p,"r") as h:
                r["datasets"]={}
                def visit(n,o):
                    if isinstance(o,h5py.Dataset) and len(r["datasets"])<20:
                        r["datasets"][n]={"shape":o.shape,"attrs":{k:str(v)[:180] for k,v in o.attrs.items()}}
                h.visititems(visit)
            r["status"]="METADATA_READ"
        elif p.suffix.lower() in {".npy",".npz",".sav",".gz"}:r["status"]="FORMAT_CHECK_DEFERRED"
        else:
            with p.open("rb") as f:r["preview"]=f.read(1536).decode("utf-8","replace").splitlines()[:8]
            r["status"]="PREVIEW_READ"
    except Exception as e:r.update(status="METADATA_ERROR",reason=repr(e))
    return r
def sample_filter(p):
    r=describe(p)
    r["status"]="NEEDS_WAVELENGTH_UNIT_AND_RESPONSE_VALIDATION"
    try:
        if p.suffix.lower() in {".fits",".fit"}:r["metadata"]=fit_header(p)
        else:
            with p.open("rb") as f:r["preview"]=f.read(2048).decode("utf-8","replace").splitlines()[:10]
    except Exception as e:r.update(status="READ_ERROR",reason=repr(e))
    return r
def roster(p):
    d=pd.read_csv(p,dtype={"candidate_id":str,"v13_id":str})
    d["candidate_id"]=integer_ids(d.candidate_id)
    if len(d)!=212 or d.candidate_id.nunique()!=212:raise ValueError("Wrong 212 roster")
    if not np.isfinite(d[["ra_deg","dec_deg"]]).all().all():raise ValueError("Invalid coordinates")
    if not d.ra_deg.between(0,360,inclusive="left").all() or not d.dec_deg.between(-90,90).all():raise ValueError("Invalid sky coordinates")
    return d.sort_values("candidate_id").reset_index(drop=True)
def npz_receipts(roots,products):
    # Do not load pixel arrays. A receipt is evidence of a previous cache,
    # not independent verification of every WCS/pixel.
    rows=[]
    for root in roots:
        for d in sorted((root/"patches").glob("*")):
            if not d.is_dir():continue
            name=d.name+"_cal.fits"
            if name not in products:continue
            try:
                r=json.loads((d/"receipt.json").read_text())
                for x in r:
                    cid=int(x["candidate_id"])
                    p=d/(str(cid)+".npz")
                    state=x["status"]
                    ok=state=="CACHED" and p.is_file() and p.stat().st_size>0 and (d/"gwcs.asdf").is_file()
                    if state=="CACHED" and not ok:state="INCOMPLETE_CACHE"
                    rows.append(dict(filename=name,candidate_id=cid,cache_root=str(root),receipt_status=state,stamp_present=ok))
            except Exception as e:rows.append(dict(filename=name,candidate_id=-1,cache_root=str(root),receipt_status="INVALID_RECEIPT",stamp_present=False,reason=repr(e)))
    return rows

def main(a):
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    hold=[];warn=[];checks=[];roots_info=[]
    bd=a.bd;j=a.jwst;repo=a.repo
    prev=bd/"results/pm212_exposures_v1";v3=bd/"results/pm212_exposures_v3";pm=bd/"results/pm212_measurements_v1"
    cat=j/"Zhenkai/F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits"
    phase=j/"Dave125_PM_revision";stage2=j/"Dave125_PM_stage2";reg=j/"Dave125_PM_regular_map_120"
    def asset(label,p,required=True,sha_expected=None):
        r=describe(p);r.update(asset=label,required=required)
        r["status"]="PRESENT" if r["exists"] and (not r["is_file"] or r["bytes"]>0) else "NOT_FOUND_OR_EMPTY"
        if sha_expected and r["status"]=="PRESENT":
            r["sha256"]=sha(p);r["status"]="HASH_MATCH" if r["sha256"]==sha_expected else "HASH_MISMATCH"
        if required and r["status"] not in {"PRESENT","HASH_MATCH"}:hold.append(label+": "+r["status"])
        checks.append(r)
    assets=[
      ("parent_catalog",cat,True),("Dave_photometry_fixture",repo/"pm_footprint/results/v13_epoch_candidate_photometry_fixture_20261031.csv",True),
      ("Dave_125_roster",repo/"pm_footprint/dave125_positions.csv",True),
      ("Dave_morphology_evidence",Path.home()/"Dave125_morphology_audit_v2/dave125_combined_review_NO_CUT.csv",True),
      ("Dave_MAST_frozen",repo/"pm_footprint/results/mast_observations.csv",True),
      ("Dave_geometry",phase/"reference_grid.csv.gz",True),
      ("Dave_summary",phase/"summary.json",True),
      ("Dave_exposure_plan",phase/"exposure_download_plan.csv",True),
      ("Dave_stage2_audit",stage2/"site_audit.csv",False),
      ("Dave_stage5",j/"Dave125_PM_stage5/grid_screened/summary.json",False),
      ("Dave_template_trials",j/"Dave125_PM_candidate_completeness/candidate_trials.csv.gz",False),
      ("Dave_actual_astrometry",j/"Dave125_PM_real_followup/real_candidate_astrometry.csv",False),
      ("Dave_regular_grid_plan",reg/"cell_plan.csv",False),
      ("Dave_regular_grid_summary",reg/"summary.json",False),
      ("PM212_previous_roster",prev/"candidates_212.csv",False),
      ("PM212_measurements_roster",pm/"candidates_212.csv",False),
      ("PM212_refined_links",v3/"refined_candidate_exposure_plan.csv",True),
      ("PM212_refined_products",v3/"refined_unique_exposures.csv",True),
      ("PM212_opportunity",v3/"candidate_refined_opportunity.csv",True),
      ("PM212_primary_pairs",pm/"primary_pairs.csv",False),
      ("PM212_screen",pm/"PM212_cached_screen.csv",False),
      ("PM212_acquisition",pm/"acquisition_audit.csv",False),
      ("Models_root",a.models,True),
      ("SED_checkout",bd/"SED_fitting_BD",False),
      ("PRIMER_COSMOS",j/"PRIMER/primer-cosmos-grizli-v7.0",False),
      ("COSMOS2025_catalog",j/"COSMOS-Web/COSMOSWeb_mastercatalog_v1.1.fits",False),
      ("Native_F444W_PSF",bd/"psf/psf_F444W_003.fits",False),
      ("Native_F444W_PSF_alternate",j/"Zhenkai/F444W_catalog_update/psf_F444W_003.fits",False),
    ]
    for b in ("F115W","F150W","F277W","F444W"):
        for kind in ("SCI","ERR","WHT"):
            assets.append(("Native_"+b+"_"+kind,j/"Zhenkai"/(b+"_psf_matched_F444W_"+kind+"_v13.fits"),False))
    for label,p,req in assets:asset(label,p,req)
    for rel,h in FROZEN_HASHES.items():asset("Frozen212:"+rel,bd/rel,True,h)
    tab(out/"known_assets.csv",checks)
    js(out/"git_checkouts.json",[git_info(x) for x in [repo,bd,bd/"Brown_dwarf_search_repo",bd/"pm212_code",bd/"pm86_upstream",bd/"SED_fitting_BD",j/"Dave125_PM_stage4/exact_repo"]])

    # Check parent FITS schema without loading millions of rows.
    try:
        with fits.open(cat,memmap=True,lazy_load_hdus=True) as h:
            q=h[1]
            cols={c.name:str(c.unit or "") for c in q.columns}
            need_cols={"ID","RA","Dec","skycoord.ra","skycoord.dec"}|{"f_"+b for b in ("F115W","F150W","F277W","F444W")}|{"new_e_"+b for b in ("F115W","F150W","F277W","F444W")}
            if q.header["NAXIS2"]!=3280023 or len(cols)!=285 or not need_cols<=set(cols):raise ValueError("Frozen catalog schema mismatch")
            if any(cols["f_"+b]!="nJy" for b in ("F115W","F150W","F277W","F444W")):raise ValueError("Flux unit mismatch")
            js(out/"catalog_schema.json",{"rows":q.header["NAXIS2"],"columns":cols,"corrected_error_units_need_review":[b for b in ("F115W","F150W","F277W","F444W") if not cols["new_e_"+b]]})
    except Exception as e:hold.append("parent FITS schema: "+repr(e))
    # Dave's frozen seven, no new morphology selection or refitting.
    try:
        f=pd.read_csv(repo/"pm_footprint/results/v13_epoch_candidate_photometry_fixture_20261031.csv")
        d=pd.read_csv(repo/"pm_footprint/dave125_positions.csv")
        if len(f)!=125 or f.candidate_id.nunique()!=125 or set(f.candidate_id)!=set(d.candidate_id):raise ValueError("Dave 125 roster mismatch")
        z=f.merge(d[["candidate_id","ra_deg","dec_deg"]],on="candidate_id",suffixes=("","_ref"),validate="one_to_one")
        if any(np.max(abs(z[c]-z[c+"_ref"]))>=1e-6 for c in ("ra_deg","dec_deg")):raise ValueError("Dave coordinates mismatch")
        if not np.allclose(f.mag_F444W,31.4-2.5*np.log10(f.f_F444W),atol=1e-6,rtol=0):raise ValueError("Dave flux units")
        q=f[f.candidate_id.isin(DAVE_IDS)]
        if len(q)!=7:raise ValueError("Missing Dave IDs")
        q.to_csv(out/"dave7_input_PRIVATE.csv",index=False)
        dave_n=7
    except Exception as e:hold.append("Dave input roster: "+repr(e));dave_n=0
    d212=None;rosters=[]
    for p in [prev/"candidates_212.csv",pm/"candidates_212.csv"]:
        if p.is_file():
            try:
                q=roster(p);rosters.append(dict(path=str(p),sha256=sha(p),rows=len(q)))
                if d212 is None:d212=q
                elif d212.candidate_id.tolist()!=q.candidate_id.tolist() or not np.allclose(d212[["ra_deg","dec_deg"]],q[["ra_deg","dec_deg"]],atol=1e-9,rtol=0):raise ValueError("Conflicting 212 rosters")
            except Exception as e:hold.append("PM212 roster "+str(p)+": "+repr(e))
    if d212 is None:hold.append("No validated existing candidates_212.csv; do not regenerate automatically")
    else:d212.to_csv(out/"bd212_input_PRIVATE.csv",index=False)
    js(out/"roster_provenance.json",{"dave_count":dave_n,"bd212_count":0 if d212 is None else len(d212),"bd212_rosters":rosters,"note":"212 is the frozen working sample, not verified BD classification; exact signed four-band catalog join deferred."})

    # Inventory all expected dated products already identified by earlier work.
    plans=[]
    for kind,p in [("DAVE_F444W_RED_I2D",phase/"exposure_download_plan.csv"),("PM212_REFINED_CAL",v3/"refined_unique_exposures.csv")]:
        try:
            q=pd.read_csv(p)
            if kind=="PM212_REFINED_CAL" and (len(q)!=9211 or q.filename.nunique()!=9211):raise ValueError("Unexpected refined CAL roster")
            for row in q.to_dict("records"):
                name=str(row["filename"])
                if not PRODUCT.fullmatch(name):raise ValueError("Invalid product name "+name)
                plans.append(dict(scope=kind,filename=name,filter=row.get("band",row.get("filter","")),program=row.get("program",name[2:7] if name.startswith("jw") else ""),t_min=row.get("t0",row.get("t_min")),t_max=row.get("t1",row.get("t_max"))))
        except Exception as e:hold.append(kind+": "+repr(e))
    links=None
    try:
        links=pd.read_csv(v3/"refined_candidate_exposure_plan.csv")
        if len(links)!=11305 or links.duplicated(["candidate_id","filename"]).any() or links.candidate_id.nunique()!=212:raise ValueError("Refined plan count mismatch")
        if d212 is not None and set(links.candidate_id)!=set(d212.candidate_id):raise ValueError("Refined plan roster mismatch")
        if not set(links.filename)<=set(x["filename"] for x in plans if x["scope"]=="PM212_REFINED_CAL"):raise ValueError("Refined links not covered")
        if d212 is not None:
            q=links.merge(d212[["candidate_id","ra_deg","dec_deg"]],on="candidate_id",suffixes=("","_ref"),validate="many_to_one")
            if any(not np.allclose(q[c],q[c+"_ref"],atol=1e-9,rtol=0) for c in ("ra_deg","dec_deg")):raise ValueError("Refined coordinates mismatch")
    except Exception as e:hold.append("PM212 links: "+repr(e));links=None
    primary=set()
    try:
        p=pd.read_csv(pm/"primary_pairs.csv")
        for r in p.itertuples(index=False):
            for col in ("early_files","late_files"):
                for name in json.loads(getattr(r,col))[:2]:
                    primary.add((int(r.candidate_id),name))
    except Exception as e:warn.append("PM212 primary pair inventory unavailable: "+repr(e))
    # Keep earlier CAL product inventory distinct from I2D field inventory.
    products={x["filename"] for x in plans}
    required_bands=set(BASE_BANDS)|{x["filter"] for x in plans if isinstance(x["filter"],str) and BAND_RE.fullmatch(x["filter"])}
    say("Known dated products: "+str(len(products))+"; discovering local assets")
    roots=[]
    for x in [a.models,j,bd,Path.home(),*a.extra_root]:
        x=x.resolve()
        if x not in roots:roots.append(x)
    byname=collections.defaultdict(list);modelgroups={};filterrows=[];empirical=[];other=[];samples={};partial=[];native=[];psfs=[]
    for root in roots:
        say("SCAN "+str(root))
        for p in scan(root,a.max_files,a.seconds,a.depth,set(roots)-{root},roots_info):
            name=p.name;lower=name.lower()
            try:
                if PRODUCT.match(name):
                    byname[name.lower().removesuffix(".gz")].append(str(p))
                if lower.endswith((".fits",".fits.gz",".fit")) and not PRODUCT.match(name):
                    bands=sorted(set(b.upper() for b in BAND_RE.findall(name)))
                    if "psf" in lower and re.search(r"psf(?:ex|[_-]|\\.)|_psf",lower) and "psf_matched" not in lower:
                        psfs.append({**describe(p),"bands":";".join(bands)})
                    if bands and re.search(r"mosaic|psf_matched|(?:^|[_-])(?:sci|wht|err|exp)(?:[_-]|\\.)|primer|grizli",lower):
                        native.append({**describe(p),"bands":";".join(bands)})
                if name in EXACT_NAMES or re.search(r"(?:sed00|pm212|dave125).*(?:summary|manifest|inventory)\.json$",lower):
                    other.append(describe(p))
                hint=filter_hint(p)
                if hint:
                    filterrows.append(dict(path=str(p),bands=";".join(hint),bytes=p.stat().st_size))
                    continue
                fam=family(p)
                if fam and (archive(p) or spectra(p)) and not PRODUCT.match(name):
                    for f in fam:
                        key=(f,str(p.parent))
                        g=modelgroups.setdefault(key,dict(family=f,directory=str(p.parent),spectral_file_candidates=0,archives=0,bytes=0,examples=[]))
                        g["archives" if archive(p) else "spectral_file_candidates"]+=1
                        g["bytes"]+=p.stat().st_size
                        if len(g["examples"])<2:g["examples"].append(str(p))
                        samples.setdefault((f,"archive" if archive(p) else "extracted"),p)
                if re.search(r"empirical|bd_templates|spex|splat|bdnyc|simple[_-]?archive|confirmed[_-]?(?:bd|dwarf)|nirspec[_-]?(?:bd|dwarf)|brown[_-]?dwarf[_-]?spectra",str(p),re.I) and (spectra(p) or archive(p)) and not fam and not PRODUCT.match(name):
                    empirical.append(describe(p))
                if lower.endswith((".part",".partial",".download",".incomplete")) and ("fits" in lower or fam):partial.append(describe(p))
            except OSError as e:warn.append("stat "+str(p)+": "+str(e))
    js(out/"scan_roots.json",roots_info)
    if any(r["status"]!="COMPLETE" for r in roots_info):warn.append("Some discovery roots were absent/bounded/partial; NOT_LOCATED is not proof of absence.")
    tab(out/"discovered_relevant_files.csv",other)
    tab(out/"partial_downloads.csv",partial,["path","exists","is_file","bytes"])
    tab(out/"survey_mosaics_inventory.csv",native,["path","exists","is_file","bytes","bands"])
    tab(out/"psf_file_candidates.csv",psfs,["path","exists","is_file","bytes","bands"])
    mg=list(modelgroups.values());tab(out/"model_inventory.csv",mg,["family","directory","spectral_file_candidates","archives","bytes","examples"])
    js(out/"model_metadata_samples.json",[{"family":k[0],"kind":k[1],**sample_model(p)} for k,p in samples.items()])
    model_summary=[]
    for f in FAMILIES:
        h=[x for x in mg if x["family"]==f];n=sum(x["spectral_file_candidates"] for x in h);na=sum(x["archives"] for x in h)
        model_summary.append(dict(family=f,spectral_file_candidates=n,archives=na,status="EXTRACTED_CANDIDATES_FOUND" if n else "ARCHIVE_ONLY" if na else "NOT_LOCATED"))
    tab(out/"model_family_status.csv",model_summary)
    if not any(x["spectral_file_candidates"] for x in model_summary):hold.append("No extracted BD spectral model candidates found")
    tab(out/"filter_inventory.csv",filterrows,["path","bands","bytes"])
    filter_status=[];filter_samples=[]
    for b in sorted(required_bands):
        matches=[x for x in filterrows if b in x["bands"].split(";")]
        filter_status.append(dict(filter=b,n_candidate_files=len(matches),status="CANDIDATE_FOUND_NEEDS_VALIDATION" if matches else "NOT_LOCATED"))
        if matches:filter_samples.append({"filter":b,**sample_filter(Path(matches[0]["path"]))})
        else:hold.append("Throughput candidate not located: "+b)
    tab(out/"filter_status.csv",filter_status)
    js(out/"filter_metadata_samples.json",filter_samples)
    tab(out/"empirical_spectrum_candidates.csv",empirical,["path","exists","is_file","bytes"])
    if not psfs:hold.append("No PSF file candidates located; PSF library still requires per-filter validation")
    if not empirical:hold.append("Confirmed BD spectral library not located; empirical identification/coverage still needs validation")
    else:warn.append("Empirical candidate filenames do not establish confirmed classification or wavelength coverage.")

    receipt_rows=npz_receipts([prev,v3,pm],products)
    tab(out/"pm212_receipts_PRIVATE.csv",receipt_rows)
    cached={(x["candidate_id"],x["filename"]) for x in receipt_rows if x["stamp_present"]}
    outside={(x["candidate_id"],x["filename"]) for x in receipt_rows if x["receipt_status"]=="OUTSIDE_DETECTOR"}
    # Header-read each matching full product once (uncompressed). A full-file
    # presence check does not guarantee data integrity. Preserve duplicate paths.
    image_rows=[];header_rows=[]
    plan_by_name=collections.defaultdict(list)
    for entry in plans:plan_by_name[entry["filename"]].append(entry)
    for name in sorted(products|set(byname)):
        paths=sorted(set(byname.get(name.lower(),[])))
        state="NOT_LOCATED"
        chosen=""
        for file in paths:
            p=Path(file)
            if not p.is_file() or p.stat().st_size<2880:continue
            if name not in products:
                state="PRESENT_UNCHECKED_NOT_IN_PLAN";chosen=file;break
            if p.suffix.lower()==".gz":
                if not chosen:state="COMPRESSED_PRESENT_UNCHECKED";chosen=file
                continue
            r=fit_header(p);r["filename"]=name;header_rows.append(r)
            matches=True
            for spec in plan_by_name[name]:
                expected_filter=str(spec["filter"]).upper()
                if BAND_RE.fullmatch(expected_filter) and str(r.get("filter","")).upper()!=expected_filter:matches=False
                expected_program=str(spec["program"]).removesuffix(".0").lstrip("0")
                if expected_program.isdigit() and str(r.get("program","")).lstrip("0")!=expected_program:matches=False
                for key,header_key in (("t_min","mjd_start"),("t_max","mjd_end")):
                    try:
                        expected=float(spec[key])
                        if np.isfinite(expected) and (r.get(header_key) is None or abs(float(r[header_key])-expected)>.1):matches=False
                    except (TypeError,ValueError):pass
            r["plan_metadata_match"]=matches
            if r["status"]=="HEADER_OK" and matches and r.get("has_err") and r.get("has_mask"):
                state="HEADER_OK";chosen=file;break
            if not chosen:state="PRESENT_HEADER_OR_HDU_PROBLEM";chosen=file
        image_rows.append(dict(filename=name,local_status=state,local_path=chosen,n_paths=len(paths),all_paths=json.dumps(paths)))
    tab(out/"local_image_products.csv",image_rows)
    tab(out/"planned_image_header_checks.csv",header_rows)
    lookup={x["filename"]:x for x in image_rows}
    inv=[]
    for x in plans:
        n=x["filename"];l=lookup[n]
        inv.append({**x,"local_status":l["local_status"],"local_path":l["local_path"],"cached_candidate_stamps":0})
    counts=collections.Counter(name for _,name in cached)
    for x in inv:x["cached_candidate_stamps"]=counts[x["filename"]]
    tab(out/"dated_image_inventory.csv",inv)
    # Previous Dave cutouts by run and product: local spatial patches are
    # different from whole images and PM212 per-candidate CAL stamps.
    patch_rows=[]
    for root in [stage2,j/"Dave125_PM_real_followup",reg]:
        for d in list(root.glob("work_*/patches"))+[root/"patches",root/"f410m_patches"]:
            if d.is_dir():
                c=collections.Counter()
                for p in d.glob("*.npz"):
                    if p.stat().st_size>0:
                        obs=p.stem.split("_",1)[-1]
                        c[obs+"_i2d.fits"]+=1
                for n,v in c.items():patch_rows.append(dict(root=str(d),filename=n,nonempty_patches=v))
    tab(out/"dave_patch_inventory.csv",patch_rows,["root","filename","nonempty_patches"])
    if links is not None:
        pairs=set(zip(links.candidate_id.astype(int),links.filename))
        if not primary<=pairs:hold.append("Some PM212 primary products are absent from refined links")
        rr=[]
        for cid,name in sorted(pairs):
            full=lookup[name]["local_status"]=="HEADER_OK"
            state="CACHED_RECEIPT_PRESENT" if (cid,name) in cached else "OUTSIDE_DETECTOR_RECORDED" if (cid,name) in outside else "FULL_FITS_HEADER_OK" if full else "NOT_LOCATED_FOR_THIS_LINK"
            rr.append(dict(candidate_id=cid,filename=name,is_first_pair=(cid,name) in primary,availability=state))
        tab(out/"pm212_link_availability_PRIVATE.csv",rr)
        first=[x for x in rr if x["is_first_pair"]]
        first_missing=sum(x["availability"]=="NOT_LOCATED_FOR_THIS_LINK" for x in first)
        js(out/"pm212_availability_summary.json",{"all_metadata_links":len(rr),"all_link_counts":dict(collections.Counter(x["availability"] for x in rr)),"first_pair_links":len(first),"first_pair_counts":dict(collections.Counter(x["availability"] for x in first)),"first_pair_missing":first_missing,"note":"9211 products are alternatives, not a demand to download all. Missing first-pair cutout or full FITS is not a proof of no coverage."})
        if first_missing:warn.append("Some previous PM212 first-pair links have neither full FITS nor receipt-backed stamps.")
    invdf=pd.DataFrame(inv)
    if len(invdf):
        invdf.groupby(["scope","filter","local_status"],dropna=False).size().rename("n_products").reset_index().to_csv(out/"image_counts_by_filter.csv",index=False)
    dave_missing=sum(x["scope"]=="DAVE_F444W_RED_I2D" and x["local_status"]!="HEADER_OK" for x in inv)
    if dave_missing:warn.append("Some previous Dave field plan products lack header-checked full FITS; previous cutouts may be reusable. New depth grid requires its own coverage plan.")
    # A successful inventory is not permission to run. Final filters, image
    # subset, model wavelengths/units and exact signed photometry need review.
    env={}
    for n in ("numpy","pandas","astropy","scipy","shapely","matplotlib","astroquery","asdf","gwcs","stdatamodels","photutils","synphot","h5py","xarray","netCDF4"):
        try:env[n]=md.version(n)
        except md.PackageNotFoundError:env[n]="NOT_INSTALLED"
    js(out/"environment.json",{"host":socket.gethostname(),"python":sys.executable,"python_version":sys.version,"packages":env,"free_gib":{str(x):shutil.disk_usage(x).free/1024**3 for x in (j,bd,a.models) if x.is_dir()}})
    summary=dict(status="INVENTORY_COMPLETE",gate="HOLD_FOR_REVIEW",dave_candidates=dave_n,bd212_candidates=0 if d212 is None else len(d212),model_families=model_summary,filters=filter_status,empirical_candidate_files=len(empirical),survey_mosaic_candidates=len(native),psf_candidates=len(psfs),dated_plan_counts=dict(collections.Counter(x["scope"] for x in inv)),dave_full_i2d_not_header_checked=dave_missing,pm212_receipt_backed_links=len(cached),discovered_full_product_names=len(byname),hold_reasons=hold,warnings=warn,
        notes=["No new data downloaded or injected; no morphology or contaminant completeness.",
               "Bounded scans and filename hints are discovery only. Missing means not located; no assertion of archive absence.",
               "FITS header checks do not validate pixel values or checksums. Existing patch receipts do not establish readiness at new spatial positions.",
               "Historical Dave >=365-day red-filter and PM212 refined CAL plans have different scopes. A common multi-filter survey-wide depth/epoch plan has not yet been frozen.",
               "Model/filter wavelength coverage and flux units require validation before synthetic photometry. No new fitting or selection.",
               "Private report only: do not commit candidate tables or local paths to public GitHub."])
    js(out/"summary.json",summary)
    say(json.dumps(summary,indent=2))
    with zipfile.ZipFile(out/"review_completeness00.zip","w",zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.iterdir()):
            if p.is_file() and p.suffix in {".csv",".json",".txt",".log"}:z.write(p,p.name)
    say("REVIEW_ZIP="+str(out/"review_completeness00.zip"))

def self_test():
    assert family(Path("/models/Sonora_Elf_Owl/model.nc"))==["Sonora_Elf_Owl"]
    assert filter_hint(Path("/filters/JWST_NIRCam.F410M.dat"))==["F410M"]
    assert not filter_hint(Path("/filters/jw01727-o051_t051_nircam_f444w_i2d.fits"))
    assert integer_ids(pd.Series(["1","212"])).tolist()==[1,212]
    assert flags(pd.Series(["True","0"])).tolist()==[True,False]
    say("COMPLETENESS00 helper tests passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bd",type=Path,default=BD)
    p.add_argument("--jwst",type=Path,default=JWST)
    p.add_argument("--models",type=Path,default=MODELS)
    p.add_argument("--repo",type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument("--out",type=Path)
    p.add_argument("--extra-root",type=Path,action="append",default=[])
    p.add_argument("--max-files",type=int,default=600000)
    p.add_argument("--seconds",type=int,default=300)
    p.add_argument("--depth",type=int,default=14)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    self_test()
    if not a.self_test:
        if not a.out:p.error("--out required")
        main(a)
