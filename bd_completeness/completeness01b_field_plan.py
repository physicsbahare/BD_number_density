#!/usr/bin/env python3
"""COMPLETENESS01B: geometry-only shared I2D depth planning.

Use the frozen v13 WHT-positive equal-area grid and saved MAST metadata.
No archive queries/downloads, depth inference from metadata, source injection,
selection or modification of prior results. CAL and I2D remain separate.
This plan is a product discovery pool, not a mandatory download list.
"""
import argparse, hashlib, json, os, re, sys, traceback, zipfile
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from shapely import contains_xy
from pm_footprint.exact_geometry import lambert, polygon_region, bands, DEG2_PER_SR
from pm_footprint.local_pm_sensitivity import MOSAIC

CORE={"F115W","F150W","F277W","F356W","F410M","F444W"}
RED={"F277W","F356W","F410M","F444W"}
FILTER=re.compile(r"^F\d{3,4}[WMN]$")
AREA=np.deg2rad(12/3600)**2*DEG2_PER_SR

def say(s):print(s,flush=True)
def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1024**2),b""):h.update(chunk)
    return h.hexdigest()
def table(p,rows,columns=None):
    pd.DataFrame(rows,columns=columns).to_csv(p,index=False)
def save(p,obj):p.write_text(json.dumps(obj,indent=2,default=str)+"\n")
def need(v,msg):
    if not v:raise ValueError(msg)

def separation(mask,t0,t1,early_end,late_start,gap):
    return mask & ((t0-early_end>=gap)|(late_start-t1>=gap))
def extremes(rows,masks,n,select):
    early=np.full(n,np.inf);late=np.full(n,-np.inf)
    for r,m in zip(rows,masks):
        if select(r):
            early[m]=np.minimum(early[m],r["mjd_end"])
            late[m]=np.maximum(late[m],r["mjd_start"])
    return early,late
def self_test():
    m=np.array([True,True,False,True])
    e=np.array([0.,80.,0.,np.inf]);l=np.array([10.,80.,100.,-np.inf])
    need(separation(m,100,101,e,l,30).tolist()==[True,False,False,False],"time interval test")
    rows=[dict(mjd_start=1,mjd_end=3),dict(mjd_start=40,mjd_end=41)]
    q=[np.array([True,False]),np.array([True,True])]
    e,l=extremes(rows,q,2,lambda r:True)
    need(e.tolist()==[3,41] and l.tolist()==[40,40],"epoch extremes")
    say("COMPLETENESS01B geometry helper tests passed")
def discover_local(jwst,expected,prior):
    found=defaultdict(set)
    for r in prior.itertuples(index=False):
        if r.filename in expected and isinstance(r.local_path,str) and r.local_path:
            p=Path(r.local_path)
            if p.is_file() and p.stat().st_size>=2880:found[r.filename].add(str(p))
    errors=[]
    def err(e):errors.append(str(e))
    for d,dirs,files in os.walk(jwst,followlinks=False,onerror=err):
        dirs[:]=[x for x in dirs if not x.startswith(".") and x not in {"__pycache__","checkpoints","native_images","core_images"}]
        for f in files:
            n=f.lower().removesuffix(".gz")
            if n in expected:
                p=Path(d)/f
                try:
                    if p.stat().st_size>=2880:found[n].add(str(p))
                except OSError as e:errors.append(str(e))
    return found,errors
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    inv=a.inventory/"dated_image_inventory.csv"
    p=a.pilot/"summary.json"
    summary=json.loads(p.read_text())
    need(summary["status"]=="PILOT_COMPLETE" and summary["products_processed"]==12 and summary["measured_tiles"]==192,"Pilot is not the reviewed successful run")
    need(digest(inv)==summary["inventory_sha256"],"Inventory differs from pilot input")
    prior=pd.read_csv(inv,dtype={"program":str})
    grid=pd.read_csv(a.grid)
    grid=grid[np.isfinite(grid.wht)&(grid.wht>0)].reset_index(drop=True)
    need(len(grid)>0 and .53<len(grid)*AREA<.54,"Unexpected 12-arcsec v13 WHT grid area")
    need(not grid.duplicated(["ra_deg","dec_deg"]).any(),"Duplicate grid positions")
    x,y=lambert(grid.ra_deg.to_numpy(),grid.dec_deg.to_numpy());n=len(x)
    raw=pd.read_csv(a.mast,dtype={"proposal_id":str})
    f=raw[(raw.obs_collection.str.upper()=="JWST")&(raw.instrument_name.str.upper()=="NIRCAM/IMAGE")&
          (raw.dataproduct_type.str.lower()=="image")&(raw.intentType.str.lower()=="science")&(raw.dataRights.str.upper()=="PUBLIC")].copy()
    rows=[];masks=[];excluded=[];seen={}
    for r in f.itertuples(index=False):
        obs=str(r.obs_id).lower()
        if not MOSAIC.fullmatch(obs):continue
        fs={b for b in bands(r.filters) if FILTER.fullmatch(b)}
        if len(fs)!=1:
            excluded.append(dict(obs_id=obs,reason="NOT_SINGLE_NIRCAM_FILTER"));continue
        b=fs.pop()
        if b not in CORE and not a.all_bands:continue
        t0,t1=float(r.t_min),float(r.t_max)
        if not np.isfinite(t0+t1) or t1<t0:
            excluded.append(dict(obs_id=obs,reason="INVALID_TIME"));continue
        try:
            geom=polygon_region(r.s_region)
            mask=contains_xy(geom,x,y)
        except Exception as e:
            excluded.append(dict(obs_id=obs,reason="GEOMETRY_ERROR",detail=repr(e)));continue
        if not mask.any():continue
        sig=(b,str(r.proposal_id),t0,t1)
        if obs in seen:
            if seen[obs]!=sig:raise ValueError("Conflicting duplicate observation "+obs)
            continue
        seen[obs]=sig
        rows.append(dict(obs_id=obs,filename=obs+"_i2d.fits",program=str(r.proposal_id).removesuffix(".0").lstrip("0"),filter=b,
                         mjd_start=t0,mjd_end=t1,duration_days=t1-t0,epoch_status="DATED_LE30D" if t1-t0<=30 else "LONG_COMPOSITE_REVIEW",geometry_grid_points=int(mask.sum())))
        masks.append(mask)
    need(len(rows)>0,"No intersecting dated I2D metadata")
    # Long composites retained for depth planning, excluded from PM geometry.
    dated=[r["epoch_status"]=="DATED_LE30D" for r in rows]
    re,rl=extremes(rows,masks,n,lambda r:r["epoch_status"]=="DATED_LE30D" and r["program"]=="1727" and r["filter"]=="F444W")
    ae,al=extremes(rows,masks,n,lambda r:r["epoch_status"]=="DATED_LE30D")
    dave=np.zeros(n,bool);shared=np.zeros(n,bool)
    dave_band=defaultdict(lambda:np.zeros(n,bool));shared_band=defaultdict(lambda:np.zeros(n,bool))
    coverage=defaultdict(lambda:np.zeros(n,bool));band_coverage=defaultdict(lambda:np.zeros(n,bool))
    scope={}
    for r,m,dt in zip(rows,masks,dated):
        q=separation(m,r["mjd_start"],r["mjd_end"],re,rl,365) if dt and r["filter"] in RED else np.zeros(n,bool)
        v=separation(m,r["mjd_start"],r["mjd_end"],ae,al,30) if dt else np.zeros(n,bool)
        dave|=q;shared|=v;dave_band[r["filter"]]|=q;shared_band[r["filter"]]|=v
        coverage[(r["program"],r["filter"])]|=m;band_coverage[r["filter"]]|=m
        r.update(geometry_area_deg2=int(m.sum())*AREA,dave_reference_separated_points=int(q.sum()),shared_any_filter_separated_points=int(v.sum()))
        scope[r["filename"]]=r
    # Mark the reference products which have eligible late/early partners;
    # do not require the reference to be its own separated epoch.
    red_e,red_l=extremes(rows,masks,n,lambda r:r["epoch_status"]=="DATED_LE30D" and r["filter"] in RED)
    for r,m in zip(rows,masks):
        if r["epoch_status"]=="DATED_LE30D" and r["program"]=="1727" and r["filter"]=="F444W":
            q=separation(m,r["mjd_start"],r["mjd_end"],red_e,red_l,365)
            r["dave_reference_separated_points"]=int(q.sum())
    say("Field product pool: "+str(len(rows))+"; refreshing local file presence")
    paths,errors=discover_local(a.jwst,set(scope),prior)
    checked=set(prior.loc[prior.local_status.eq("HEADER_OK"),"filename"])
    old=set(prior.loc[prior.scope.eq("DAVE_F444W_RED_I2D"),"filename"])
    for r in rows:
        name=r["filename"];ps=sorted(paths[name])
        r.update(local_status="PREVIOUS_HEADER_OK_PATH_PRESENT" if ps and name in checked else "LOCAL_CANDIDATE_NEEDS_HEADER_QC" if ps else "NOT_LOCATED",
                 local_paths=json.dumps(ps),n_local_paths=len(ps),in_previous_dave_plan=name in old,
                 role_dave_depth_or_pm=r["program"]=="1727" and r["filter"] in CORE or r["dave_reference_separated_points"]>0,
                 role_shared_pm=r["shared_any_filter_separated_points"]>0)
    table(a.out/"field_i2d_product_pool.csv",rows)
    table(a.out/"excluded_metadata.csv",excluded,["obs_id","reason","detail"])
    table(a.out/"not_located_i2d_candidates.csv",[r for r in rows if r["local_status"]=="NOT_LOCATED"])
    data=pd.DataFrame(rows)
    groups=[]
    for (program,band),g in data.groupby(["program","filter"]):
        m=coverage[(program,band)]
        groups.append(dict(program=program,filter=band,products=len(g),local_candidates=int(g.n_local_paths.gt(0).sum()),not_located=int(g.n_local_paths.eq(0).sum()),
                           union_geometry_deg2=int(m.sum())*AREA,union_geometry_fraction=float(m.mean()),mjd_min=g.mjd_start.min(),mjd_max=g.mjd_end.max()))
    table(a.out/"program_filter_geometry.csv",groups)
    table(a.out/"filter_geometry.csv",[dict(filter=b,geometry_fraction=float(m.mean()),dave_separated_fraction=float(dave_band[b].mean()),shared_separated_fraction=float(shared_band[b].mean())) for b,m in sorted(band_coverage.items())])
    # Keep the old CAL plan separate, retain its counts and paths, never
    # infer that field I2D coverage is calibrated CAL completeness.
    cal=prior[prior.scope.eq("PM212_REFINED_CAL")]
    cal.groupby(["program","filter","local_status"],dropna=False).size().rename("products").reset_index().to_csv(a.out/"previous_cal_inventory_summary.csv",index=False)
    g=grid[["ra_deg","dec_deg"]].copy();g["dave_365d_red_geometry"]=dave;g["shared_30d_any_filter_geometry"]=shared
    for b,m in sorted(band_coverage.items()):g[b+"_geometry"]=m
    g.to_csv(a.out/"field_geometry_grid.csv.gz",index=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,2,figsize=(10,5),layout="constrained")
    for ax,m,title in zip(axs,[dave,shared],["Dave: F444W reference + red, >=365 d","Shared: any filter pair, >=30 d"]):
        ax.scatter(g.ra_deg,g.dec_deg,s=1,c=".8",rasterized=True)
        ax.scatter(g.ra_deg[m],g.dec_deg[m],s=1,c="steelblue",rasterized=True)
        ax.set_title(title,fontsize=10);ax.set_aspect("equal");ax.invert_xaxis();ax.set_xlabel("RA (deg)");ax.set_ylabel("Dec (deg)")
    fig.savefig(a.out/"field_geometry_plan.png",dpi=180);plt.close(fig)
    s=dict(status="PLAN_COMPLETE",gate="HOLD_FOR_PRODUCT_AND_DEPTH_QC",grid_points=n,grid_area_deg2=n*AREA,
           frozen_mast_sha256=digest(a.mast),grid_sha256=digest(a.grid),inventory_sha256=digest(inv),
           all_bands=a.all_bands,filters=sorted(band_coverage),products=len(rows),local_candidates=int(data.n_local_paths.gt(0).sum()),
           products_not_located=int(data.n_local_paths.eq(0).sum()),dave_geometry_fraction=float(dave.mean()),shared_any_filter_geometry_fraction=float(shared.mean()),
           previous_dave_products_not_in_pool=sorted(old-set(scope)),previous_cal_products=len(cal),metadata_exclusions=len(excluded),local_scan_errors=errors,
           notes=["Frozen archive metadata only; not a fresh MAST search, product availability or pixel-level coverage.",
                  "All-filter field pool is not a mandatory download list. Filter and epoch selection will be frozen after physical template and depth review.",
                  "Dave uses program 1727 F444W and red filter >=365 days; shared opportunity uses any filter >=30 days as in PM212 metadata, not actual detectability.",
                  "A dated I2D product spanning <=30 days is not necessarily a single visit; inspect exact timestamps before PM use.",
                  "Do not equate these geometry fractions to previous 59.5% without comparing identical product families and masks.",
                  "No injection, no SED fitting, no morphology completeness, no downloads. CAL remains a separate engine/data product.",
                  "Final source-masked empirical depth and validated filter-specific PSFs pending."])
    save(a.out/"summary.json",s);say(json.dumps(s,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inventory",type=Path);p.add_argument("--pilot",type=Path);p.add_argument("--mast",type=Path,default=Path("/home/bahareh/BD_number_density/pm_footprint/results/mast_observations.csv"))
    p.add_argument("--grid",type=Path,default=Path("/mnt/E_202/JWST/Dave125_PM_revision/reference_grid.csv.gz"))
    p.add_argument("--jwst",type=Path,default=Path("/mnt/E_202/JWST"));p.add_argument("--out",type=Path);p.add_argument("--all-bands",action="store_true");p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    else:
        if not all((a.inventory,a.pilot,a.out)):p.error("inventory, pilot, out required")
        if a.out.exists():p.error("Output already exists")
        code=0
        try:
            self_test();main(a)
        except Exception:
            code=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True)
            (a.out/"failure.txt").write_text(traceback.format_exc())
        finally:
            sys.stdout.flush();sys.stderr.flush()
            with zipfile.ZipFile(a.out/"review_completeness01b.zip","w",zipfile.ZIP_DEFLATED) as z:
                for f in sorted(a.out.iterdir()):
                    if f.is_file() and (f.suffix in {".csv",".json",".png",".txt"} or f.name.endswith(".csv.gz")):z.write(f,f.name)
                log=Path(str(a.out)+".log")
                if log.is_file():z.write(log,"run.log")
            say("REVIEW_ZIP="+str(a.out/"review_completeness01b.zip"))
        raise SystemExit(code)
