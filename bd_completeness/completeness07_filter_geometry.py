#!/usr/bin/env python3
"""Dave125: exact archival polygons on the frozen Phase-1 WHT-positive grid.
One denominator for all filters, 365-day conservative interval separation.
Two explicitly distinguished scopes: original all-public archive definition
(including F277W for reconciliation), and program-1727 F444W reference with
dated observation-level i2d products, matching the PM injection pipeline.
No downloads, no image reads, no injections, no changes to existing outputs.
"""
import argparse, hashlib, json, zipfile, traceback
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
from shapely import STRtree, contains_xy
from shapely.geometry import Polygon
from shapely.ops import unary_union
from astropy.time import Time
from pm_footprint import empirical_pm_recovery as s2
from pm_footprint import local_pm_sensitivity as p1
from pm_footprint import exact_geometry as eg

BANDS=("F444W","F356W","F410M","F277W")
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def say(x):print(x,flush=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def union(parts):return unary_union(parts) if parts else Polygon()
def membership(m,x,y):
    return contains_xy(m,x,y) if not m.is_empty else np.zeros(len(x),bool)
def area_deg(m):return float(m.area*eg.DEG2_PER_SR)

def archive_masks(raw,survey):
    # Same public science NIRCam imaging records and conservative interval
    # separation as exact_geometry.compute. Do not switch to midpoint gaps.
    f=raw.loc[raw.obs_collection.astype(str).str.upper().eq("JWST")
      &raw.instrument_name.astype(str).str.upper().eq("NIRCAM/IMAGE")
      &raw.dataproduct_type.astype(str).str.lower().eq("image")
      &raw.intentType.astype(str).str.lower().eq("science")
      &raw.dataRights.astype(str).str.upper().eq("PUBLIC")].copy()
    f["t_min"]=pd.to_numeric(f.t_min,errors="coerce")
    f["t_max"]=pd.to_numeric(f.t_max,errors="coerce")
    f=f[np.isfinite(f.t_min)&np.isfinite(f.t_max)&(f.t_max>=f.t_min)].reset_index(drop=True)
    polys=[eg.polygon_region(s) for s in f.s_region]
    filters=[eg.bands(v) for v in f.filters]
    is444=np.array(["F444W" in v for v in filters])
    i,j=STRtree(polys).query(polys,predicate="intersects")
    start=f.t_min.to_numpy();end=f.t_max.to_numpy()
    ok=(i<j)&(np.maximum(start[i]-end[j],start[j]-end[i])>=365)
    i,j=i[ok],j[ok];m={}
    for b in BANDS:
        has=np.array([b in v for v in filters])
        choose=(is444[i]&has[j])|(is444[j]&has[i])
        m[b]=union([polys[int(k)].intersection(polys[int(l)]) for k,l in zip(i[choose],j[choose])]).intersection(survey)
        say(f"ARCHIVE {b}: {int(choose.sum())} intersecting archive row pairs")
    return m

def tables(label,m,survey,x,y,cx,cy,cid,valid,cell,out):
    # WHT-positive mask, not rectangular area. Pixel-center convention
    # reproduced exactly from original Phase 1.
    all3=union([m[b] for b in BANDS[:3]])
    old=union(list(m.values()))
    m={**m,"ANY_3":all3,"ANY_RED_4":old,"F277W_ONLY_ADDITION":m["F277W"].difference(all3),
       "NONE_3":survey.difference(all3),"ALL_3":m["F444W"].intersection(m["F356W"]).intersection(m["F410M"])}
    g={k:membership(v,x,y)&valid for k,v in m.items()}
    c={k:membership(v,cx,cy) for k,v in m.items()}
    # Grid-level set operations preserve partition at shared boundaries.
    g["ANY_3"]=np.logical_or.reduce([g[b] for b in BANDS[:3]])
    g["ANY_RED_4"]=g["ANY_3"]|g["F277W"]
    g["F277W_ONLY_ADDITION"]=g["F277W"]&~g["ANY_3"]
    g["NONE_3"]=valid&~g["ANY_3"]
    g["ALL_3"]=np.logical_and.reduce([g[b] for b in BANDS[:3]])
    c["ANY_3"]=np.logical_or.reduce([c[b] for b in BANDS[:3]])
    c["ANY_RED_4"]=c["ANY_3"]|c["F277W"]
    c["F277W_ONLY_ADDITION"]=c["F277W"]&~c["ANY_3"]
    c["NONE_3"]=~c["ANY_3"]
    c["ALL_3"]=np.logical_and.reduce([c[b] for b in BANDS[:3]])
    n=int(valid.sum());n3=int(g["ANY_3"].sum());n4=int(g["ANY_RED_4"].sum())
    rows=[]
    for k in m:
        q=int(g[k].sum())
        rows.append(dict(scope=label,mask=k,n_grid=q,area_WHT_deg2=q*cell,
            pct_full_field=100*q/n,
            pct_of_three_filter_union=100*q/n3 if n3 and k in (*BANDS[:3],"ANY_3","ALL_3") else np.nan,
            pct_of_four_filter_union=100*q/n4 if n4 and k!="NONE_3" else np.nan,
            polygon_area_before_WHT_deg2=area_deg(m[k]),
            n_candidates=int(c[k].sum()),candidate_ids=";".join(str(z) for z in cid[c[k]])))
    df=pd.DataFrame(rows)
    # Eight mutually exclusive combinations; no double counting.
    ex=[]
    for flags in product((0,1),repeat=3):
        a=valid.copy();v=np.ones(len(cid),bool)
        for b,f in zip(BANDS[:3],flags):
            a&=g[b] if f else ~g[b];v&=c[b] if f else ~c[b]
        n0=int(a.sum())
        ex.append(dict(scope=label,**{b:int(f) for b,f in zip(BANDS[:3],flags)},
             combination="+".join(b for b,f in zip(BANDS[:3],flags) if f) or "NONE",
             n_grid=n0,area_WHT_deg2=n0*cell,pct_full_field=100*n0/n,
             pct_of_three_filter_union=100*n0/n3 if any(flags) and n3 else np.nan,
             n_candidates=int(v.sum()),candidate_ids=";".join(str(z) for z in cid[v])))
    ex=pd.DataFrame(ex)
    need(int(ex.n_grid.sum())==n and int(ex.n_candidates.sum())==len(cid),"Exclusive partition failed")
    need(n4-n3==int(g["F277W_ONLY_ADDITION"].sum()),"F277W reconciliation failed")
    pd.DataFrame({"candidate_id":cid,**c}).to_csv(out/(label+"_candidate_membership.csv"),index=False)
    return df,ex,g,c

def main(a):
    out=a.out
    info,rows,pairs,keep,grid,cand,ra,dec=s2.reconstruct(a.phase)
    f=a.phase/"reference_grid.csv.gz"
    original=pd.read_csv(f)
    ng=len(grid)
    need(len(original)==ng and np.allclose(original.ra_deg,grid.ra_deg,rtol=0,atol=1e-9) and np.allclose(original.dec_deg,grid.dec_deg,rtol=0,atol=1e-9),"Frozen grid coordinates mismatch")
    valid=np.isfinite(grid.wht.to_numpy(float))&(grid.wht.to_numpy(float)>0)
    need(np.array_equal(valid,np.isfinite(original.wht.to_numpy(float))&(original.wht.to_numpy(float)>0)),"Frozen WHT mask mismatch")
    cell=(float(info["grid_arcsec"])/3600.)**2
    base=int(valid.sum())*cell
    need(int(valid.sum())==48022 and abs(base-info["reference_wht_area_deg2"])<1e-10,"Expected original 48022 WHT-positive grid cells")
    raw=pd.read_csv(p1.HERE/"results/mast_observations.csv")
    _,_,survey,masks=eg.compute(raw,cand,baselines=(365,),return_masks=True)
    x,y=eg.lambert(ra[:ng],dec[:ng]);cx,cy=eg.lambert(ra[ng:],dec[ng:])
    cid=cand.candidate_id.to_numpy(int)
    old=membership(masks["365"]["f444w_plus_red"],x,y)&valid
    need(np.array_equal(old,original.in_geometry.to_numpy(bool)),"Old 59.5% mask cannot be reproduced")
    need(abs(old.sum()*cell-info["geometric_area_deg2"])<1e-10,"Old area mismatch")
    am=archive_masks(raw,survey)
    ad,ae,ag,ac=tables("all_public_archive",am,survey,x,y,cx,cy,cid,valid,cell,out)
    need(np.array_equal(ag["ANY_RED_4"],old),"Archive per-filter union differs from old 4-filter mask")
    # Stricter operational geometry: exact same dated i2d product roster
    # as the actual PM experiment, not all CAL/coadd/archive records.
    im={b:union([rows[i]["geom"].intersection(rows[j]["geom"]) for i,j in pairs if rows[j]["band"]==b]) for b in BANDS[:3]}
    # F277W deliberately absent in operational plan; omit misleading rows.
    im["F277W"]=Polygon()
    d,e,g,c=tables("CWeb_reference_dated_i2d",im,survey,x,y,cx,cy,cid,valid,cell,out)
    d=d[~d["mask"].isin(["F277W","ANY_RED_4","F277W_ONLY_ADDITION"])].copy()
    d["pct_of_four_filter_union"]=np.nan
    need(not (g["ANY_3"]&~old).any(),"Operational coverage outside original red archive mask")
    pd.concat([ad,d],ignore_index=True).to_csv(out/"coverage_by_filter.csv",index=False)
    pd.concat([ae,e],ignore_index=True).to_csv(out/"exclusive_overlap.csv",index=False)
    # Program and observing-date table. Areas are mask unions, not summed.
    programs=[]
    for prog,b in sorted({(rows[j]["program"],rows[j]["band"]) for i,j in pairs}):
        pp=[(i,j) for i,j in pairs if rows[j]["program"]==prog and rows[j]["band"]==b]
        m=union([rows[i]["geom"].intersection(rows[j]["geom"]) for i,j in pp])
        gg=membership(m,x,y)&valid;cc=membership(m,cx,cy)
        rr=[rows[j] for j in sorted({j for i,j in pp})]
        gaps=[max(rows[j]["t0"]-rows[i]["t1"],rows[i]["t0"]-rows[j]["t1"]) for i,j in pp]
        programs.append(dict(second_program=prog,second_filter=b,n_second_products=len(rr),
           first_observation_utc=Time(min(r["t0"] for r in rr),format="mjd").isot,
           last_observation_utc=Time(max(r["t1"] for r in rr),format="mjd").isot,
           min_gap_days=min(gaps),max_gap_days=max(gaps),area_WHT_deg2=int(gg.sum())*cell,
           pct_full_field=100*gg.sum()/valid.sum(),n_candidates=int(cc.sum()),
           candidate_ids=";".join(str(z) for z in cid[cc])))
    pd.DataFrame(programs).to_csv(out/"observing_programs.csv",index=False)
    # Compact per-cell masks for reproducibility; local only except compressed CSV.
    cells=grid.loc[valid,["ra_deg","dec_deg"]].copy()
    for prefix,m in (("archive",ag),("i2d",g)):
        for b in (*BANDS[:3],"ANY_3"):
            cells[prefix+"_"+b]=m[b][valid]
    cells["archive_F277W"]=ag["F277W"][valid]
    cells.to_csv(out/"coverage_grid.csv.gz",index=False,compression="gzip")
    summary=dict(status="COMPLETE_FROZEN_GRID_GEOMETRY",baseline_days=365,
        grid_arcsec=float(info["grid_arcsec"]),n_WHT_positive=int(valid.sum()),
        area_WHT_deg2=base,n_candidates=len(cid),
        old_4filter_area_deg2=float(old.sum()*cell),old_4filter_pct=float(100*old.sum()/valid.sum()),
        new_3filter_archive_area_deg2=float(ag["ANY_3"].sum()*cell),
        new_3filter_archive_pct=float(100*ag["ANY_3"].sum()/valid.sum()),
        F277W_only_extra_area_deg2=float(ag["F277W_ONLY_ADDITION"].sum()*cell),
        F277W_only_extra_pct=float(100*ag["F277W_ONLY_ADDITION"].sum()/valid.sum()),
        new_3filter_i2d_area_deg2=float(g["ANY_3"].sum()*cell),
        new_3filter_i2d_pct=float(100*g["ANY_3"].sum()/valid.sum()),
        source_grid_sha256=sha(f),mast_metadata_sha256=sha(p1.HERE/"results/mast_observations.csv"),
        notes=["All percentages share the original Phase-1 WHT-positive equal-area grid; polygon-area column is unmasked geometric area, not WHT-clipped.",
         "Original archive union includes F277W. The three-filter archive union differs only by removing F277W; same public science records and 365-day gap.",
         "Operational i2d union additionally restricts the reference to program 1727 F444W and the exact dated i2d product roster used in PM trials.",
         "F277W is excluded from the main red-filter astrometric coverage because of dropout selection, not from the photometric selection.",
         "Overlapping pair masks cannot be added. Exclusive combinations sum to the field area. Geometric coverage does not imply source detection or reliable motion."])
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    say(json.dumps(summary,indent=2))
    say(pd.concat([ad,d])[["scope","mask","area_WHT_deg2","pct_full_field","n_candidates"]].to_string(index=False))
    # Simple manuscript-ready map of exclusive usable red-filter coverage.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.patches import Patch
    colors=["#d9d9d9","#356487","#b08248","#80739e","#55856d","#8d6258","#5c7882","#32383e"]
    names=["No eligible pair","F444W","F356W","F444W + F356W","F410M","F444W + F410M","F356W + F410M","All three"]
    for label,mm in (("archive",ag),("dated_i2d",g)):
        code=mm["F444W"].astype(int)+2*mm["F356W"].astype(int)+4*mm["F410M"].astype(int)
        fig,ax=plt.subplots(figsize=(6.2,5.8),layout="constrained")
        ax.scatter(grid.ra_deg.to_numpy()[valid],grid.dec_deg.to_numpy()[valid],c=code[valid],s=3,marker="s",linewidths=0,cmap=ListedColormap(colors),norm=BoundaryNorm(np.arange(-.5,8.5,1),8),rasterized=True)
        ax.set(xlabel="RA (deg)",ylabel="Dec (deg)")
        ax.invert_xaxis();ax.set_aspect(1/np.cos(np.deg2rad(np.median(grid.dec_deg))))
        present=sorted(set(code[valid]));ax.legend(handles=[Patch(facecolor=colors[i],label=names[i]) for i in present],loc="upper center",bbox_to_anchor=(.5,-.12),ncol=2,frameon=False,fontsize=8)
        fig.savefig(out/(label+"_coverage.png"),dpi=300);fig.savefig(out/(label+"_coverage.pdf"));plt.close(fig)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase",type=Path,default=Path("/mnt/E_202/JWST/Dave125_PM_revision"))
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        with zipfile.ZipFile(a.out/"review_Dave_filter_geometry.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in (".csv",".json",".txt",".png",".pdf"):z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        say("REVIEW_ZIP="+str(a.out/"review_Dave_filter_geometry.zip"))
    raise SystemExit(rc)
