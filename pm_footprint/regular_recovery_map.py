"""Regular-cell empirical apparent-motion recovery map, Dave125.
One fixed scenario, same Stage-5 pair selection, PSF and search.
Cells display direct representative-site trial fractions, not interpolation.
No modifications of earlier FITS, patches, or results.
"""
import argparse, hashlib, json, shutil, traceback
from pathlib import Path
import numpy as np
import pandas as pd
from . import local_pm_sensitivity as p1
from . import empirical_pm_recovery as s2
from . import refine_pm_recovery as s3
from . import audit_red_pm_recovery as s4
from . import candidate_template_completeness as ct

ROOT=p1.ROOT
MAG,RATIO,MOTION=26.2,.3,50.
SEED=20261209
def say(s): print(s,flush=True)
def need(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):
    tmp=p.with_suffix(".tmp")
    tmp.write_text(json.dumps(v,indent=2)+"\n");tmp.replace(p)
def csv(p,d):
    tmp=p.with_suffix(".tmp");d.to_csv(tmp,index=False);tmp.replace(p)
def bools(s):
    v=s.astype(str).str.lower().map({"true":True,"false":False,"1":True,"0":False,"1.0":True,"0.0":False})
    need(v.notna().all(),"Invalid boolean "+str(s.name))
    return v.astype(bool)

def cells(grid,spacing):
    # Assign actual 12 arcsec reference grid points to nonoverlapping
    # equal-area Lambert cells. Select one uniformly random eligible point
    # per cell BEFORE seeing recovery, not the best-depth point.
    x,y=p1.lambert(grid.ra_deg.to_numpy(),grid.dec_deg.to_numpy())
    step=np.deg2rad(spacing/3600)
    ix=np.floor(x/step).astype(int);iy=np.floor(y/step).astype(int)
    g=pd.DataFrame(dict(site=np.arange(len(grid)),ix=ix,iy=iy,ra_deg=grid.ra_deg,dec_deg=grid.dec_deg,
                        geometric=bools(grid.geometric),wht=grid.wht))
    g=g[g.wht.gt(0)].copy()
    rows=[]
    for (i,j),q in g[g.geometric].groupby(["ix","iy"],sort=True):
        rng=np.random.default_rng(np.random.SeedSequence([SEED,int(i)+100000,int(j)+100000]))
        row=q.iloc[int(rng.integers(len(q)))]
        rows.append(dict(ix=int(i),iy=int(j),site=int(row.site),ra_deg=float(row.ra_deg),dec_deg=float(row.dec_deg),n_grid_points=len(q)))
    return g,pd.DataFrame(rows),step

def old_calibration(path):
    info=json.loads((path/"summary.json").read_text())
    need(info["status"]=="QA_SCREENED_CONDITIONAL_GRID" and info["maxmu"]==100 and info["n_trials"]==220320,"Wrong Stage-5 provenance")
    raw=Path(info["source_grid"])
    t=pd.read_csv(raw/"trials.csv.gz",usecols=["site","kind","band_second","mag","ratio","mu","detected","matched","q","scale","calibration"])
    need(len(t)==220320,"Wrong Stage-5 trial count")
    t=t[np.isclose(t.mag,MAG)&np.isclose(t.ratio,RATIO)&np.isclose(t.mu,0)].copy()
    for k in ("detected","matched"):t[k]=bools(t[k])
    factors={}
    for band,h in t[t.kind.eq("area_train")].groupby("band_second"):
        scale,flag,n,ns=ct.calibration(h)
        need(h.scale.nunique()==1 and np.isclose(h.scale.iloc[0],scale),"Stage-5 training scale changed")
        factors[band]=dict(scale=scale,calibration=flag,n_training_matched=n,n_training_sites=ns)
    need(factors,"No prior training scales")
    return factors

def render(out,g,plan,cand,step,info):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib.colors import Normalize
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    # Draw actual fine-grid polygons, clipped by the original WHT/geometry
    # samples. Each fine pixel inherits ONLY its own coarse cell's estimate.
    # No color in unsupported or unmeasured cells; no smoothing.
    h=g.merge(plan[["ix","iy","display_status","recovery"]],on=["ix","iy"],how="left",validate="many_to_one")
    h.loc[~h.geometric,"display_status"]="OUTSIDE"
    x,y=p1.lambert(h.ra_deg.to_numpy(),h.dec_deg.to_numpy())
    half=np.deg2rad(info["grid_arcsec"]/3600)/2
    dx=np.array([-half,half,half,-half]);dy=np.array([-half,-half,half,half])
    ra,dec=p1.inv_lambert(x[:,None]+dx,y[:,None]+dy)
    polygons=np.stack([ra,dec],axis=-1)
    fig,ax=plt.subplots(figsize=(7.4,7.1),layout="constrained")
    for status,color in [("OUTSIDE","#e7e7e7"),("NO_PAIR","#c9c9c9"),("UNKNOWN","#8e8e8e"),("UNSUPPORTED","#b6b6b6")]:
        mask=h.display_status.eq(status).to_numpy()
        if mask.any():
            ax.add_collection(PolyCollection(polygons[mask],facecolors=color,edgecolors="none",rasterized=True))
    valid=h.display_status.eq("SUPPORTED").to_numpy()
    p=PolyCollection(polygons[valid],cmap="viridis",norm=Normalize(0,100),edgecolors="none",rasterized=True)
    p.set_array(100*h.loc[valid,"recovery"].to_numpy())
    ax.add_collection(p)
    ax.scatter(cand.ra_deg,cand.dec_deg,s=24,facecolors="white",edgecolors="#202020",linewidths=.65,zorder=5)
    for cid in (387132,1651050,423357):
        q=cand[cand.candidate_id.eq(cid)]
        ax.scatter(q.ra_deg,q.dec_deg,s=135 if cid!=423357 else 75,marker="*" if cid!=423357 else "D",facecolors="white",edgecolors="black",linewidths=1.15,zorder=6)
        ax.annotate(str(cid),(q.ra_deg.iloc[0],q.dec_deg.iloc[0]),xytext=(7,7),textcoords="offset points",fontsize=9,zorder=7,
                    bbox=dict(facecolor="white",edgecolor="none",alpha=.75,pad=1))
    ax.set(xlim=(h.ra_deg.max()+.025,h.ra_deg.min()-.025),ylim=(h.dec_deg.min()-.025,h.dec_deg.max()+.025),xlabel="RA (deg)",ylabel="Dec (deg)")
    ax.set_aspect(1/np.cos(np.deg2rad(h.dec_deg.mean())))
    handles=[Line2D([],[],marker="o",color="none",markerfacecolor="white",markeredgecolor="black",label="Dave candidates (125)"),
             Line2D([],[],marker="*",color="none",markerfacecolor="white",markeredgecolor="black",markersize=11,label="Reported movers (2)"),
             Line2D([],[],marker="D",color="none",markerfacecolor="white",markeredgecolor="black",label="Unconfirmed lead (1)"),
             Patch(facecolor="#e7e7e7",label="Outside overlap"),Patch(facecolor="#c9c9c9",label="No selected pair"),
             Patch(facecolor="#8e8e8e",label="Not measured"),Patch(facecolor="#b6b6b6",label="Reliability not established")]
    ax.legend(handles=handles,loc="lower right",fontsize=8,framealpha=.94)
    fig.colorbar(p,ax=ax,label="Conditional motion recovery (%)",shrink=.83)
    fig.savefig(out/"regular_recovery_map.png",dpi=300,bbox_inches="tight")
    fig.savefig(out/"regular_recovery_map.pdf",bbox_inches="tight")
    plt.close(fig)

def main(a):
    need(a.spacing>=60 and a.spacing%12==0 and a.repeats>=30,"Use >=60 arcsec, multiple of 12, and >=30 repeats")
    info,rows,pairs,keep,grid,cand,ra,dec=s2.reconstruct(a.phase1)
    g,plan,step=cells(grid,a.spacing)
    need(len(plan)>0,"Empty cell plan")
    pair=s2.select_pairs(a.phase1,info,rows,pairs,keep,plan.site.to_numpy())
    plan["ref_index"],plan["second_index"]=pair[:,0],pair[:,1]
    plan["ref_file"]=[rows[i]["filename"] if i>=0 else "" for i in pair[:,0]]
    plan["second_file"]=[rows[i]["filename"] if i>=0 else "" for i in pair[:,1]]
    plan["band_second"]=[rows[i]["band"] if i>=0 else "" for i in pair[:,1]]
    products=sorted(set(pair.ravel())-{-1})
    scales=old_calibration(a.stage5)
    a.out.mkdir(parents=True,exist_ok=True)
    identity=dict(spacing=a.spacing,repeats=a.repeats,scenario=[MAG,RATIO,MOTION],seed=SEED,grid_signature=info["grid_signature"],
                  code={str(Path(m.__file__).name):sha(Path(m.__file__)) for m in (p1,s2,s3,s4,ct)},
                  self_sha=sha(Path(__file__)),plan_sha=hashlib.sha256(plan.to_csv(index=False).encode()).hexdigest(),calibration=scales)
    ip=a.out/"identity.json"
    if ip.exists():need(json.loads(ip.read_text())==identity,"Different run identity; choose new output")
    else:dump(ip,identity)
    csv(a.out/"cell_plan.csv",plan)
    patches=a.out/"patches";patches.mkdir(exist_ok=True)
    downloads=a.out/"downloads";downloads.mkdir(exist_ok=True)
    results=a.out/"sites";results.mkdir(exist_ok=True)
    # Reuse only exact same site and product patches from the frozen cache.
    _,_,oldwork=s3.load_stage2(a.phase2,a.phase1)
    def patch(sid,i):
        name=str(sid)+"_"+rows[i]["obs_id"]+".npz"
        old=oldwork/"patches"/name
        return old if old.is_file() else patches/name
    local=p1.local_index(a.root,downloads)
    needed=[]
    for i in products:
        use=plan.site[(pair==i).any(axis=1)].to_numpy()
        missing=[int(sid) for sid in use if not patch(sid,i).is_file()]
        if missing:needed.append((i,missing))
    new=sum(rows[i]["filename"] not in local for i,_ in needed)
    pre=dict(cells=len(plan),planned_sites=int((pair[:,0]>=0).sum()),unique_products=len(products),products_needing_patches=len(needed),
             missing_local_products=int(new),planned_trials=int((pair[:,0]>=0).sum())*a.repeats*2,
             scratch_free_gib=shutil.disk_usage(a.out).free/1024**3)
    dump(a.out/"preflight.json",pre);say(json.dumps(pre,indent=2))
    if a.plan_only:return
    # Do not start a partial download campaign silently.
    if new and not a.download:raise RuntimeError("Missing local products; inspect preflight, rerun with --download and explicit --max-new-downloads")
    if new>a.max_new_downloads and new:raise RuntimeError("Missing product count exceeds explicit download cap")
    pa=[]
    for i,missing in needed:
        r=rows[i];status="UNKNOWN";reason=""
        try:
            need(shutil.disk_usage(a.out).free>=a.reserve_gb*1024**3,"Scratch reserve reached")
            path,owned=p1.obtain(r,local,downloads,a.download,a.reserve_gb)
            s2.cutouts(path,r,missing,ra,dec,patches)
            if path.parent==downloads:path.unlink(missing_ok=True)
            status="COMPLETE" if all(patch(sid,i).is_file() for sid in missing) else "PARTIAL"
        except Exception as exc:reason=repr(exc)
        pa.append(dict(filename=r["filename"],status=status,reason=reason,requested=len(missing),available=sum(patch(sid,i).is_file() for sid in missing)))
        csv(a.out/"product_audit.csv",pd.DataFrame(pa));say(str(pa[-1]))
    profiles={b:s3.Profile(b,"ee") for b in s3.EE}
    output=[]
    for row in plan.itertuples(index=False):
        sid=int(row.site);i=int(row.ref_index);j=int(row.second_index)
        rec=dict(site=sid,status="NO_PAIR",reason="",band_second=row.band_second)
        if i>=0:
            rec["status"]="UNKNOWN"
            f=results/(str(sid)+".csv");m=results/(str(sid)+".json")
            try:
                if f.is_file() and m.is_file():
                    t=pd.read_csv(f);rec=json.loads(m.read_text())
                    need(len(t)==2*a.repeats and not t.duplicated(["mu","repeat"]).any(),"Incomplete cached trial results")
                else:
                    p,b=s2.Patch(patch(sid,i)),s2.Patch(patch(sid,j))
                    shift,res,C=s2.registration(p,b)
                    A=s4.ConsistentFrame(p,profiles[p.band]);B=s4.ConsistentFrame(b,profiles[b.band])
                    trials=[]
                    for rep in range(a.repeats):
                        for mu in (0.,MOTION):
                            rg=np.random.default_rng(np.random.SeedSequence([SEED,sid,rep]))
                            z=s3.trial(A,B,shift,res,C,MAG,RATIO,mu,rg,100.,(.005,4.))
                            trials.append(dict(site=sid,band_second=b.band,mu=mu,repeat=rep,**z))
                    t=pd.DataFrame(trials)
                    rec.update(status="TESTED",reason="",band_second=b.band,n_controls=len(res),
                               noise_ref_ujy=float(A.noise*p.sr*1e12),noise_second_ujy=float(B.noise*b.sr*1e12),
                               baseline_year=float((b.mjd-p.mjd)/365.25))
                    csv(f,t);dump(m,rec)
                scale=scales.get(rec["band_second"],{"scale":1.,"calibration":"INSUFFICIENT_NULLS"})
                for c in ("detected","matched"):t[c]=bools(t[c])
                t=ct.score(t,scale["scale"])
                mov=t[t.mu.gt(0)];null=t[t.mu.eq(0)]
                need(len(mov)==a.repeats and len(null)==a.repeats,"Incomplete motion/null trials")
                k=int(mov.hit.sum());fp=int(null.hit.sum());lo,hi=ct.wilson(k,len(mov))
                rec.update(recovery=k/len(mov),n_moving=len(mov),n_recovered=k,recovery_lo=lo,recovery_hi=hi,
                           n_null=len(null),n_false_motion=fp,calibration=scale["calibration"],scale=scale["scale"])
            except Exception as exc:
                rec=dict(site=sid,status="UNKNOWN",reason=repr(exc),band_second=row.band_second)
                (results/(str(sid)+"_error.txt")).write_text(traceback.format_exc())
        output.append(rec);csv(a.out/"site_progress.csv",pd.DataFrame(output))
        say(f"CELL {len(output)}/{len(plan)} site={sid} {rec['status']} {rec.get('recovery','')} {rec['reason']}")
    d=plan.merge(pd.DataFrame(output),on=["site","band_second"],validate="one_to_one")
    need(len(d)==len(plan),"Incomplete result roster")
    for col in ("recovery","n_null","n_false_motion","calibration","recovery_lo","recovery_hi"):
        if col not in d:d[col]=np.nan
    qa=[]
    for band,h in d[d.status.eq("TESTED")].groupby("band_second"):
        n=int(h.n_null.sum());fp=int(h.n_false_motion.sum())
        passed=bool(len(h)>=20 and n>=60 and h.calibration.eq("CALIBRATED").all() and fp/n<=.01)
        qa.append(dict(band_second=band,n_sites=len(h),n_null=n,n_false_motion=fp,false_motion_fraction=fp/n,pass_screen=passed))
    q=pd.DataFrame(qa,columns=["band_second","n_sites","n_null","n_false_motion","false_motion_fraction","pass_screen"])
    csv(a.out/"reliability_by_filter.csv",q)
    d=d.merge(q[["band_second","pass_screen"]],on="band_second",how="left",validate="many_to_one")
    d["display_status"]=np.select([d.status.eq("NO_PAIR"),d.status.eq("TESTED")&d.pass_screen.eq(True),d.status.eq("TESTED")],["NO_PAIR","SUPPORTED","UNSUPPORTED"],default="UNKNOWN")
    csv(a.out/"cell_recovery.csv",d)
    # Sampled-cell weights from actual WHT-positive geometric fine-grid counts.
    # Missing/support-failed cells remain unknown. These are not confidence intervals.
    w=d.n_grid_points.to_numpy()/len(g)
    v=d.recovery.where(d.display_status.eq("SUPPORTED"))
    v=v.mask(d.status.eq("NO_PAIR"),0)
    lower=float(np.sum(w*v.fillna(0)));upper=float(np.sum(w*v.fillna(1)))
    geo=float(g.geometric.mean())
    need(abs(w.sum()-geo)<1e-10,"Cell weights inconsistent with footprint")
    summary=dict(**pre,status="COMPLETE_CELL_DIAGNOSTIC",geometric_fraction=geo,
                 cell_status=d.display_status.value_counts().to_dict(),n_trials=int(d.n_moving.fillna(0).sum()+d.n_null.fillna(0).sum()) if "n_moving" in d else 0,
                 recovery_weighted_full_field_lower=lower,recovery_weighted_full_field_upper=upper,
                 notes=["One uniformly chosen fine-grid site per coarse cell, with local +/-3.5 arcsec injections. Color is a representative-site empirical estimate, not a measurement of every pixel or the true cell mean.",
                        "Frozen Stage-5 training scales; new null trials evaluated by second filter. The 1 percent engineering screen is not a calibrated 5-sigma tail.",
                        "A selected pair can be unavailable or fail registration. Unmeasured and unsupported cells are gray; zero measured recovery is a valid color.",
                        "Fixed scenario m444=26.2, second/F444W=0.3 for cross-filter and 1 for same filter, apparent motion=50 mas/yr. No intrinsic PM or population completeness.",
                        "Intervals in cell_recovery.csv are conditional Wilson trial intervals, not spatial uncertainty. Area bounds treat unsupported/unknown cells as [0,1]."])
    render(a.out,g,d,cand,step,info)
    dump(a.out/"summary.json",summary);say(json.dumps(summary,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--stage5",type=Path,default=ROOT/"Dave125_PM_stage5/grid_screened")
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--spacing",type=int,default=120)
    p.add_argument("--repeats",type=int,default=50)
    p.add_argument("--plan-only",action="store_true")
    p.add_argument("--download",action="store_true")
    p.add_argument("--max-new-downloads",type=int,default=0)
    p.add_argument("--reserve-gb",type=float,default=50)
    main(p.parse_args())
