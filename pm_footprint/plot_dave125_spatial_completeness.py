"""Read-only spatial summary of Dave125 PM recovery and morphology.
No new FITS, cache changes, interpolation, or injection trials.
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = Path("/mnt/E_202/JWST")
TIDS = (387132, 1651050)
LEADS = (*TIDS, 423357)
MU, FLOOR, A = .16607161045074453, .00693577857417356, .0010111293155836579

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def boolean(s):
    v = s.astype(str).str.lower().map({"true": True, "false": False, "1": True, "0": False, "1.0": True, "0.0": False})
    require(v.notna().all(), "Invalid boolean field: " + str(s.name))
    return v.astype(bool)

def check_roster(d, ref):
    require(len(d) == 125 and d.candidate_id.is_unique and set(d.candidate_id) == set(ref.candidate_id), "Different or duplicated candidate roster")
    z = d.merge(ref, on="candidate_id", suffixes=("", "_ref"), validate="one_to_one")
    for col in ("ra_deg", "dec_deg"):
        require(np.isfinite(z[col]).all() and np.max(abs(z[col]-z[col+"_ref"])) < 1e-6, "Coordinate mismatch: "+col)

def background(ax, g):
    q = g[g.wht > 0]
    ax.scatter(q.ra_deg, q.dec_deg, s=3, c="#dedede", marker="s", linewidths=0, rasterized=True, zorder=0)
    q = q[q.in_geometry]
    ax.scatter(q.ra_deg, q.dec_deg, s=3, c="#c6dce9", marker="s", linewidths=0, rasterized=True, zorder=1)

def positions(ax, q, **kw):
    return ax.scatter(q.ra_deg, q.dec_deg, **kw)

def setup(ax, bounds):
    ax.set_xlim(bounds[1], bounds[0])
    ax.set_ylim(bounds[2], bounds[3])
    ax.set_aspect(1/np.cos(np.deg2rad((bounds[2]+bounds[3])/2)))
    ax.set_xlabel("RA (deg)")
    ax.tick_params(labelsize=9)

def mark_leads(ax, d):
    for cid in LEADS:
        q = d[d.candidate_id == cid]
        positions(ax, q, marker="D" if cid == 423357 else "*", s=105, facecolors="none", edgecolors="black", linewidths=1.1, zorder=8)
        ax.annotate(str(cid), (q.ra_deg.iloc[0], q.dec_deg.iloc[0]), xytext=(5,5), textcoords="offset points", fontsize=8, zorder=9)

def recovery_panel(ax, d, tid, highlight=False):
    tag = str(tid)
    s = d["status_"+tag]
    v = d[s.eq("TESTED")]
    positions(ax, d[s.eq("NO_PAIR")], marker="x", c="#757575", s=20, linewidths=.8, zorder=3)
    positions(ax, d[~s.isin(["TESTED","NO_PAIR"])], marker="s", facecolors="none", edgecolors="black", s=30, linewidths=.9, zorder=4)
    p = positions(ax, v, c=100*v["recovery_"+tag], cmap="viridis", vmin=0, vmax=100, s=38, edgecolors="white", linewidths=.35, zorder=5)
    if highlight:
        positions(ax, d[d.stellar_locus.eq("WITHIN")], s=96, facecolors="none", edgecolors="#b44a16", linewidths=1.0, zorder=6)
        positions(ax, d[d.psf_priority], s=148, facecolors="none", edgecolors="#b44a16", linewidths=1.25, zorder=7)
    mark_leads(ax,d)
    ax.set_title(f"{tid}-like | F444W/F356W", fontsize=11)
    return p

def save(fig, out, name):
    fig.savefig(out/(name+".png"), dpi=260, bbox_inches="tight")
    fig.savefig(out/(name+".pdf"), bbox_inches="tight")
    plt.close(fig)

def main(a):
    ref = pd.read_csv(Path(__file__).parent/"dave125_positions.csv")
    phase = pd.read_csv(a.phase1/"candidate_sensitivity.csv")
    check_roster(phase, ref)
    d = phase[["candidate_id","ra_deg","dec_deg","geometric"]].copy()
    d.geometric = boolean(d.geometric)
    g = pd.read_csv(a.phase1/"reference_grid.csv.gz")
    g.in_geometry = boolean(g.in_geometry)
    q = g[g.wht>0]
    require(len(q)>0, "Empty F444W WHT footprint")
    area_fraction = float(q.in_geometry.mean())
    bounds = (q.ra_deg.min()-.025,q.ra_deg.max()+.025,q.dec_deg.min()-.025,q.dec_deg.max()+.025)

    m = pd.read_csv(a.morphology)
    check_roster(m, ref)
    mag = pd.to_numeric(m.MAG_AUTO,errors="coerce")
    fwhm = pd.to_numeric(m.FWHM_arcsec,errors="coerce")
    z = (fwhm-MU)/np.sqrt(FLOOR**2+A**2*10**(.8*(mag-25)))
    valid = m.match_status.eq("unique") & mag.between(18,27.5,inclusive="left") & np.isfinite(fwhm) & (fwhm>0)
    m["stellar_locus"] = np.where(m.match_status.eq("unique"),"UNASSESSED","UNMATCHED")
    m.loc[valid,"stellar_locus"] = np.select([z[valid]<-3,z[valid]>3],["BELOW","ABOVE"],default="WITHIN")
    m["psf_residual"] = pd.to_numeric(m.rms_residual_over_local_mad,errors="coerce")
    m["psf_priority"] = m.stellar_locus.eq("WITHIN") & np.isfinite(m.psf_residual) & m.psf_residual.le(1.5)
    require(m.stellar_locus.value_counts().to_dict()=={"BELOW":76,"WITHIN":20,"ABOVE":26,"UNMATCHED":3}, "Frozen morphology counts changed")
    require(set(m.loc[m.psf_priority,"candidate_id"])=={1038406,387132,423357,1651050,711005,268944,920430}, "Frozen seven-source diagnostic changed")
    d = d.merge(m[["candidate_id","mag_F444W","MAG_AUTO","FWHM_arcsec","stellar_locus","psf_residual","psf_priority"]],on="candidate_id",validate="one_to_one")

    t = pd.read_csv(a.templates/"candidate_completeness.csv")
    require(set(t.template_id)==set(TIDS) and len(t)==250, "Unexpected template roster")
    for tid in TIDS:
        h = t[t.template_id.eq(tid)].copy()
        check_roster(h,ref)
        require(h.status.isin(["TESTED","NO_PAIR","UNKNOWN"]).all(),"Unexpected template status")
        v = h[h.status.eq("TESTED")]
        require(len(v)==59 and v.band_second.eq("F356W").all() and v.n_moving.eq(100).all(), "Unexpected trial design")
        require(v.recovery.between(0,1).all() and np.allclose(v.recovery,v.n_recovered/v.n_moving),"Invalid recovery")
        require(h.loc[h.status.eq("UNKNOWN"),"recovery"].isna().all(),"Unknown encoded as measured recovery")
        require(h.loc[h.status.eq("NO_PAIR"),"recovery"].eq(0).all(),"Invalid NO_PAIR value")
        expect = {387132:(24,0,0,85),1651050:(5195,58,49,69)}[tid]
        actual = (int(v.n_recovered.sum()),int(v.recovery.ge(.5).sum()),int(v.recovery.ge(.8).sum()),int(v.n_false_motion.sum()))
        require(actual==expect, "Frozen injection result mismatch: "+str((tid,actual)))
        cols = ["status","recovery","recovery_lo","recovery_hi","n_moving","n_recovered","false_motion","operational_qa_pass"]
        d = d.merge(h[["candidate_id"]+cols].rename(columns={c:f"{c}_{tid}" for c in cols}),on="candidate_id",validate="one_to_one")

    # Exact sky locations, not interpolated recovery surfaces.
    rows=[]
    groups = {"All 125":d,"Within locus":d[d.stellar_locus.eq("WITHIN")],
              "Within + residual <= 1.5":d[d.psf_priority],
              "Below locus":d[d.stellar_locus.eq("BELOW")],
              "Above locus":d[d.stellar_locus.eq("ABOVE")],
              "Unmatched":d[d.stellar_locus.eq("UNMATCHED")]}
    for label,h in groups.items():
        for tid in TIDS:
            s=h["status_"+str(tid)]
            p=h.loc[s.eq("TESTED"),"recovery_"+str(tid)]
            rows.append(dict(group=label,template_id=tid,n_total=len(h),n_geometric=int(h.geometric.sum()),
                n_tested=len(p),n_no_pair=int(s.eq("NO_PAIR").sum()),n_unknown=int(s.eq("UNKNOWN").sum()),
                n_recovery_zero=int(p.eq(0).sum()),n_recovery_gt0=int(p.gt(0).sum()),
                n_recovery_lt50=int(p.lt(.5).sum()),n_recovery_50_to_lt80=int((p.ge(.5)&p.lt(.8)).sum()),
                n_recovery_ge50=int(p.ge(.5).sum()),n_recovery_ge80=int(p.ge(.8).sum()),
                mean_recovery_tested_pct=100*p.mean() if len(p) else np.nan))
    counts=pd.DataFrame(rows)

    a.out.mkdir(parents=True,exist_ok=False)
    d.to_csv(a.out/"candidate_spatial_completeness.csv",index=False)
    counts.to_csv(a.out/"counts_by_morphology.csv",index=False)
    d[d.stellar_locus.eq("WITHIN")].to_csv(a.out/"within_locus_20.csv",index=False)
    d[d.psf_priority].to_csv(a.out/"priority_7.csv",index=False)

    fig,ax=plt.subplots(1,3,figsize=(15,5.8),layout="constrained")
    for x in ax: background(x,g); setup(x,bounds)
    positions(ax[0],d[~d.geometric],marker="x",c="#757575",s=22,zorder=3)
    positions(ax[0],d[d.geometric],c="#175f8c",s=27,edgecolors="white",linewidths=.4,zorder=4)
    mark_leads(ax[0],d)
    ax[0].set_title(f"(a) Geometric overlap: {100*area_fraction:.1f}% of area\n{int(d.geometric.sum())}/125 candidates",fontsize=11)
    ax[0].set_ylabel("Dec (deg)")
    for x,tid,label in zip(ax[1:],TIDS,("b","c")):
        p=recovery_panel(x,d,tid)
        x.set_title("("+label+") "+x.get_title())
    fig.colorbar(p,ax=ax[1:],label="Conditional moving-source recovery (%)",shrink=.75)
    ax[0].legend(handles=[Line2D([],[],marker="s",color="none",markerfacecolor="#dedede",markeredgecolor="none",label="F444W footprint"),
        Line2D([],[],marker="s",color="none",markerfacecolor="#c6dce9",markeredgecolor="none",label="Geometric overlap"),
        Line2D([],[],marker="o",color="none",markerfacecolor="#175f8c",markeredgecolor="none",label="Inside overlap"),
        Line2D([],[],marker="x",color="#757575",linestyle="none",label="Outside overlap")],fontsize=8,loc="lower right")
    ax[1].legend(handles=[Line2D([],[],marker="x",color="#757575",linestyle="none",label="No selected pair"),
        Line2D([],[],marker="s",color="black",markerfacecolor="none",linestyle="none",label="Unknown"),
        Line2D([],[],marker="*",color="black",markerfacecolor="none",linestyle="none",label="Reported movers"),
        Line2D([],[],marker="D",color="black",markerfacecolor="none",linestyle="none",label="Unconfirmed lead")],fontsize=8,loc="lower right")
    save(fig,a.out,"spatial_completeness_3panel")

    fig,ax=plt.subplots(1,2,figsize=(10,5.9),layout="constrained")
    for x,tid in zip(ax,TIDS):
        background(x,g); setup(x,bounds); p=recovery_panel(x,d,tid,highlight=True)
    ax[0].set_ylabel("Dec (deg)")
    ax[0].legend(handles=[Line2D([],[],marker="o",color="#b44a16",markerfacecolor="none",markersize=9,linestyle="none",label="Within locus (20)"),
        Line2D([],[],marker="o",color="#b44a16",markerfacecolor="none",markersize=12,markeredgewidth=2,linestyle="none",label="Within + residual <= 1.5 (7)"),
        Line2D([],[],marker="x",color="#757575",linestyle="none",label="No selected pair"),
        Line2D([],[],marker="s",color="black",markerfacecolor="none",linestyle="none",label="Unknown")],fontsize=8,loc="lower right")
    fig.colorbar(p,ax=ax,label="Conditional moving-source recovery (%)",shrink=.8)
    save(fig,a.out,"morphology_completeness_overlay")

    # Optional field-wide Stage 5 point map, only held-out locations.
    field_status="NOT_AVAILABLE"
    try:
        meta=json.loads((a.stage5/"summary.json").read_text())
        require(meta["status"]=="QA_SCREENED_CONDITIONAL_GRID" and meta["maxmu"]==100 and meta["n_trials"]==220320,"Wrong Stage 5 provenance")
        sites=pd.read_csv(a.phase2/"site_audit.csv")
        require(len(sites)==425 and sites.site.is_unique,"Wrong site roster")
        sites=sites[sites.kind.eq("area_test")].copy()
        f=pd.read_csv(a.stage5/"site_recovery.csv.gz")
        f=f[f.kind.eq("area_test") & np.isclose(f.mag,26.2) & np.isclose(f.ratio,.3) & np.isclose(f.mu,50)]
        require(len(f)>0 and f.site.is_unique and set(f.site)<=set(sites.site),"Stage 5 scenario missing or inconsistent")
        h=sites[["site","ra_deg","dec_deg","status"]].merge(f[["site","band_second","n","recovery","calibration"]],on="site",how="left",validate="one_to_one")
        h["map_status"]=np.select([h.calibration.eq("CALIBRATED") & h.recovery.notna(),h.recovery.notna(),h.status.eq("NO_PAIR")],["QA_SUPPORTED","QA_UNSUPPORTED","NO_PAIR"],default="UNKNOWN")
        h.to_csv(a.out/"stage5_field_sites_m26p2_r0p3_mu50.csv",index=False)
        fig,x=plt.subplots(figsize=(7,6.5),layout="constrained")
        background(x,g);setup(x,bounds);x.set_ylabel("Dec (deg)")
        v=h[h.map_status.eq("QA_SUPPORTED")]
        p=positions(x,v,c=100*v.recovery,cmap="viridis",vmin=0,vmax=100,s=39,edgecolors="white",linewidths=.4,zorder=4)
        positions(x,h[h.map_status.eq("QA_UNSUPPORTED")],marker="s",facecolors="none",edgecolors="#9467bd",s=36,zorder=4,label="QA unsupported")
        positions(x,h[h.map_status.eq("NO_PAIR")],marker="x",c="#777777",s=24,zorder=4,label="No selected pair")
        positions(x,h[h.map_status.eq("UNKNOWN")],marker="+",c="#333333",s=24,zorder=4,label="Unknown")
        positions(x,d,marker="o",s=24,facecolors="none",edgecolors="#222222",linewidths=.6,zorder=5,label="Dave 125 positions")
        mark_leads(x,d);x.legend(fontsize=8,loc="lower right")
        fig.colorbar(p,ax=x,label="Conditional recovery (%) at tested sites")
        x.set_title("Stage 5 held-out area sites\nm444 = 26.2, flux ratio = 0.3, motion = 50 mas/yr",fontsize=11)
        save(fig,a.out,"stage5_field_recovery")
        field_status="COMPLETE"
    except Exception as exc:
        field_status="NOT_PLOTTED: "+repr(exc)
        print(field_status)

    summary=dict(n_candidates=len(d),geometric_fraction_area=area_fraction,n_geometric_candidates=int(d.geometric.sum()),stage5_field_map=field_status,
        notes=["Background is sampled geometric coverage, not an interpolated completeness map.",
               "Both candidate templates use F444W/F356W and are conditional diagnostics; stationary false-motion QA threshold was exceeded.",
               "Recovery at a position describes an injected fixed template, not the actual candidate.",
               "The seven-source morphology group is exploratory, not a new selection or confirmed UCD list.",
               "Unknown and no selected pair are distinguished from tested zero recovery. No physical PM upper limits inferred."])
    (a.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(counts.to_string(index=False))
    print(d.loc[d.psf_priority,["candidate_id","geometric","status_387132","recovery_387132","status_1651050","recovery_1651050"]].to_string(index=False))
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--templates",type=Path,default=ROOT/"Dave125_PM_candidate_completeness")
    p.add_argument("--morphology",type=Path,default=Path.home()/"Dave125_morphology_audit_v2/dave125_combined_review_NO_CUT.csv")
    p.add_argument("--stage5",type=Path,default=ROOT/"Dave125_PM_stage5/grid_screened")
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
