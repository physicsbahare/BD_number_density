"""Read-only depth and two-epoch detection audit for PASP-102747.
Uses frozen Stage-1 tables, Stage-5 trials and cached noise metadata.
No FITS access, injection, refitting, or mutation of earlier outputs.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path("/mnt/E_202/JWST")
SCENARIOS = [(26.2,.1),(26.2,.3),(25.2,.3),(25.2,.1)]
TEMPLATES = {387132:(26.198,.161,23.,24),1651050:(25.180,.133,57.6,5195)}

def need(ok,msg):
    if not ok:
        raise ValueError(msg)

def flag(s):
    x=s.astype(str).str.lower().map({"true":True,"false":False,"1":True,"0":False,"1.0":True,"0.0":False})
    need(x.notna().all(),"Invalid boolean: "+str(s.name))
    return x.astype(bool)

def load_json(p):
    return json.loads(p.read_text())

def flux(m):
    return 10**((23.9-m)/2.5)

def depth(noise):
    noise=np.asarray(noise,dtype=float)
    need(np.isfinite(noise).all() and (noise>0).all(),"Invalid flux noise")
    return 23.9-2.5*np.log10(5*noise)

def two_depth(d,mag,ratio):
    f=flux(mag)
    f2=np.where(d.band_second.eq("F444W"),f,ratio*f)
    return (d.noise_ref_ujy<=f/5)&(d.noise_second_ujy<=f2/5)

def site_bounds(v,frac):
    # Sites uniformly sampled INSIDE the geometric mask, not the full field.
    return (float(v.fillna(0).mean()*frac),float(v.fillna(1).mean()*frac))

def raster(ax,g):
    q=g[g.wht>0]
    ax.scatter(q.ra_deg,q.dec_deg,s=3,c="#dddddd",marker="s",lw=0,rasterized=True,zorder=0)
    q=q[q.geometric]
    ax.scatter(q.ra_deg,q.dec_deg,s=3,c="#c6dce9",marker="s",lw=0,rasterized=True,zorder=1)

def finish(ax,g):
    q=g[g.wht>0]
    ax.set_xlim(q.ra_deg.max()+.02,q.ra_deg.min()-.02)
    ax.set_ylim(q.dec_deg.min()-.02,q.dec_deg.max()+.02)
    ax.set_aspect(1/np.cos(np.deg2rad(q.dec_deg.mean())))
    ax.set_xlabel("RA (deg)")
    ax.set_ylabel("Dec (deg)")

def save(fig,out,name):
    fig.savefig(out/(name+".png"),dpi=240,bbox_inches="tight")
    fig.savefig(out/(name+".pdf"),bbox_inches="tight")
    plt.close(fig)

def main(a):
    info=load_json(a.phase1/"summary.json")
    need(info["status"]=="CONDITIONAL_PROXY_COMPLETE_INPUTS" and info["product_mode"]=="i2d","Stage-1 incomplete or wrong product mode")
    frac=info["geometric_area_deg2"]/info["reference_wht_area_deg2"]
    grid=pd.read_csv(a.phase1/"sensitivity_grid.csv.gz")
    grid.geometric=flag(grid.geometric)
    good=grid.wht.gt(0)
    need(abs(grid.loc[good,"geometric"].mean()-frac)<1e-8,"Grid/area mismatch")
    cand=pd.read_csv(a.phase1/"candidate_sensitivity.csv")
    ref=pd.read_csv(Path(__file__).parent/"dave125_positions.csv")
    need(len(cand)==125 and cand.candidate_id.is_unique and set(cand.candidate_id)==set(ref.candidate_id),"Wrong candidate roster")
    z=cand.merge(ref,on="candidate_id",suffixes=("","_ref"),validate="one_to_one")
    for col in ("ra_deg","dec_deg"):
        need(np.max(abs(z[col]-z[col+"_ref"]))<1e-6,"Candidate coordinate mismatch")
    cand.geometric=flag(cand.geometric)
    need(cand.geometric.sum()==62,"Unexpected geometric candidate count")

    # Stage-1 finite mu5 threshold means both modeled SNRs >=5, regardless
    # of what motion value the finite threshold takes. This is a proxy, not
    # empirically measured source detection.
    fid="m26.2_r0.3_floor10_noise1.5_mu5_masyr"
    gdepth=good & np.isfinite(grid.fiducial_mu5_masyr)
    cdepth=np.isfinite(cand[fid])
    scen=pd.read_csv(a.phase1/"sensitivity_scenarios.csv")
    selected=scen[np.isclose(scen.per_visit_floor_mas,10)&np.isclose(scen.noise_multiplier,1.5)].copy()
    need(len(selected)==6,"Unexpected Stage-1 scenario table")
    f=selected[np.isclose(selected.m444,26.2)&np.isclose(selected.f356_or_f410_over_f444,.3)].iloc[0]
    need(np.isclose(gdepth.sum()/good.sum(),f.two_visit_snr5_area_fraction) and cdepth.sum()==f.two_visit_snr5_candidates,"Stage-1 proxy mismatch")
    selected["area_fraction_of_full_field_inside_geometry_not_assumed"]=selected.two_visit_snr5_area_fraction
    # Retain all six original scenarios, clearly labeled as analytical proxies.

    screened=load_json(a.stage5/"summary.json")
    need(screened["status"]=="QA_SCREENED_CONDITIONAL_GRID" and screened["maxmu"]==100 and screened["n_trials"]==220320,"Wrong Stage-5 summary")
    options=[Path(screened["source_grid"]),a.stage5.parent/"grid"]
    raw=next((p for p in options if (p/"trials.csv.gz").is_file() and (p/"identity.json").is_file()),None)
    need(raw is not None,"Original Stage-5 grid/trials.csv.gz or identity.json missing")
    rawinfo=load_json(raw/"summary.json")
    need(rawinfo["n_trials"]==220320 and rawinfo["maxmu"]==100,"Wrong raw Stage-5 grid")
    work=Path(load_json(raw/"identity.json")["source_cache"])
    need((work/"patches").is_dir(),"Frozen Stage-2 patch directory unavailable")
    sites=pd.read_csv(a.phase2/"site_audit.csv")
    need(len(sites)==425 and sites.site.is_unique,"Wrong Stage-2 roster")
    sites=sites[sites.kind.eq("area_test")].copy()
    need(len(sites)==200,"Wrong held-out site denominator")
    columns=["site","kind","band_second","mag","ratio","mu","repeat","noise1","noise2","detected","matched","hit","reason"]
    t=pd.read_csv(raw/"trials.csv.gz",usecols=columns)
    need(len(t)==220320 and not t.duplicated(["site","mag","ratio","mu","repeat"]).any(),"Stage-5 trial identity mismatch")
    t=t[t.kind.eq("area_test")].copy()
    need(t.site.nunique()==178 and set(t.site)<=set(sites.site),"Unexpected held-out processed locations")
    for c in ("detected","matched","hit"):
        t[c]=flag(t[c])
    t["correct_pair"]=t.detected&t.matched
    need(not (t.hit&t.mu.gt(0)&~t.correct_pair).any(),"Moving hit without correct pair")
    need(not (t.matched&~t.detected).any(),"Invalid matched flag")

    # The stored Stage-5 noise1/noise2 are fitted-amplitude noise in MJy/sr
    # pixel-sum units. Multiply by PIXAR_SR * 1e12 to get total microJy.
    # Only scalar sr and band are read from each compressed patch, not images.
    noise=[]
    si=sites.set_index("site")
    for sid,h in t.groupby("site"):
        r=si.loc[sid]
        need(r.status=="TESTED","Stage-5 tested site not registered in Stage-2")
        for col in ("noise1","noise2","band_second"):
            need(h[col].nunique()==1,"Nonconstant site noise/band")
        vals=[]
        for file,col in ((r.ref_file,"noise1"),(r.second_file,"noise2")):
            p=work/"patches"/(str(sid)+"_"+str(file).removesuffix("_i2d.fits")+".npz")
            with np.load(p,allow_pickle=False) as zz:
                sr=float(zz["sr"])
                band=str(zz["band"])
            need(np.isfinite(sr) and 0<sr<1e-10,"Bad pixel solid angle")
            vals.append((float(h[col].iloc[0])*sr*1e12,band))
        need(vals[0][1]=="F444W" and vals[1][1]==h.band_second.iloc[0],"Patch filter mismatch")
        noise.append(dict(site=sid,noise_ref_ujy=vals[0][0],noise_second_ujy=vals[1][0],band_second=vals[1][1]))
    s=sites[["site","ra_deg","dec_deg","status"]].merge(pd.DataFrame(noise),on="site",how="left",validate="one_to_one")
    tested=s.noise_ref_ujy.notna()
    s["depth_status"]=np.select([tested,s.status.eq("NO_PAIR")],["TESTED","NO_PAIR"],default="UNKNOWN")
    need(s.depth_status.value_counts().to_dict()=={"TESTED":178,"UNKNOWN":12,"NO_PAIR":10},"Unexpected held-out status counts")
    s.loc[tested,"F444W_5sigma_AB"]=depth(s.loc[tested,"noise_ref_ujy"])
    s.loc[tested,"second_5sigma_AB"]=depth(s.loc[tested,"noise_second_ujy"])

    area_rows=[]
    map_s=None
    for mag,ratio in SCENARIOS:
        h=s.copy()
        k=h.depth_status.eq("TESTED")
        h["both_expected_snr5"]=np.nan
        h.loc[k,"both_expected_snr5"]=two_depth(h.loc[k],mag,ratio).astype(float)
        h.loc[h.depth_status.eq("NO_PAIR"),"both_expected_snr5"]=0.
        for motion in (0.,50.):
            sub=t[np.isclose(t.mag,mag)&np.isclose(t.ratio,ratio)&np.isclose(t.mu,motion)]
            need(sub.site.nunique()==178 and sub.groupby("site").size().eq(3).all(),"Incomplete Stage-5 scenario")
            r=sub.groupby("site").agg(correct_pair_recovery=("correct_pair","mean"),accepted_pair=("detected","mean"),motion_recovery=("hit","mean")).reset_index()
            j=h.merge(r,on="site",how="left",validate="one_to_one")
            for col in ("correct_pair_recovery","accepted_pair","motion_recovery"):
                j.loc[j.depth_status.eq("NO_PAIR"),col]=0.
            need(j.loc[j.depth_status.eq("UNKNOWN"),"correct_pair_recovery"].isna().all(),"Unknown detection converted into a measurement")
            if motion==0:
                j["motion_recovery"]=np.nan # stationary hits are false alarms, not recovery
            row=dict(m444=mag,ratio=ratio,injected_apparent_motion_masyr=motion,n_area_sites=len(j),n_tested=int(k.sum()),n_no_pair=int(j.depth_status.eq("NO_PAIR").sum()),n_unknown=int(j.depth_status.eq("UNKNOWN").sum()))
            for col in ("both_expected_snr5","correct_pair_recovery","motion_recovery"):
                if col=="motion_recovery" and motion==0:
                    continue
                lo,hi=site_bounds(j[col],frac)
                row[col+"_full_field_lower_pct"]=100*lo
                row[col+"_full_field_upper_pct"]=100*hi
                row[col+"_overlap_lower_pct"]=100*lo/frac
                row[col+"_overlap_upper_pct"]=100*hi/frac
            row["n_tested_both_expected_snr5"]=int(j.both_expected_snr5.eq(1).sum())
            row["n_correct_pair_trials"]=int(sub.correct_pair.sum())
            row["n_trials"]=len(sub)
            area_rows.append(row)
            if (mag,ratio,motion)==(26.2,.3,50.):
                need(abs(row["motion_recovery_full_field_lower_pct"]-41.15)<.08,"Cannot reproduce previous Stage-5 area result")
                map_s=j.copy()
    need(map_s is not None,"Missing fiducial scenario")
    area=pd.DataFrame(area_rows)

    # Direct empirical depth of the 59 candidate-template image pairs.
    ct=pd.read_csv(a.templates/"candidate_completeness.csv")
    trials=pd.read_csv(a.templates/"candidate_trials.csv.gz",usecols=["site","candidate_id","template_id","mu","repeat","detected","matched","hit"])
    need(len(ct)==250 and len(trials)==23600 and set(ct.template_id)==set(TEMPLATES),"Wrong candidate template inputs")
    for col in ("detected","matched","hit"):
        trials[col]=flag(trials[col])
    trials["correct_pair"]=trials.detected&trials.matched
    audit=pd.read_csv(a.templates/"site_run_audit.csv")
    audit=audit[audit.kind.eq("candidate") & audit.status.eq("TESTED")].copy()
    need(len(audit)==59 and audit.site.is_unique,"Wrong candidate depth audit")
    audit=audit[["site","noise_ref_total_ujy","noise_second_total_ujy"]].rename(columns={"noise_ref_total_ujy":"noise_ref_ujy","noise_second_total_ujy":"noise_second_ujy"})
    merged=[]
    for tid,(mag,ratio,motion,nhit) in TEMPLATES.items():
        h=ct[ct.template_id.eq(tid)].copy()
        need(len(h)==125 and h.candidate_id.is_unique and set(h.candidate_id)==set(ref.candidate_id),"Wrong candidate template roster")
        h=h.merge(audit,on="site",how="left",validate="one_to_one")
        k=h.status.eq("TESTED")
        need(k.sum()==59 and h.loc[k,"band_second"].eq("F356W").all() and h.loc[k,"noise_ref_ujy"].notna().all(),"Wrong candidate template bands/noise")
        need(np.allclose(h.loc[k,"noise_second_total_ujy"],h.loc[k,"noise_second_ujy"]),"Candidate noise metadata mismatch")
        h.loc[k,"F444W_5sigma_AB"]=depth(h.loc[k,"noise_ref_ujy"])
        h.loc[k,"second_5sigma_AB"]=depth(h.loc[k,"noise_second_ujy"])
        h.loc[k,"both_expected_snr5"]=two_depth(h.loc[k],mag,ratio).astype(float)
        h.loc[h.status.eq("NO_PAIR"),"both_expected_snr5"]=0.
        for mu,label in ((0.,"stationary"),(motion,"moving")):
            q=trials[trials.template_id.eq(tid)&np.isclose(trials.mu,mu)]
            need(len(q)==5900 and q.groupby("candidate_id").size().eq(100).all(),"Wrong candidate trial count")
            z=q.groupby("candidate_id").agg(**{label+"_correct_pair":("correct_pair","mean"),label+"_hit":("hit","mean")}).reset_index()
            h=h.merge(z,on="candidate_id",how="left",validate="one_to_one")
            if label=="moving":
                need(q.hit.sum()==nhit and np.allclose(h.loc[k,"moving_hit"],h.loc[k,"recovery"]),"Candidate moving recovery mismatch")
        merged.append(h)
    c=pd.concat(merged,ignore_index=True)
    a.out.mkdir(parents=True,exist_ok=False)
    selected.to_csv(a.out/"stage1_analytical_depth_scenarios.csv",index=False)
    cand.assign(fiducial_two_epoch_snr5_proxy=cdepth).to_csv(a.out/"stage1_candidate_depth.csv",index=False)
    area.to_csv(a.out/"field_depth_and_detection.csv",index=False)
    s.to_csv(a.out/"stage5_site_depths.csv",index=False)
    map_s.to_csv(a.out/"fiducial_site_depth_and_recovery.csv",index=False)
    c.to_csv(a.out/"candidate_template_depth.csv",index=False)
    cr=[]
    for tid,h in c.groupby("template_id"):
        v=h[h.status.eq("TESTED")]
        cr.append(dict(template_id=int(tid),n_total=len(h),n_tested=len(v),n_no_pair=int(h.status.eq("NO_PAIR").sum()),n_unknown=int(h.status.eq("UNKNOWN").sum()),n_tested_both_expected_snr5=int(v.both_expected_snr5.eq(1).sum()),mean_stationary_correct_pair_pct=100*v.stationary_correct_pair.mean(),mean_moving_correct_pair_pct=100*v.moving_correct_pair.mean(),mean_moving_recovery_pct=100*v.moving_hit.mean()))
    pd.DataFrame(cr).to_csv(a.out/"candidate_template_depth_summary.csv",index=False)

    fig,axs=plt.subplots(1,3,figsize=(15,5.3),layout="constrained")
    for ax in axs:
        raster(ax,grid);finish(ax,grid)
    axs[0].scatter(grid.loc[gdepth,"ra_deg"],grid.loc[gdepth,"dec_deg"],s=3,marker="s",c="#238b65",lw=0,rasterized=True,zorder=2)
    axs[0].scatter(cand.ra_deg,cand.dec_deg,s=20,facecolors="none",edgecolors="black",lw=.5,zorder=4)
    axs[0].set_title(f"(a) Analytical two-epoch SNR >= 5 proxy\n{100*gdepth.sum()/good.sum():.1f}% of full field",fontsize=11)
    j=map_s
    v=j[j.depth_status.eq("TESTED")]
    for ax,col,title in [(axs[1],"both_expected_snr5","(b) Local depth: both epochs"),(axs[2],"correct_pair_recovery","(c) Correct pair recovery")]:
        if col=="both_expected_snr5":
            for val,color in ((0,"#b75b37"),(1,"#238b65")):
                q=v[v[col].eq(val)]
                ax.scatter(q.ra_deg,q.dec_deg,s=29,c=color,edgecolors="white",lw=.35,zorder=3)
        else:
            p=ax.scatter(v.ra_deg,v.dec_deg,c=100*v[col],vmin=0,vmax=100,cmap="viridis",s=32,edgecolors="white",lw=.35,zorder=3)
            fig.colorbar(p,ax=ax,label="Correct pair recovery (%)",shrink=.76)
        for stat,mark in (("NO_PAIR","x"),("UNKNOWN","+")):
            q=j[j.depth_status.eq(stat)]
            ax.scatter(q.ra_deg,q.dec_deg,marker=mark,c="#555555",s=25,zorder=4)
        ax.scatter(cand.ra_deg,cand.dec_deg,s=17,facecolors="none",edgecolors="black",lw=.45,zorder=5)
        ax.set_title(title,fontsize=11)
    axs[1].legend(handles=[Line2D([],[],marker="o",color="#238b65",linestyle="none",label="Both expected SNR >= 5"),Line2D([],[],marker="o",color="#b75b37",linestyle="none",label="At least one below 5"),Line2D([],[],marker="x",color="#555555",linestyle="none",label="No selected pair"),Line2D([],[],marker="+",color="#555555",linestyle="none",label="Unknown")],fontsize=8,loc="lower right")
    fig.suptitle("m444 = 26.2, second/F444W = 0.3 (same band: 1); selected pairs; motion = 50 mas/yr for panel c",fontsize=11)
    save(fig,a.out,"depth_vs_detection_map")

    fig,ax=plt.subplots(figsize=(7.8,4.3),layout="constrained")
    q=area[area.injected_apparent_motion_masyr.eq(50)].reset_index(drop=True)
    x=np.arange(len(q));w=.22
    for i,(col,label,color) in enumerate([("both_expected_snr5","Expected SNR >= 5 in both","#31856b"),("correct_pair_recovery","Correct pair recovery","#4578a2"),("motion_recovery","Motion recovery","#ba8133")]):
        lo=q[col+"_full_field_lower_pct"]; hi=q[col+"_full_field_upper_pct"]
        ax.bar(x+(i-1)*w,lo,w,label=label,color=color)
        ax.errorbar(x+(i-1)*w,lo,yerr=np.vstack([np.zeros(len(lo)),hi-lo]),fmt="none",ecolor="#333333",capsize=2,lw=.9)
    ax.axhline(100*frac,color="#777777",ls="--",label="Geometric overlap")
    ax.set_xticks(x,[f"{m:.1f}, r={r:.1f}" for m,r in zip(q.m444,q.ratio)])
    ax.set_xlabel("F444W magnitude, second-filter flux ratio")
    ax.set_ylabel("Effective fraction of full field (%)")
    ax.set_ylim(0,70);ax.legend(fontsize=8,ncol=2)
    save(fig,a.out,"depth_detection_motion_comparison")

    summary=dict(geometric_full_field_pct=100*frac,stage1_fiducial_proxy_full_field_pct=100*gdepth.sum()/good.sum(),stage1_fiducial_proxy_n_candidates=int(cdepth.sum()),stage1_fiducial_proxy_outside_geometry_grid_points=int((gdepth&~grid.geometric).sum()),stage1_fiducial_proxy_outside_geometry_candidates=int((cdepth&~cand.geometric).sum()),candidate_templates=cr,
       notes=["Stage 1 is an analytical Gaussian/ERR proxy with noise multiplier 1.5; finite motion threshold implies both expected SNRs >=5; it does not impose a particular motion.",
       "Stage 5 depth uses stored empirical/formal matched-filter total-flux noise, converted with each cached patch solid angle; expected SNR, not measured completeness.",
       "Correct pair recovery requires both >=5 detections, unambiguous association and truth match, but not a significant motion. It is not pure per-band detection: separate detection flags before association were not stored.",
       "All area estimates use 200 held-out sites sampled inside geometric overlap; no-pair is zero for selected strategy, unknown contributes [0,1]. Bounds are missing-site bounds, not confidence intervals.",
       "Stage-5 recovery values are raw conditional diagnostics before motion QA screening. No extrapolation to other motions/colors or interpolation between sites.",
       "Candidate templates are F444W/F356W only, not original F410M astrometry of 387132. Depth does not establish actual candidate detection or intrinsic motion."])
    (a.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(area.to_string(index=False))
    print(pd.DataFrame(cr).to_string(index=False))
    print(json.dumps(summary,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--stage5",type=Path,default=ROOT/"Dave125_PM_stage5/grid_screened")
    p.add_argument("--templates",type=Path,default=ROOT/"Dave125_PM_candidate_completeness")
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
