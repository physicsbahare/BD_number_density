"""Dave125 individual-candidate evidence table, read-only.
Use each source's frozen catalog flux, cached local depth and real-source
astrometry. No new FITS, injection, model fitting or automatic selection.
"""
import argparse, json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path("/mnt/E_202/JWST")
MU,FLOOR,A=.16607161045074453,.00693577857417356,.0010111293155836579
BANDS=("F356W","F410M")
def need(ok,msg):
    if not ok: raise ValueError(msg)
def roster(d,ref):
    need(len(d)==125 and d.candidate_id.is_unique and set(d.candidate_id)==set(ref.candidate_id),"Wrong original Dave125 roster")
    if {"ra_deg","dec_deg"}<=set(d):
        z=d.merge(ref[["candidate_id","ra_deg","dec_deg"]],on="candidate_id",suffixes=("","_ref"),validate="one_to_one")
        for c in ("ra_deg","dec_deg"):
            need(np.isfinite(z[c]).all() and np.max(abs(z[c]-z[c+"_ref"]))<1e-6,"Coordinate mismatch "+c)
def flag(x):
    y=x.astype(str).str.lower().map({"true":True,"false":False,"1":True,"0":False,"1.0":True,"0.0":False})
    need(y.notna().all(),"Invalid boolean "+str(x.name))
    return y.astype(bool)
def depth(e):
    e=pd.to_numeric(e,errors="coerce")
    return 23.9-2.5*np.log10((5*e).where(e.gt(0)))
def read_optional(p):
    return pd.read_csv(p) if p is not None and p.is_file() else None
def attach_crossmatch(d,p):
    c=read_optional(p)
    if c is None:return d,False
    c=c.rename(columns={"Taiwan_ID":"candidate_id","RA_deg":"ra_deg","Dec_deg":"dec_deg","RA":"ra_deg","Dec":"dec_deg"})
    roster(c,d)
    c["COSMOS2025_ID"]=pd.to_numeric(c.COSMOS2025_ID,errors="coerce").astype("Int64")
    sep=pd.to_numeric(c.match_sep_arcsec,errors="coerce")
    ok=c.COSMOS2025_ID.gt(0)&sep.between(0,.3)
    c["COSMOS2025_ID"]=c.COSMOS2025_ID.where(ok)
    c["match_sep_arcsec"]=sep.where(ok)
    need(c.COSMOS2025_ID.notna().sum()==17,"Unexpected prior crossmatch count")
    return d.merge(c[["candidate_id","COSMOS2025_ID","match_sep_arcsec"]],on="candidate_id",validate="one_to_one"),True
def main(a):
    f=pd.read_csv(Path(__file__).parent/"results/v13_epoch_candidate_photometry_fixture_20261031.csv")
    ref=pd.read_csv(Path(__file__).parent/"dave125_positions.csv")
    roster(f,ref)
    need(np.allclose(f.mag_F444W,31.4-2.5*np.log10(f.f_F444W),atol=1e-6,rtol=0),"Catalog flux unit check failed")
    d=f[["candidate_id","ra_deg","dec_deg","mag_F444W"]].copy()
    for b in ("F444W","F115W","F150W","F277W"):
        d[b+"_catalog_flux_ujy"]=f["f_"+b]/1000
        d[b+"_catalog_error_ujy"]=f["new_e_"+b]/1000
    p=pd.read_csv(a.phase1/"candidate_sensitivity.csv")
    roster(p,ref)
    p["geometric"]=flag(p.geometric)
    need(p.geometric.sum()==62,"Geometric roster changed")
    d=d.merge(p[["candidate_id","geometric","wht"]],on="candidate_id",validate="one_to_one")
    m=pd.read_csv(a.morphology)
    roster(m,ref)
    mag=pd.to_numeric(m.MAG_AUTO,errors="coerce");fw=pd.to_numeric(m.FWHM_arcsec,errors="coerce")
    z=(fw-MU)/np.sqrt(FLOOR**2+A**2*10**(.8*(mag-25)))
    valid=m.match_status.eq("unique")&mag.between(18,27.5,inclusive="left")&np.isfinite(fw)&fw.gt(0)
    m["stellar_locus"]=np.where(m.match_status.eq("unique"),"UNASSESSED","UNMATCHED")
    m.loc[valid,"stellar_locus"]=np.select([z[valid]<-3,z[valid]>3],["BELOW","ABOVE"],default="WITHIN")
    m["PSF_residual"]=pd.to_numeric(m.rms_residual_over_local_mad,errors="coerce")
    m["priority_7"]=m.stellar_locus.eq("WITHIN")&m.PSF_residual.le(1.5)
    need(m.stellar_locus.value_counts().to_dict()=={"BELOW":76,"WITHIN":20,"ABOVE":26,"UNMATCHED":3},"Morphology counts changed")
    need(set(m.loc[m.priority_7,"candidate_id"])=={1038406,387132,423357,1651050,711005,268944,920430},"Priority group changed")
    d=d.merge(m[["candidate_id","FWHM_arcsec","stellar_locus","PSF_residual","priority_7"]],on="candidate_id",validate="one_to_one")
    d,has_cross=attach_crossmatch(d,a.crossmatch)
    if not has_cross:
        d["COSMOS2025_ID"]=pd.Series(pd.NA,index=d.index,dtype="Int64")
        d["match_sep_arcsec"]=np.nan
    # Two fixed templates have identical image pairs and local flux noise.
    t=pd.read_csv(a.templates/"candidate_completeness.csv")
    need(len(t)==250 and set(t.template_id)=={387132,1651050},"Wrong template input")
    t1=t[t.template_id.eq(387132)].copy();t2=t[t.template_id.eq(1651050)].copy()
    roster(t1,ref);roster(t2,ref)
    t1=t1.sort_values("candidate_id");t2=t2.sort_values("candidate_id")
    need(t1.status.tolist()==t2.status.tolist(),"Template status mismatch")
    need(t1.status.value_counts().to_dict()=={"NO_PAIR":63,"TESTED":59,"UNKNOWN":3},"Template status counts changed")
    audit=pd.read_csv(a.templates/"site_run_audit.csv")
    audit=audit[audit.kind.eq("candidate")&audit.status.eq("TESTED")].copy()
    need(len(audit)==59 and audit.site.is_unique,"Wrong candidate noise metadata")
    q=t1.merge(audit[["site","noise_ref_total_ujy","noise_second_total_ujy"]],on="site",how="left",validate="one_to_one",suffixes=("","_audit"))
    k=q.status.eq("TESTED")
    need(q.loc[k,"band_second"].eq("F356W").all(),"Unexpected second band")
    need(np.allclose(q.loc[k,"noise_second_total_ujy"],q.loc[k,"noise_second_total_ujy_audit"]),"Noise metadata mismatch")
    h=q[["candidate_id","status","baseline_year","n_controls","noise_ref_total_ujy","noise_second_total_ujy"]].rename(columns={"status":"F356W_pair_status","baseline_year":"F356W_baseline_year","n_controls":"F356W_registration_controls","noise_ref_total_ujy":"F444W_local_noise_ujy","noise_second_total_ujy":"F356W_local_noise_ujy"})
    d=d.merge(h,on="candidate_id",validate="one_to_one")
    for b in ("F444W","F356W"):
        d[b+"_local_5sigma_ujy"]=5*d[b+"_local_noise_ujy"]
        d[b+"_local_5sigma_AB"]=depth(d[b+"_local_noise_ujy"])
    d["F444W_expected_snr_catalog_flux"]=d.F444W_catalog_flux_ujy/d.F444W_local_noise_ujy
    d["F356W_min_ratio_for_expected_snr5"]=d.F356W_local_5sigma_ujy/d.F444W_catalog_flux_ujy
    for r in (.1,.3,1.):
        d["F356W_expected_snr_if_ratio_"+str(r)]=r*d.F444W_catalog_flux_ujy/d.F356W_local_noise_ujy
    # No independent second-filter flux in these tables for unmatched objects.
    # Actual source fit and forced stationary photometry are kept separate.
    real=pd.read_csv(a.real/"real_candidate_astrometry.csv")
    need(not real.duplicated(["candidate_id","band_second"]).any(),"Duplicate real-source band records")
    need(set(real.candidate_id)<=set(ref.candidate_id),"Wrong actual-source roster")
    g=real[real.band_second.eq("F356W")].copy()
    roster(g,ref)
    need(g.outcome.eq("NOMINAL_PM_LEAD").sum()==2 and g.outcome.eq("MATCHED_BELOW_NOMINAL_THRESHOLD").sum()==4,"Actual F356W outcomes changed; inspect before reporting")
    fields=["outcome","reason","baseline_year","ref_snr","second_snr","ref_flux_ujy","second_flux_ujy","forced_second_stationary_flux_ujy","forced_second_stationary_error_ujy","stationary_5sigma_sensitivity_ujy","mu_east","mu_north","sigma_east","sigma_north","mu_total","q"]
    for b in BANDS:
        h=real[real.band_second.eq(b)].copy()
        # Only measured associations receive a nominal Gaussian bound. With
        # unknown covariance, Bonferroni marginal rectangle gives >=95%
        # under Gaussian marginal errors; this is NOT a calibrated PM limit.
        ok=h.outcome.eq("MATCHED_BELOW_NOMINAL_THRESHOLD")
        for c in ("mu_east","mu_north","sigma_east","sigma_north"):
            ok &= np.isfinite(h[c])
        ok &= h.sigma_east.gt(0)&h.sigma_north.gt(0)
        h["nominal_apparent_mu95_upper_masyr"]=np.nan
        h.loc[ok,"nominal_apparent_mu95_upper_masyr"]=np.hypot(abs(h.loc[ok,"mu_east"])+2.2414027276*h.loc[ok,"sigma_east"],abs(h.loc[ok,"mu_north"])+2.2414027276*h.loc[ok,"sigma_north"])
        cols=fields+["nominal_apparent_mu95_upper_masyr"]
        d=d.merge(h[["candidate_id"]+cols].rename(columns={c:b+"_actual_"+c for c in cols}),on="candidate_id",how="left",validate="one_to_one")
    fc=read_optional(a.real/"f410m_candidate_coverage.csv")
    if fc is not None:
        roster(fc,ref)
        d=d.merge(fc[["candidate_id","f410m_geometry","f410m_pixel_pair"]],on="candidate_id",validate="one_to_one")
    # Original CAL results are separate from the selected i2d audit.
    for c in ("original_CAL_second_filter","original_CAL_baseline_year","original_CAL_mu_east_masyr","original_CAL_mu_north_masyr","original_CAL_sigma_east_masyr","original_CAL_sigma_north_masyr","original_CAL_nominal_score"):
        d[c]=np.nan if c!="original_CAL_second_filter" else ""
    for cid,b,dt,e,n,se,sn,q in [(387132,"F410M",1.992,-22.9,2.4,4.1,5.8,5.58),(1651050,"F356W",1.362,-55.2,16.4,11.5,10.,5.06)]:
        d.loc[d.candidate_id.eq(cid),["original_CAL_second_filter","original_CAL_baseline_year","original_CAL_mu_east_masyr","original_CAL_mu_north_masyr","original_CAL_sigma_east_masyr","original_CAL_sigma_north_masyr","original_CAL_nominal_score"]]=[b,dt,e,n,se,sn,q]
    d["reported_motion_status"]=np.select([d.candidate_id.isin([387132,1651050]),d.candidate_id.eq(423357)],["ORIGINAL_CAL_CANDIDATE","I2D_LEAD_CAL_UNVERIFIED"],default="NOT_REPORTED")
    d["F356W_independent_flux_status"]="NOT_AVAILABLE_IN_VERIFIED_INPUTS"
    d["F410M_independent_flux_status"]="NOT_AVAILABLE_IN_VERIFIED_INPUTS"
    # Actual-source forced stationary photometry is not an upper limit for a moving object.
    need(len(d)==125 and d.candidate_id.is_unique,"Output roster failure")
    front=["candidate_id","COSMOS2025_ID","match_sep_arcsec","ra_deg","dec_deg","mag_F444W","F444W_catalog_flux_ujy","F444W_catalog_error_ujy","stellar_locus","FWHM_arcsec","PSF_residual","priority_7","geometric","F356W_pair_status","F444W_local_5sigma_AB","F356W_local_5sigma_AB","F444W_expected_snr_catalog_flux","F356W_min_ratio_for_expected_snr5","F356W_actual_outcome","F410M_actual_outcome","reported_motion_status"]
    d=d[front+[c for c in d if c not in front]].sort_values("candidate_id")
    a.out.mkdir(parents=True,exist_ok=False)
    d.to_csv(a.out/"Dave125_individual_candidate_evidence.csv",index=False)
    d[d.priority_7].to_csv(a.out/"priority_7_individual_evidence.csv",index=False)
    # All candidates, including unknown and no pair, remain in denominator.
    rows=[]
    for name,v in [("All 125",d),("Within locus",d[d.stellar_locus.eq("WITHIN")]),("Priority seven",d[d.priority_7])]:
        tested=v.F356W_pair_status.eq("TESTED")
        r=dict(group=name,n_total=len(v),n_geometric=int(v.geometric.sum()),n_registered=int(tested.sum()),n_no_pair=int(v.F356W_pair_status.eq("NO_PAIR").sum()),n_unknown=int(v.F356W_pair_status.eq("UNKNOWN").sum()),n_expected_F444W_snr5=int(v.F444W_expected_snr_catalog_flux.ge(5).sum()))
        for ratio in (.1,.3,1.):
            r["n_both_expected_snr5_ratio_"+str(ratio)]=int((v.F444W_expected_snr_catalog_flux.ge(5)&v["F356W_expected_snr_if_ratio_"+str(ratio)].ge(5)).sum())
        for status,n in v.F356W_actual_outcome.value_counts(dropna=False).items():r["actual_"+str(status)]=int(n)
        rows.append(r)
    summary=pd.DataFrame(rows)
    summary.to_csv(a.out/"individual_candidate_counts.csv",index=False)
    notes={"n_candidates":125,"crossmatch_loaded":has_cross,"actual_astrometry_source":str(a.real/"real_candidate_astrometry.csv"),"original_CAL_values":"Rounded manuscript handoff, separate from selected i2d measurements; not a new CAL fit.","local_depth":"Matched-filter noise from cached F444W/F356W pairs; catalog flux assumes a point source with same flux in individual image as deep mosaic.","second_band":"Expected SNR is conditional on indicated flux ratios using actual F444W flux, not measured F356W flux. Actual matched flux and stationary-position forced flux are separate diagnostics, not independently validated SED photometry.","upper_bound":"Nominal 95% conservative Gaussian marginal rectangle (Bonferroni), apparent motion only, for successfully matched below-threshold sources; not empirically calibrated or ready for manuscript use without review.","missing":"Empty means not measured/available in source, never zero. An absent F410M audit row is not a nondetection. Unknown registration is not no coverage.","selection":"No source excluded. No unconditional per-source proper-motion probability inferred."}
    (a.out/"summary.json").write_text(json.dumps(notes,indent=2)+"\n")
    print(summary.fillna(0).to_string(index=False))
    print("Crossmatch loaded:",has_cross)
    print("Saved:",a.out)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--templates",type=Path,default=ROOT/"Dave125_PM_candidate_completeness")
    p.add_argument("--real",type=Path,default=ROOT/"Dave125_PM_real_followup")
    p.add_argument("--morphology",type=Path,default=Path.home()/"Dave125_morphology_audit_v2/dave125_combined_review_NO_CUT.csv")
    p.add_argument("--crossmatch",type=Path,default=Path.home()/"Dave125_morphology_final.csv")
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
