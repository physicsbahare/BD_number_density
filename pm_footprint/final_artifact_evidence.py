"""Final Dave morphology evidence: frozen independent stellar controls and
all individually dated F444W observation mosaics in the frozen archive inventory.

No automatic deletion, no use of candidate labels to fit thresholds. Missing
local images and unavailable CAL products are explicit unknowns. Products
within an overlapping time interval are never counted as independent epochs.
Existing Stage-2 caches and previous morphology results are read-only.
"""
import argparse, json, hashlib, traceback
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from shapely import contains_xy
from . import dave125_morphology_audit as m
from . import empirical_pm_recovery as s2
from . import refine_pm_recovery as s3
from . import audit_red_pm_recovery as s4
from . import local_pm_sensitivity as p1
from .real_candidate_f410m_followup import signed_flux

ROOT=p1.ROOT
CONTROL=Path.home()/"projects/Brown_Dwarf_Search/data/stellar_locus/results_v1/controls_primary.csv"
EDGES=np.array([18.,22.,24.,25.,26.,27.,27.5])
MU=.16607161045074453
FLOOR=.00693577857417356
A=.0010111293155836579
def say(x):print(x,flush=True)
def write(df,p):df.to_csv(p,index=False)
def locus(d):
    z=d.copy();mag=pd.to_numeric(z.MAG_AUTO,errors="coerce")
    f=pd.to_numeric(z.FWHM_arcsec,errors="coerce")
    sig=np.sqrt(FLOOR**2+A**2*10**(.8*(mag-25)))
    z["stellar_locus_z"]=(f-MU)/sig
    z["locus_status"]="UNASSESSED"
    ok=z.match_status.eq("unique")&mag.between(18,27.5,inclusive="left")&np.isfinite(f)&(f>0)
    z.loc[ok,"locus_status"]=np.select([z.loc[ok,"stellar_locus_z"]< -3,z.loc[ok,"stellar_locus_z"]>3],["BELOW","ABOVE"],default="WITHIN")
    return z
def controls(a,d,out):
    manifest=json.loads((a.controls.parent/"freeze_manifest.json").read_text())
    if m.sha(a.controls)!=manifest["controls_sha256"] or manifest["n_primary_valid"]!=656:
        raise ValueError("Frozen stellar controls identity mismatch")
    if m.sha(a.sidecar)!=manifest["field_sha256"] or manifest["field_sha256"]!=m.EXPECTED_SHA:
        raise ValueError("Frozen full-field morphology identity mismatch")
    c=pd.read_csv(a.controls)
    c=c[c.fit_primary.astype(str).str.lower().isin(["true","1","1.0"])].copy()
    c["v13_id"]=pd.to_numeric(c.v13_id,errors="raise").astype(int)
    if c.v13_id.duplicated().any():raise ValueError("Duplicate stellar controls")
    ids=set(c.v13_id)-set(d.candidate_id)
    header=pd.read_csv(a.sidecar,nrows=0).columns
    key=next(x for x in header if x.lower() in ("v13_id","id","candidate_id"))
    cols=[key,"v13_ra_deg","v13_dec_deg","match_status","MAG_AUTO","FWHM_arcsec"]
    parts=[]
    for x in pd.read_csv(a.sidecar,usecols=cols,chunksize=100000):
        parts.append(x[x[key].isin(ids)])
    c=pd.concat(parts,ignore_index=True).rename(columns={key:"candidate_id"})
    if c.candidate_id.duplicated().any():raise ValueError("Duplicate matched control")
    c=c[c.match_status.eq("unique")&c.MAG_AUTO.between(18,27.5,inclusive="left")&
        np.isfinite(c.FWHM_arcsec)&(c.FWHM_arcsec>0)].copy()
    # Avoid overlap with candidate cutouts; no rejection based on residual.
    sep=np.hypot((c.v13_ra_deg.to_numpy()[:,None]-d.ra_deg.to_numpy())*np.cos(np.deg2rad(d.dec_deg.to_numpy())),
                 c.v13_dec_deg.to_numpy()[:,None]-d.dec_deg.to_numpy())*3600
    c=c[sep.min(axis=1)>5].copy()
    sci=m.unique_file(a.root/"Zhenkai","F444W_psf_matched_F444W_SCI_v13_bkgsub.fits")
    wht=m.unique_file(a.root/"Zhenkai","F444W_psf_matched_F444W_WHT_v13.fits")
    psf=a.root/"Zhenkai/F444W_catalog_update/psf_F444W_003.fits"
    crop,pi=m.load_psf(psf);records=[]
    yy,xx=np.indices((61,61))
    with fits.open(sci,memmap=True,lazy_load_hdus=True) as hs,fits.open(wht,memmap=True,lazy_load_hdus=True) as hw:
        h=m.image_hdu(hs);wh=m.image_hdu(hw);w=WCS(h.header).celestial;ww=WCS(wh.header).celestial
        for r in c.itertuples(index=False):
            rec=dict(candidate_id=int(r.candidate_id),mag_auto=r.MAG_AUTO)
            try:
                im,dx,dy=m.stamp(h,w,r.v13_ra_deg,r.v13_dec_deg)
                wt,al=m.aligned_weight(h,w,wh,ww,r.v13_ra_deg,r.v13_dec_deg)
                im=np.where(np.isfinite(wt)&(wt>0),im,np.nan)
                st,p=m.fit_one(im,crop,dx,dy);rec.update(st)
                if p is not None:
                    obs,mod,res=p;rr=np.hypot(xx-(30+dx),yy-(30+dy))
                    core=(rr<=4)&np.isfinite(im);region=(rr<=13)&np.isfinite(im)
                    pk=np.unravel_index(np.nanargmax(np.where(core,im,np.nan)),im.shape)
                    sp=np.zeros(im.shape);sp[pk]=1.
                    X=np.c_[sp[region],np.ones(region.sum())]
                    co=np.linalg.lstsq(X,im[region],rcond=None)[0]
                    rsp=float(np.sum((im[region]-X@co)**2));rps=float(np.sum(res[region]**2))
                    rec.update(spike_beats_psf=bool(rsp<rps),rss_spike_over_psf=rsp/rps if rps>0 else np.nan)
            except Exception as exc:rec.update(status="UNKNOWN",reason=repr(exc))
            records.append(rec)
            if len(records)%20==0:say(f"REFERENCE STAR FITS {len(records)}/{len(c)}")
    t=pd.DataFrame(records);write(t,out/"stellar_control_fits.csv")
    # Matched magnitude bins. Retain failed controls in denominators.
    d=d.copy();d["residual_reference_status"]="UNASSESSED"
    bins=[]
    for lo,hi in zip(EDGES[:-1],EDGES[1:]):
        q=t[t.mag_auto.ge(lo)&t.mag_auto.lt(hi)]
        v=q[q.status.eq("ok")&q.fit_optimizer_success.eq(True)&np.isfinite(q.rms_residual_over_local_mad)]
        rec=dict(mag_lo=lo,mag_hi=hi,n_all=len(q),n_valid=len(v))
        mask=d.MAG_AUTO.ge(lo)&d.MAG_AUTO.lt(hi)&d.match_status.eq("unique")&d.status.eq("ok")&d.fit_optimizer_success.eq(True)
        if len(v)>=20:
            p95=float(v.rms_residual_over_local_mad.quantile(.95))
            p99=float(v.rms_residual_over_local_mad.quantile(.99))
            rec.update(residual_p95=p95,residual_p99=p99,spike_preferred_fraction=float(v.spike_beats_psf.eq(True).mean()))
            d.loc[mask,"residual_reference_status"]=np.where(d.loc[mask,"rms_residual_over_local_mad"]>p95,"ABOVE_EMPIRICAL_P95","WITHIN_EMPIRICAL_P95")
            d.loc[mask,"stellar_residual_p95"]=p95
            d.loc[mask,"stellar_residual_p99"]=p99
        bins.append(rec)
    write(pd.DataFrame(bins),out/"stellar_residual_reference.csv")
    return d

def observations(a,d,out):
    # All observation-level (o*, not combined c*) F444W mosaics, regardless
    # of whether a second epoch exists. Do not choose by measured signal.
    raw=pd.read_csv(p1.HERE/"results/mast_observations.csv")
    raw=raw[(raw.obs_collection=="JWST")&(raw.instrument_name=="NIRCAM/IMAGE")&
            (raw.intentType=="science")&(raw.dataRights=="PUBLIC")&
            (raw.dataproduct_type=="image")&(raw.filters=="F444W")].drop_duplicates("obs_id")
    _,sites,work=s3.load_stage2(a.phase2,a.phase1)
    lookup=sites[sites.kind=="candidate"].set_index("candidate_id").site.to_dict()
    x,y=p1.lambert(d.ra_deg.to_numpy(),d.dec_deg.to_numpy())
    ng=max(lookup.values())+1;ra=np.full(ng,np.nan);dec=ra.copy()
    for row in d.itertuples(index=False):
        ra[int(lookup[row.candidate_id])]=row.ra_deg;dec[int(lookup[row.candidate_id])]=row.dec_deg
    patch=out/"patch_cache";patch.mkdir(exist_ok=True)
    dl=out/"downloads";dl.mkdir(exist_ok=True)
    idx=p1.local_index(a.root,dl)
    plan=[]
    for r in raw.itertuples(index=False):
        name=str(r.obs_id).lower()
        if not p1.MOSAIC.fullmatch(name) or "-o" not in name:continue
        if not np.isfinite(r.t_min+r.t_max) or not 0<=r.t_max-r.t_min<=30:continue
        sel=contains_xy(p1.polygon_region(r.s_region),x,y)
        for cid in d.loc[sel,"candidate_id"]:
            plan.append(dict(candidate_id=int(cid),site=int(lookup[cid]),obs_id=name,filename=name+"_i2d.fits",band="F444W",program=str(r.proposal_id).removesuffix(".0").lstrip("0"),t0=float(r.t_min),t1=float(r.t_max)))
    pp=pd.DataFrame(plan);write(pp,out/"f444w_product_plan.csv")
    if pp.empty:raise ValueError("No F444W observations in frozen inventory")
    outrows=[];catalog=d.set_index("candidate_id");profile=s3.Profile("F444W","ee")
    for name,g in pp.groupby("filename"):
        row=g.iloc[0].to_dict()
        missing=[]
        for r in g.itertuples(index=False):
            f=str(r.site)+"_"+r.obs_id+".npz"
            if not (work/"patches"/f).exists() and not (patch/f).exists():missing.append(r.site)
        why=""
        if missing:
            try:
                if name not in idx:raise FileNotFoundError("Product not local (no bulk downloads)")
                s2.cutouts(idx[name],row,missing,ra,dec,patch)
            except Exception as exc:why=repr(exc)
        for r in g.itertuples(index=False):
            rec=r._asdict();f=str(r.site)+"_"+r.obs_id+".npz"
            try:
                source=next((p for p in (work/"patches"/f,patch/f) if p.exists()),None)
                if source is None:raise FileNotFoundError(why or "No valid cutout")
                p=s2.Patch(source);F=s4.ConsistentFrame(p,profile)
                f1,e1=signed_flux(F,np.zeros(2));cat=float(catalog.loc[r.candidate_id,"f_F444W"])/1000
                if not np.isfinite([f1,e1]).all() or e1<=0:raise ValueError("Invalid forced photometry")
                peaks=F.candidates(np.zeros(2),.35)
                rec.update(status="MEASURED",catalog_flux_ujy=cat,forced_flux_ujy=f1,error_ujy=e1,
                           forced_snr=f1/e1,expected_point_snr=cat/e1,n_peaks=len(peaks),
                           max_peak_snr=max([z[1] for z in peaks],default=np.nan),
                           max_peak_flux_ratio=max([z[2]/cat for z in peaks],default=np.nan),
                           flux_fraction=f1/cat,
                           # This is a strong discrepancy diagnostic, NOT a
                           # validated artifact probability or a motion search.
                           strong_discrepancy=bool(cat/e1>=10 and f1+3*e1<.5*cat and not any(z[2]>=.5*cat for z in peaks)))
                if peaks:
                    z=min(peaks,key=lambda v:np.linalg.norm(v[0]))
                    rec.update(nearest_peak_offset_arcsec=float(np.linalg.norm(z[0])),nearest_peak_flux_ujy=z[2])
            except Exception as exc:rec.update(status="UNKNOWN",reason=repr(exc))
            outrows.append(rec)
        say(f"F444W {name}: {len(g)} candidate locations")
        write(pd.DataFrame(outrows),out/"independent_f444w_products.csv")
    t=pd.DataFrame(outrows)
    rows=[]
    for r in d.itertuples(index=False):
        g=t[t.candidate_id==r.candidate_id].sort_values("t0")
        q=g[g.status.eq("MEASURED")]
        # Overlapping time spans and adjacent observations within one day
        # are conservatively grouped; no claim of independent photons.
        epochs=[]
        for v in q.itertuples(index=False):
            if not epochs or v.t0>epochs[-1]["end"]+1:
                epochs.append(dict(end=v.t1,good=[],bad=[]))
            ep=epochs[-1];ep["end"]=max(ep["end"],v.t1)
            ep["good"].append(bool(v.n_peaks==1 and v.max_peak_flux_ratio>=.5))
            ep["bad"].append(bool(v.strong_discrepancy))
        rows.append(dict(candidate_id=r.candidate_id,n_planned=len(g),n_measured=len(q),
             n_unknown=len(g)-len(q),n_epoch_groups=len(epochs),
             n_groups_with_comparable_peak=sum(any(e["good"]) for e in epochs),
             n_groups_all_strong_discrepancy=sum(all(e["bad"]) for e in epochs)))
    return d.merge(pd.DataFrame(rows),on="candidate_id",validate="one_to_one")

def main(a):
    a.out.mkdir(parents=True,exist_ok=True)
    d=pd.read_csv(a.morphology/"dave125_combined_review_NO_CUT.csv")
    if len(d)!=125 or d.candidate_id.nunique()!=125:raise ValueError("Wrong original sample")
    d=locus(d);write(d,a.out/"locus_audit.csv")
    status={}
    try:
        d=controls(a,d,a.out);status["stellar_reference"]="COMPLETE"
    except Exception:
        status["stellar_reference"]="UNKNOWN";(a.out/"stellar_reference_error.txt").write_text(traceback.format_exc())
    write(d,a.out/"morphology_evidence.csv")
    try:
        d=observations(a,d,a.out);status["f444w_products"]="COMPLETE_LOCAL_INVENTORY"
    except Exception:
        status["f444w_products"]="UNKNOWN";(a.out/"f444w_products_error.txt").write_text(traceback.format_exc())
    write(d,a.out/"candidate_evidence_NO_CUT.csv")
    (a.out/"summary.json").write_text(json.dumps(dict(status=status,n_original=len(d),locus_counts=d.locus_status.value_counts().to_dict(),
         notes=["Residual 95th percentile is a descriptive reference threshold; no artifact classification.",
                "No local image is treated as a nondetection. Same-epoch mosaics may share exposures.",
                "Point-source sensitivity based on approximate EE PSF; comparisons are not flux-calibrated injection completeness.",
                "Strong discrepancy prompts independent CAL/DQ and visual review; no candidate deletion."]),indent=2))
    say("ARTIFACT EVIDENCE AUDIT FINISHED; inspect stage statuses")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--morphology",type=Path,default=Path.home()/"Dave125_morphology_audit_v2")
    p.add_argument("--controls",type=Path,default=CONTROL)
    p.add_argument("--sidecar",type=Path,default=m.SIDE)
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
