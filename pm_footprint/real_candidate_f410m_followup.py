"""Follow-up: actual source audit plus F410M template recovery.

Run actual, uninjected catalog sources on all 59 cached F356W pairs, and any
additional pixel-covered F410M pairs. Record actual detections and signed
forced photometry separately from artificial-source completeness.
F410M coverage is selected before inspecting motion, using the frozen Stage-1
noise/baseline ranking. Independent grid sites calibrate the F410M statistic.
One i2d pair per band; flags are leads for CAL/visit validation, not new movers.
Existing stage 1-5 files are never modified.
"""
import argparse, json, hashlib, traceback
from pathlib import Path
import numpy as np
import pandas as pd
from . import empirical_pm_recovery as s2
from . import refine_pm_recovery as s3
from . import audit_red_pm_recovery as s4
from . import candidate_template_completeness as ct
from . import local_pm_sensitivity as p1
from .resume_empirical_pm import obtain_resumable

ROOT=s2.ROOT
MAG,MU,RATIO=26.198,23.,.920
GEOM_IDS={382195,383151,387132,513217,575105,575106,711005}
def say(s):print(s,flush=True)

def signed_flux(frame,sky):
    """Fixed-centroid weighted total flux + local constant background.
    Correlated-noise floor matches the Stage-5 estimator. No detection
    threshold and negative flux allowed. Not an optimized search or total
    nondetection limit for arbitrary unknown motion.
    """
    p=frame.p;x,y=p.xy(sky);r=frame.rad
    xc,yc=int(round(x)),int(round(y))
    x0,x1=xc-r,xc+r+1;y0,y1=yc-r,yc+r+1
    if min(x0,y0)<0 or x1>p.clean.shape[1] or y1>p.clean.shape[0]:
        return np.nan,np.nan
    good=p.valid[y0:y1,x0:x1]
    if good.mean()<.9:return np.nan,np.nan
    yy,xx=np.mgrid[y0:y1,x0:x1]
    P=frame.profile.pixels(xx[good],yy[good],x,y,p.pix)
    e=p.err[y0:y1,x0:x1][good];z=p.clean[y0:y1,x0:x1][good]
    X=np.c_[P,np.ones(len(P))]
    fit,_,rank,_=np.linalg.lstsq(X/e[:,None],z/e,rcond=None)
    if rank<2:return np.nan,np.nan
    sig=max(frame.noise,np.sqrt(s4.weighted_variance(P,e))*frame.inflation)
    return float(fit[0]*p.sr*1e12),float(sig*p.sr*1e12)

def inspect(A,B,shift,C,mag,scales):
    # Identical blind association policy to the injection experiments.
    # Extra peak and forced-flux diagnostics are not extra detections.
    dt=float((B.p.mjd-A.p.mjd)/365.25)
    if abs(dt)<.95:raise ValueError("Short pair")
    anchor=np.zeros(2)
    radius=.10+100.*abs(dt)/1000.
    fcat=10**((23.9-mag)/2.5)
    first=A.candidates(anchor,max(.12,2*A.p.pix))
    ref=first[0][0] if len(first)==1 else anchor
    late=B.candidates(ref+shift,radius)
    f1,e1=signed_flux(A,anchor);f2,e2=signed_flux(B,ref+shift)
    result,reason=s3.associate(A,B,shift,anchor,None,None,radius,(.005,4.))
    v=dict(baseline_year=dt,catalog_mag444=mag,catalog_flux444_ujy=fcat,
        n_ref_peaks=len(first),n_second_peaks=len(late),
        max_second_peak_snr=max([x[1] for x in late],default=np.nan),
        forced_ref_flux_ujy=f1,forced_ref_error_ujy=e1,
        forced_second_stationary_flux_ujy=f2,forced_second_stationary_error_ujy=e2,
        forced_second_stationary_snr=f2/e2 if e2>0 else np.nan,
        stationary_5sigma_sensitivity_ujy=5*e2,
        stationary_5sigma_ratio=5*e2/fcat,
        search_radius_arcsec=radius,reason=reason,nominal_motion_flag=False,
        q=np.nan)
    peaks=[]
    for k,(xy,snr,flux) in enumerate(late):
        d=xy-ref-shift
        peaks.append(dict(peak_index=k,east_mas=float(1000*d[0]),north_mas=float(1000*d[1]),
            flux_ujy=flux,snr=snr,ratio_to_catalog444=flux/fcat))
    if result is None:
        v["outcome"]=reason
        return v,peaks
    x,y=result;d=y[0]-x[0]-shift
    cov=C+np.eye(2)*((.6*A.profile.fwhm/x[1])**2+(.6*B.profile.fwhm/y[1])**2)
    q=float(np.sqrt(max(0,d@np.linalg.inv(cov)@d)))
    rate=d*1000/dt;errs=np.sqrt(np.diag(cov))*1000/abs(dt)
    v.update(ref_snr=x[1],second_snr=y[1],ref_flux_ujy=x[2],second_flux_ujy=y[2],
        ratio_fit=y[2]/x[2],q=q,mu_east=rate[0],mu_north=rate[1],mu_total=float(np.linalg.norm(rate)),
        sigma_east=errs[0],sigma_north=errs[1],nominal_motion_flag=bool(q>=5),
        outcome="NOMINAL_PM_LEAD" if q>=5 else "MATCHED_BELOW_NOMINAL_THRESHOLD")
    # No universal calibration is inferred from one template: record
    # sensitivity to both prior template scales without assigning significance.
    for tid,scale in scales.items():
        v["passes_template_"+str(tid)+"_score"]=bool(q>=5*scale)
    return v,peaks

def make_frames(p,b):
    shift,res,C=s2.registration(p,b)
    A=s4.ConsistentFrame(p,s3.Profile(p.band,"ee"))
    B=s4.ConsistentFrame(b,s3.Profile(b.band,"ee"))
    return A,B,shift,res,C

def audit_real(row,p,b,mag,scales,real,peaks):
    A,B,shift,res,C=make_frames(p,b)
    result,pp=inspect(A,B,shift,C,mag,scales)
    key=dict(candidate_id=int(row.candidate_id),site=int(row.site),band_second=b.band)
    real.append(dict(**key,**result,n_controls=len(res),
                     control_sigma_e_mas=float(np.sqrt(C[0,0])*1000),
                     control_sigma_n_mas=float(np.sqrt(C[1,1])*1000)))
    peaks.extend(dict(**key,**v) for v in pp)
    return A,B,shift,res,C

def save_real(out,real,peaks):
    pd.DataFrame(real).to_csv(out/"real_candidate_astrometry.csv",index=False)
    pd.DataFrame(peaks).to_csv(out/"real_second_epoch_peaks.csv",index=False)

def null_and_motion(q,frames,n,train):
    A,B,shift,res,C=frames
    t=[]
    for rep in range(n):
        for mu in ([0.] if train else [0.,MU]):
            rng=np.random.default_rng(np.random.SeedSequence([20261207,q,rep]))
            r=s3.trial(A,B,shift,res,C,MAG,RATIO,mu,rng,100.,(.005,4.))
            t.append(dict(site=q,kind="area_train" if train else "candidate",mu=mu,repeat=rep,**r))
    return pd.DataFrame(t)

def ensure_patch(q,i,rows,ra,dec,work,cache,downloads,local,download):
    r=rows[i];name=str(q)+"_"+r["obs_id"]+".npz"
    for d in (work/"patches",cache):
        f=d/name
        if f.is_file():return f
    f,owned=obtain_resumable(r,local,downloads,download,10)
    s2.cutouts(f,r,[q],ra,dec,cache)
    dest=cache/name
    if not dest.is_file():raise RuntimeError("Patch not created "+name)
    # Keep downloaded F410M products, so other sites in same image reuse
    # them. They are excluded from compact report and can be reused later.
    return dest

def self_test():
    s4.self_test()
    import tempfile
    with tempfile.TemporaryDirectory() as d:
        f=Path(d)/"p.npz";rng=np.random.default_rng(18)
        a=rng.normal(0,.002,(301,301)).astype("f4")
        s2.atomic_npz(f,im=a,err=np.full_like(a,.002),valid=np.ones_like(a,bool),
            J=np.eye(2)/.06,center=np.array([150.,150.]),sr=(.06/206264.806)**2,
            pix=.06,band="F444W",mjd=60000.)
        p=s2.Patch(f);A=s4.ConsistentFrame(p,s3.Profile(p.band,"ee"))
        xy=np.zeros(2);v,e=signed_flux(A,xy)
        x,y=p.xy(xy);yy,xx=np.indices(p.clean.shape)
        p.clean+=A.profile.pixels(xx,yy,x,y,p.pix)*.5/(p.sr*1e12)
        z,ez=signed_flux(A,xy)
        assert np.isclose(z-v,.5,atol=1e-8) and e==ez
    say("Actual-source signed photometry flux test passed")

def run(a):
    out=a.out;out.mkdir(parents=True,exist_ok=True)
    info,sites,work=s3.load_stage2(a.phase2,a.phase1)
    candidates=sites[sites.kind=="candidate"].copy()
    if len(candidates)!=125 or candidates.candidate_id.nunique()!=125:raise ValueError("Roster mismatch")
    fixture=pd.read_csv(p1.HERE/"results/v13_epoch_candidate_photometry_fixture_20261031.csv")
    if set(fixture.candidate_id)!=set(candidates.candidate_id):raise ValueError("Photometry ID mismatch")
    chk=candidates.merge(fixture,on="candidate_id",validate="one_to_one",suffixes=("","_cat"))
    if np.max(np.abs(chk[["ra_deg","dec_deg"]].to_numpy()-chk[["ra_deg_cat","dec_deg_cat"]].to_numpy()))>1e-6:
        raise ValueError("Photometry coordinate mismatch")
    mags=fixture.set_index("candidate_id").mag_F444W.to_dict()
    if not np.allclose(fixture.mag_F444W,31.4-2.5*np.log10(fixture.f_F444W),atol=1e-6):raise ValueError("Catalog units")
    calibration=pd.read_csv(a.template/"calibration.csv")
    scales=calibration.set_index("template_id").scale.to_dict()
    valid=candidates[candidates.status=="TESTED"]
    if len(valid)!=59 or not valid.band_second.eq("F356W").all():raise ValueError("Unexpected cached candidate pairs")
    real=[];peaks=[]
    for row in candidates.itertuples(index=False):
        if row.status!="TESTED":
            real.append(dict(candidate_id=int(row.candidate_id),site=int(row.site),band_second="F356W",
                outcome="NO_SELECTED_PAIR" if row.status=="NO_PAIR" else "UNKNOWN",reason=row.reason))
            continue
        try:
            p,b=s3.patches_for_site(row,work)
            audit_real(row,p,b,mags[row.candidate_id],scales,real,peaks)
        except Exception as exc:
            real.append(dict(candidate_id=int(row.candidate_id),site=int(row.site),band_second="F356W",
                outcome="UNKNOWN",reason=repr(exc)))
        say(f"REAL {row.candidate_id} {real[-1]['outcome']}")
        save_real(out,real,peaks)
    save_real(out,real,peaks)
    # F410M footprint: original program summary is geometric; check actual
    # positive valid Phase-1 pixel samples before extracting any new patch.
    geo=pd.read_csv(a.phase1/"program_geometric_coverage.csv")
    ids=set()
    for z in geo.loc[geo.second_filter.eq("F410M"),"candidate_ids"].dropna():
        ids.update(int(s) for s in str(z).split(";") if s)
    if ids!=GEOM_IDS:raise ValueError("Frozen F410M geometry differs: "+str(ids))
    info,rows,pairs,keep,grid,cand,ra,dec=s2.reconstruct(a.phase1)
    allowed=[(i,j) for i,j in pairs if rows[j]["band"]=="F410M"]
    if not allowed:raise RuntimeError("No F410M pairs")
    eligible=np.where((grid.wht.to_numpy()>0)&grid.geometric.to_numpy(dtype=bool))[0]
    # Rank all candidate positions and the eligible uniform grid in one pass.
    qids=np.r_[eligible,candidates.site.to_numpy(dtype=int)]
    best=s2.select_pairs(a.phase1,info,rows,allowed,keep,qids)
    lookup={int(q):tuple(map(int,p)) for q,p in zip(qids,best)}
    cp=candidates.copy()
    cp["f410m_geometry"]=cp.candidate_id.isin(ids)
    cp["f410m_pixel_pair"]=[min(lookup[int(q)])>=0 for q in cp.site]
    cp["ref_file"]=[rows[lookup[int(q)][0]]["filename"] if min(lookup[int(q)])>=0 else "" for q in cp.site]
    cp["second_file"]=[rows[lookup[int(q)][1]]["filename"] if min(lookup[int(q)])>=0 else "" for q in cp.site]
    cp.to_csv(out/"f410m_candidate_coverage.csv",index=False)
    # Independent training: grid sites separated from ALL catalog sources
    # and each other by >40 arcsec (non-overlapping 30-arcsec patches).
    # Candidate ranking and training positions do not depend on PM outcomes.
    # Prefer training positions in the same preselected image pairs as
    # the seven candidate sites, so no new FITS are needed just for training.
    # Independent sky positions are not independent exposures: retain this
    # distinction in the output. Do not widen the set based on PM results.
    candidate_pairs={lookup[int(r.site)] for r in cp.itertuples(index=False)
                     if r.f410m_geometry and r.f410m_pixel_pair}
    pool=[int(q) for q in eligible if lookup[int(q)] in candidate_pairs]
    rng=np.random.default_rng(6434);rng.shuffle(pool)
    tr=[]
    def sep(q,other):
        return np.hypot((ra[q]-ra[other])*np.cos(np.deg2rad(dec[q])),dec[q]-dec[other])*3600
    for q in pool:
        if np.min(sep(q,cp.site.to_numpy(dtype=int)))<=40:continue
        if tr and np.min(sep(q,np.asarray(tr)))<=40:continue
        tr.append(q)
        if len(tr)>=a.train_sites:break
    # Run the seven real candidate positions first; independent training
    # is scored only later. Fewer than ten training sites remains insufficient.
    plan=[dict(site=int(r.site),kind="candidate",candidate_id=int(r.candidate_id))
          for r in cp.itertuples(index=False) if r.f410m_geometry and r.f410m_pixel_pair]
    plan += [dict(site=q,kind="area_train",candidate_id=-1) for q in tr]
    pd.DataFrame(plan).to_csv(out/"f410m_plan.csv",index=False)
    cache=out/"f410m_patches";cache.mkdir(exist_ok=True)
    downloads=out/"downloads";downloads.mkdir(exist_ok=True)
    local=p1.local_index(a.root,downloads)
    # Preplan at most three noise-ranked alternatives for each F410M
    # candidate. The next pair may be used ONLY when an earlier pair
    # fails loading or registration, never because the target q is low.
    alternatives={}
    for item in plan:
        q=item["site"];choices=[lookup[q]]
        if item["kind"]=="candidate":
            # Restrict to products selected for the seven candidates.
            # This avoids downloading dozens of alternate images.
            selected_products={k for pair in candidate_pairs for k in pair}
            remain=[pair for pair in allowed if pair not in choices and
                    pair[0] in selected_products and pair[1] in selected_products]
            for _ in range(2):
                if not remain:break
                pair=tuple(map(int,s2.select_pairs(a.phase1,info,rows,remain,keep,np.array([q]))[0]))
                if min(pair)<0:break
                choices.append(pair);remain=[p for p in remain if p!=pair]
        alternatives[q]=choices
    ident=dict(plan=plan,pairs={str(q):[list(p) for p in v] for q,v in alternatives.items()},repeats=a.repeats,
        train_repeats=a.train_repeats,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        stage3_sha256=hashlib.sha256(Path(s3.__file__).read_bytes()).hexdigest(),
        stage4_sha256=hashlib.sha256(Path(s4.__file__).read_bytes()).hexdigest())
    ip=out/"identity.json"
    if ip.exists() and json.loads(ip.read_text())!=ident:raise RuntimeError("F410M run identity differs; use a new output directory")
    ip.write_text(json.dumps(ident,indent=2))
    tc=out/"trial_cache";tc.mkdir(exist_ok=True)
    trials=[];audit=[];attempts=[]
    from types import SimpleNamespace
    for item in plan:
        q=item["site"];train=item["kind"]=="area_train";i,j=lookup[q];n=a.train_repeats if train else a.repeats
        rec=dict(**item,ref_file=rows[i]["filename"],second_file=rows[j]["filename"],status="UNKNOWN",reason="")
        try:
            frames=None
            for i,j in alternatives[q]:
                attempt=dict(site=q,kind=item["kind"],ref_file=rows[i]["filename"],second_file=rows[j]["filename"])
                try:
                    p,b=[s2.Patch(ensure_patch(q,k,rows,ra,dec,work,cache,downloads,local,a.download)) for k in (i,j)]
                    if p.band!="F444W" or b.band!="F410M":raise ValueError("Wrong band")
                    frames=make_frames(p,b)
                    attempt.update(status="REGISTERED",reason="")
                except Exception as exc:
                    attempt.update(status="FAILED",reason=repr(exc))
                attempts.append(attempt);pd.DataFrame(attempts).to_csv(out/"f410m_pair_attempts.csv",index=False)
                if frames is not None:
                    rec.update(ref_file=rows[i]["filename"],second_file=rows[j]["filename"])
                    break
            if frames is None:raise RuntimeError("All preplanned F410M pairs failed loading or registration")
            A,B,shift,res,C=frames
            if not train:
                # Measure actual source even if injection execution later fails.
                row=SimpleNamespace(**item)
                result,pp=inspect(A,B,shift,C,mags[item["candidate_id"]],{})
                key=dict(site=q,candidate_id=item["candidate_id"],band_second="F410M")
                real.append(dict(**key,**result,n_controls=len(res),
                    control_sigma_e_mas=float(np.sqrt(C[0,0])*1000),
                    control_sigma_n_mas=float(np.sqrt(C[1,1])*1000)))
                peaks.extend(dict(**key,**v) for v in pp)
                save_real(out,real,peaks)
            fn=tc/(str(q)+".csv")
            if fn.exists():t=pd.read_csv(fn)
            else:
                t=null_and_motion(q,frames,n,train)
                ct.atomic_csv(t,fn)
            if len(t)!=n*(1 if train else 2) or t.duplicated(["mu","repeat"]).any():raise ValueError("Incomplete cache")
            trials.append(t)
            rec.update(status="TESTED",baseline_year=float((b.mjd-p.mjd)/365.25),n_controls=len(res))
        except Exception as exc:
            rec["reason"]=repr(exc)
            (out/f"error_{q}.txt").write_text(traceback.format_exc())
        audit.append(rec);pd.DataFrame(audit).to_csv(out/"f410m_site_audit.csv",index=False)
        say(f"F410M {item['kind']} {q}: {rec['status']} {rec['reason']}")
    t=pd.concat(trials,ignore_index=True) if trials else pd.DataFrame()
    cal=dict(calibration="NO_TRIALS",scale=1.,n_matched_training=0,n_training_sites=0)
    ev=pd.DataFrame()
    if len(t):
        scale,flag,nm,ns=ct.calibration(t[t.kind=="area_train"])
        cal=dict(calibration=flag,scale=scale,n_matched_training=nm,n_training_sites=ns)
        t=ct.score(t,scale);t.to_csv(out/"f410m_trials.csv.gz",index=False)
        ev=t[t.kind=="candidate"]
    ar=pd.DataFrame(audit)
    rrows=[]
    for r in cp[cp.f410m_geometry].itertuples(index=False):
        q=int(r.site);v=dict(candidate_id=int(r.candidate_id),site=q,mag_template=MAG,ratio_template=RATIO,mu_template=MU)
        if not r.f410m_pixel_pair:v.update(status="NO_VALID_PIXEL_PAIR",recovery=np.nan)
        else:
            rr=ar[ar.site==q]
            status=rr.status.iloc[0] if len(rr) else "UNKNOWN"
            v.update(status=status,reason=rr.reason.iloc[0] if len(rr) else "Missing audit")
            if status=="TESTED":
                z=ev[ev.site==q];m=z[z.mu>0];n=z[z.mu==0]
                k=int(m.hit.sum());f=int(n.hit.sum());lo,hi=ct.wilson(k,len(m))
                v.update(n_moving=len(m),n_recovered=k,recovery=k/len(m),recovery_lo=lo,recovery_hi=hi,
                         n_null=len(n),n_false_motion=f,false_motion=f/len(n),
                         n_wrong_match=int((m.detected&~m.matched).sum()))
        rrows.append(v)
    tab=pd.DataFrame(rrows);tab.to_csv(out/"f410m_completeness.csv",index=False)
    if len(ev):
        null=ev[ev.mu==0];cal.update(heldout_null_n=len(null),false_motion=int(null.hit.sum()),false_motion_rate=float(null.hit.mean()))
    # Seven sites cannot satisfy the previous >=20 independent evaluation
    # site screen. Report a local diagnostic, never a survey-wide calibration.
    cal["qa_status"]="LOCAL_DIAGNOSTIC_ONLY"
    realdf=pd.DataFrame(real);realdf.to_csv(out/"real_candidate_astrometry.csv",index=False)
    summary=dict(status="COMPLETE_CONDITIONAL_DIAGNOSTIC",f410m_geometric_ids=sorted(ids),
        f410m_actual_pixel_pairs=int(cp.f410m_pixel_pair.sum()),f410m_candidate_tested=int(tab.status.eq("TESTED").sum()),
        f410m_calibration=cal,
        real_outcomes={str(k):int(v) for k,v in realdf.groupby(["band_second","outcome"]).size().items()},
        nominal_leads=realdf.loc[realdf.outcome.eq("NOMINAL_PM_LEAD"),["candidate_id","band_second","q"]].to_dict("records"),
        notes=["Real-source search uses one selected i2d pair per filter, same 100 mas/yr policy; not full multi-visit CAL analysis.",
        "Forced flux at stationary registered position is signed, not a motion-independent nondetection limit.",
        "F410M template ratio 0.920 is an approximate photometric proxy; recovery uses the same metric as F356W templates.",
        "F410M fallback pairs are preplanned using noise/baseline, tried only after loading/registration failure; training sites share selected images but are spatially separated.",
        "Unknown or failed registration is not zero completeness. Seven F410M locations do not validate a survey false-alarm probability.",
        "Additional nominal leads must be visually vetted and reproduced with original independent CAL visits; no new mover automatically confirmed."])
    (out/"summary.json").write_text(json.dumps(summary,indent=2))
    say(json.dumps(summary,indent=2));say("FOLLOW-UP COMPLETE")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--template",type=Path,default=ROOT/"Dave125_PM_candidate_completeness")
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--out",type=Path,default=ROOT/"Dave125_PM_real_followup")
    p.add_argument("--repeats",type=int,default=100)
    p.add_argument("--train-repeats",type=int,default=30)
    p.add_argument("--train-sites",type=int,default=20)
    p.add_argument("--download",action="store_true")
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if not a.self_test:run(a)
