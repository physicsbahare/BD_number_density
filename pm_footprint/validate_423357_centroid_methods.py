#!/usr/bin/env python3
"""423357 targeted centroid calibration, exact nine already measured CALs.
Reuses pinned CAL engine. Same injected sky positions and truth for both
centroid methods and both filter pairs; shared F444W photons handled jointly.
No new archive search, field completeness or morphology selection.
"""
import argparse, json, subprocess, sys, traceback, zipfile
from pathlib import Path
from dataclasses import replace
print("START: loading NumPy",flush=True)
import numpy as np
print("START: loading pandas",flush=True)
import pandas as pd
print("START: loading SciPy",flush=True)
from scipy.stats import beta
print("START: numerical imports complete",flush=True)
CID=423357
RA,DEC=149.920227768166,1.98411953184297
PIN="86914cddb088cd0172d43eaeb9c527cf7ed7cef4"
TRUTH=np.array([22.494128,-21.726109])
BANDS=("F444W","F356W","F410M")
FILES={
"F444W":["jw01727127001_04101_00003_nrcalong_cal.fits","jw01727127001_04101_00004_nrcalong_cal.fits"],
"F356W":["jw05893002007_03101_00001_nrcalong_cal.fits","jw05893002007_05101_00001_nrcalong_cal.fits","jw05893002007_05101_00002_nrcalong_cal.fits"],
"F410M":[f"jw06434303001_06201_{i:05d}_nrcalong_cal.fits" for i in range(1,5)]}
def need(ok,msg):
    if not ok:raise RuntimeError(msg)
def say(s):print(s,flush=True)
def js(p,x):p.write_text(json.dumps(x,indent=2,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
def main(a):
    say("START: checking pinned CAL repository")
    need(subprocess.check_output(["git","-C",str(a.repo),"rev-parse","HEAD"],text=True).strip()==PIN,"Wrong pinned CAL engine")
    say("START: importing pinned CAL modules")
    sys.path[:0]=[str(a.repo/"src"),str(a.repo),str(a.repo/"first26"),str(a.repo/"scripts")]
    from remote_io_patch import install
    install()
    from pm86 import archive,measurement,astrometry
    from defensible.exhaustive_pm import _load_all_covering,measure_exposure_dq_aware
    import real_cal_injection_pilot as pilot
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from astropy.io import fits
    # Only probe explicitly supplied directories and exact product names.
    # Never traverse the multi-terabyte JWST tree. Preserve the same nine
    # products, loader, estimator, injection design and truth.
    names={n for v in FILES.values() for n in v}
    index={}
    for d in a.cal_dir:
        for n in sorted(names):
            p=d/n
            if p.is_file():index.setdefault(n,p)
    say(f"CAL INPUT: {len(index)}/{len(names)} exact local files; remaining use bounded MAST range reads")
    old=archive._open_remote_cal
    def local_first(uri):
        n=str(uri).rsplit("/",1)[-1]
        say("OPEN CAL "+n+(" LOCAL" if n in index else " REMOTE"))
        return fits.open(index[n],memmap=False,lazy_load_hdus=True) if n in index else old(uri)
    archive._open_remote_cal=local_first
    ex=[];measure=[];ctrl=[];coverage=[]
    for b in BANDS:
        say("PREVIOUS PRODUCT LIST "+b)
        p=pd.read_csv(a.previous/b/"products.csv")
        p=p[p.productFilename.isin(FILES[b])].drop_duplicates("productFilename")
        need(set(p.productFilename)==set(FILES[b]),"Previous product list differs: "+b)
        say("READING "+b+" ("+str(len(p))+" exact CAL products)")
        e,au=_load_all_covering(CID,RA,DEC,"early" if b=="F444W" else "late",b,p)
        coverage.extend(au);pd.DataFrame(coverage).to_csv(a.out/"coverage.csv",index=False)
        need({x.filename for x in e}==set(FILES[b]),"Cannot read exact measured CAL roster: "+b)
        prior=pd.read_csv(a.previous/b/"measurements.csv").set_index("filename")
        for x in e:
            need(x.filter_name==b and abs(float(x.mjd)-float(prior.loc[x.filename,"mjd"]))<1e-5,"CAL metadata mismatch")
            row,c=measure_exposure_dq_aware(x)
            need(bool(row["astrometrically_usable"]) and len(c),"Original target no longer usable: "+x.filename)
            measure.append(row);ctrl.append(c);ex.append(x);say("LOADED "+x.filename)
    M=pd.DataFrame(measure);C=pd.concat(ctrl,ignore_index=True)
    M.to_csv(a.out/"real_measurements.csv",index=False)
    C.to_csv(a.out/"real_controls.csv",index=False)
    def fit(m,c,b):
        m=m[(m["filter"].isin(["F444W",b]))&m.astrometrically_usable.eq(True)].copy()
        c=c[c.filename.isin(m.filename)]
        if set(m.epoch_label)!={"early","late"}:raise ValueError("Missing measured epoch")
        reg,q,matched=astrometry.register_exposures(m,c)
        r,pairs=astrometry.infer_proper_motion(reg,q,"CROSS_FILTER_JWST",matched)
        if r.get("pm_status")!="PM_MEASURED":raise ValueError(str(r))
        return r,reg,q,matched,pairs
    observed={}
    for b in BANDS[1:]:
        r,reg,q,matched,pairs=fit(M,C,b)
        prev=json.loads((a.previous/("pair_F444W_"+b)/"fit.json").read_text())
        for k in ("mu_alpha_cosdec_masyr","mu_delta_masyr"):
            need(abs(float(r[k])-float(prev[k]))<.5,"Original real-target fit not reproduced")
        observed[b]=r;js(a.out/("observed_"+b+".json"),r)
        for n,d in (("registered",reg),("registration",q),("matched_controls",matched),("pairwise",pairs)):d.to_csv(a.out/(b+"_"+n+".csv"),index=False)
    # Distinct plausible PSF families, derived from local compact controls.
    # Primary = original compact-control choice; alternate = highest-SNR
    # compact control from a disjoint deterministic half if available.
    pmap={};fmap={};meta=[];cmap={}
    for e in ex:
        c=C[C.filename.eq(e.filename)].sort_values("snr",ascending=False).reset_index(drop=True);cmap[e.filename]=c
        p,info=pilot.psf_from_controls(e,c);alt=None;ai={}
        for sub in (c.iloc[1::2],c.iloc[::2]):
            try:
                q,qi=pilot.psf_from_controls(e,sub)
                if np.linalg.norm(q-p)>1e-5:alt=q;ai=qi;break
            except Exception:pass
        obs=M[M.filename.eq(e.filename)].iloc[0]
        _,bad=measurement.masks(e.sci,e.err,e.dq)
        flux,_,_,_=measurement.aperture_measure(e.sci,e.err,bad,float(obs.x_2dg),float(obs.y_2dg))
        for label,psf,info0 in (("primary",p,info),("alternate",alt,ai)):
            if psf is None:continue
            Y,X=np.indices(psf.shape);frac=float(psf[np.hypot(X-7,Y-7)<=3].sum())
            need(np.isfinite(flux) and flux>0 and frac>=.4,"Invalid injection flux")
            pmap[e.filename,label]=psf;fmap[e.filename,label]=float(flux/frac)
            meta.append(dict(filename=e.filename,profile=label,aperture_flux=float(flux),aperture_fraction=frac,injected_flux=float(flux/frac),**info0))
    js(a.out/"PSF_flux_audit.json",meta)
    alt_ok=all((e.filename,"alternate") in pmap for e in ex)
    # Exact common support of all nine exposures. Random sites chosen
    # without knowledge of the recovered vector; keep same sites for both
    # null and moving trials and the two methods/pairs.
    rng=np.random.default_rng(423357+9);ref=next(e for e in ex if e.filter_name=="F444W")
    sites=[];rej={}
    for _ in range(max(10000,500*a.sites)):
        x=rng.uniform(13,ref.sci.shape[1]-14);y=rng.uniform(13,ref.sci.shape[0]-14)
        ra,dec=map(float,ref.gwcs(x+ref.x0,y+ref.y0))
        if not np.isfinite([ra,dec]).all() or not pilot.clean_site(ex,cmap,ra,dec,rej):continue
        sky=SkyCoord(ra*u.deg,dec*u.deg)
        if any(sky.separation(v).arcsec<.7 for v in sites):continue
        sites.append(sky)
        if len(sites)>=a.sites:break
    js(a.out/"site_selection.json",dict(requested=a.sites,accepted=len(sites),rejected=rej,alternate_all_exposures=alt_ok))
    need(len(sites)>=20,"Insufficient common clean injection locations")
    def fake_measure(sky,truth,profile):
        rows=[];ct=[]
        for e in ex:
            dt=(float(e.mjd)-float(ref.mjd))/365.25
            pos=sky.spherical_offsets_by(truth[0]*dt*u.mas,truth[1]*dt*u.mas)
            # Keep same blind seed at all epochs (not injected truth).
            fake,_=pilot.inject_at_sky(e,float(pos.ra.deg),float(pos.dec.deg),pmap[e.filename,profile],fmap[e.filename,profile],strict=False)
            x,y=e.gwcs.invert(float(sky.ra.deg),float(sky.dec.deg))
            fake=replace(fake,ra_deg=float(sky.ra.deg),dec_deg=float(sky.dec.deg),x_full=float(x),y_full=float(y))
            row,c=measure_exposure_dq_aware(fake);rows.append(row)
            if len(c):ct.append(c)
        return pd.DataFrame(rows),pd.concat(ct,ignore_index=True) if ct else pd.DataFrame()
    data=[]
    for i,sky in enumerate(sites):
        # Primary and alternate split frozen before any results. Both
        # motion hypotheses use identical PSFs at each site.
        profile="alternate" if alt_ok and i%2 else "primary"
        for moving in (False,True):
            truth=TRUTH if moving else np.zeros(2)
            try:fm,fc=fake_measure(sky,truth,profile);err=""
            except Exception as e:fm=fc=None;err=repr(e)
            for b in BANDS[1:]:
                try:
                    need(fm is not None,err)
                    r,rr,_,_,_=fit(fm,fc,b)
                    need(set(rr.filename)==set(FILES["F444W"]+FILES[b]),"Not all frozen CALs registered in injection")
                    reason=""
                except Exception as e:r={};reason=repr(e)
                for method,prefix in (("2DG",""),("COM","com_")):
                    east=r.get(prefix+"mu_alpha_cosdec_masyr",np.nan);north=r.get(prefix+"mu_delta_masyr",np.nan)
                    data.append(dict(site=i,ra=sky.ra.deg,dec=sky.dec.deg,moving=moving,profile=profile,band=b,method=method,
                        true_east=truth[0],true_north=truth[1],east=east,north=north,nominal_significance=r.get(prefix+"significance_2d",np.nan),
                        color_flag=r.get("cross_filter_color_systematic_flag",None),status="MEASURED" if np.isfinite([east,north]).all() else "UNKNOWN",reason=reason))
        pd.DataFrame(data).to_csv(a.out/"trials.csv",index=False)
        if (i+1)%5==0:say(f"JOINT CAL SITES {i+1}/{len(sites)}")
    t=pd.DataFrame(data);summary=[]
    def ci_upper(k,n):
        return float(beta.ppf(.95,k+1,n-k)) if n>k else 1.
    for (b,m),g in t.groupby(["band","method"]):
        pref="" if m=="2DG" else "com_";obs=np.array([observed[b][pref+"mu_alpha_cosdec_masyr"],observed[b][pref+"mu_delta_masyr"]])
        z=dict(band=b,method=m,observed_east=obs[0],observed_north=obs[1],observed_amp=np.linalg.norm(obs))
        for moving,h in g.groupby("moving"):
            key="moving" if moving else "null";v=h[["east","north"]].to_numpy(float);ok=np.isfinite(v).all(axis=1)
            vv=v[ok];truth=TRUTH if moving else np.zeros(2);e=vv-truth
            z[key+"_n"]=len(h);z[key+"_n_measured"]=len(vv)
            if len(vv):
                z[key+"_bias_east"]=np.mean(e[:,0]);z[key+"_bias_north"]=np.mean(e[:,1]);z[key+"_RMSE_vector"]=np.sqrt(np.mean(np.sum(e*e,axis=1)))
                z[key+"_median_vector_error"]=np.median(np.linalg.norm(e,axis=1));z[key+"_within10"]=int((np.linalg.norm(e,axis=1)<=10).sum())
                exceed=int((np.linalg.norm(vv,axis=1)>=np.linalg.norm(obs)).sum())
                z[key+"_amp_ge_observed"]=exceed
                if not moving:z["null_exceedance_95upper_conditional"]=ci_upper(exceed,len(vv))
        summary.append(z)
    pd.DataFrame(summary).to_csv(a.out/"centroid_method_comparison.csv",index=False)
    # Paired error comparisons, not independent tests across dithers.
    paired=[]
    for b in BANDS[1:]:
        for move in (False,True):
            g=t[(t.band==b)&(t.moving==move)].copy()
            g["error"]=np.hypot(g.east-g.true_east,g.north-g.true_north)
            w=g.pivot(index="site",columns="method",values="error").reindex(columns=["2DG","COM"]).dropna()
            if len(w):
                paired.append(dict(band=b,moving=move,n_common=len(w),median_2DG=w["2DG"].median(),median_COM=w.COM.median(),fraction_2DG_smaller=(w["2DG"]<w.COM).mean()))
    pd.DataFrame(paired).to_csv(a.out/"paired_centroid_errors.csv",index=False)
    # Joint null: both late filters are generated from the same stationary
    # source and the same early F444W exposures, so never multiply p values.
    j=[]
    for method in ("2DG","COM"):
        pref="" if method=="2DG" else "com_"
        ov={b:np.array([observed[b][pref+"mu_alpha_cosdec_masyr"],observed[b][pref+"mu_delta_masyr"]]) for b in BANDS[1:]}
        for moving,g in t[t.method==method].groupby("moving"):
            w=g.pivot(index="site",columns="band",values=["east","north"])
            v=[w.loc[:,[("east",b),("north",b)]].to_numpy(float) for b in BANDS[1:]]
            ok=np.logical_and.reduce([np.isfinite(x).all(axis=1) for x in v])
            # Joint amplitude exceedance and common quadrant are diagnostic,
            # not a pre-existing calibrated false-alarm significance.
            both=ok&np.logical_and.reduce([np.linalg.norm(x,axis=1)>=np.linalg.norm(ov[b]) for b,x in zip(BANDS[1:],v)])
            same=both&np.logical_and.reduce([x@ov[b]>0 for b,x in zip(BANDS[1:],v)])
            j.append(dict(method=method,moving=moving,n_sites=len(w),n_both_measured=int(ok.sum()),n_both_amp_ge_observed=int(both.sum()),n_both_amp_ge_observed_aligned=int(same.sum())))
    pd.DataFrame(j).to_csv(a.out/"joint_pair_diagnostic.csv",index=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,axs=plt.subplots(1,2,figsize=(8.0,4),layout="constrained",sharex=True,sharey=True)
    for b,ax in zip(BANDS[1:],axs):
        for method,marker in (("2DG","o"),("COM","^")):
            q=t[(t.band==b)&(t.method==method)]
            for moving in (False,True):
                v=q[q.moving==moving];ax.scatter(v.east,v.north,s=12,marker=marker,alpha=.45,label=method+(" moving" if moving else " stationary"))
            pref="" if method=="2DG" else "com_";r=observed[b]
            ax.scatter(r[pref+"mu_alpha_cosdec_masyr"],r[pref+"mu_delta_masyr"],marker=marker,s=95,facecolors="none",edgecolors="k",linewidths=1.3)
        ax.plot(0,0,"k+",ms=8);ax.plot(*TRUTH,"kx",ms=8);ax.set_title(b);ax.set_xlabel("East (mas/yr)")
    axs[0].set_ylabel("North (mas/yr)");axs[0].legend(frameon=False,fontsize=7);fig.savefig(a.out/"centroid_comparison.png",dpi=250);plt.close(fig)
    js(a.out/"summary.json",dict(status="TARGETED_CAL_CENTROID_REVIEW",candidate_id=CID,n_sites=len(sites),n_exposures=len(ex),n_method_pair_rows=len(t),observed=observed,
        notes=["Same physical exposures and pinned original algorithm; observed fits required to reproduce.",
        "Both methods are evaluated on identical artificial sources; no estimator selected after examining the target.",
        "Compact field-source templates, not validated target-color PSFs. Alternates included only when available in all exposures.",
        "Joint paired-filter null preserves shared F444W epoch. Finite-sample amplitude exceedance is not Gaussian sigma.",
        "Color-dependent registration flag from real data is retained; blank-source injection cannot independently exclude target-specific chromatic shifts or parallax. No automatic confirmation."]))
    say(pd.DataFrame(summary).to_string(index=False))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,required=True);p.add_argument("--previous",type=Path,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--root",type=Path,default=Path("/mnt/E_202/JWST"));p.add_argument("--sites",type=int,default=100)
    p.add_argument("--cal-dir",type=Path,action="append",default=[],help="Exact flat local CAL directory; may repeat. No recursive scan.")
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False);rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush()
        with zipfile.ZipFile(a.out/"review_423357_centroid.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in (".csv",".json",".txt",".png"):z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        say("REVIEW_ZIP="+str(a.out/"review_423357_centroid.zip"))
    raise SystemExit(rc)
