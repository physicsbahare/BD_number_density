"""Predeclared targeted CAL audit of the new 423357 i2d displacement.
Primary observations are fixed to the actual discovery pair, not chosen by
largest measured motion. F410M is a separate supporting cross-filter check.
The pinned prior CAL pipeline is reused. A dither is not an independent epoch.
All product/measurement failures are retained. No automatic confirmation.
"""
import argparse, json, subprocess, sys, traceback
from pathlib import Path
import numpy as np
import pandas as pd

CID=423357
RA,DEC=149.920227768166,1.98411953184297
PIN="86914cddb088cd0172d43eaeb9c527cf7ed7cef4"
DISCOVERY=np.array([22.494128,-21.726109])
BANDS={"F444W":("jw01727-o127_t055_nircam_clear-f444w",60045.64302592593,60045.66054834491),
       "F356W":("jw05893-o002_t002_nircam_clear-f356w",60792.55104486111,60793.61690523148)}
F410=[f"jw06434303001_06201_{i:05d}_nrcalong_cal.fits" for i in range(1,5)]

def save(d,p):
    p.write_text(json.dumps(d,indent=2,default=lambda v: v.item() if isinstance(v,np.generic) else str(v)))
def inject_check(repo,exposures,m,c,result,out,n):
    """Reuse loaded CALs and exactly the observed DQ-aware estimator.
    Moving truth is the predeclared i2d vector, not a fitted optimum.
    Recovered motion vectors are descriptive; no Gaussian-tail claim.
    """
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from pm86 import measurement,astrometry
    from defensible.exhaustive_pm import measure_exposure_dq_aware
    import real_cal_injection_pilot as pilot
    pilot.measure_exposure_recentered=measure_exposure_dq_aware
    def register(meas,ctrl):
        usable=meas[meas.astrometrically_usable.eq(True)]
        return astrometry.register_exposures(usable,ctrl[ctrl.filename.isin(usable.filename)])
    pilot.register_exposures=register
    exposures=[e for e in exposures if e.filename in set(m.filename)]
    if {e.epoch_label for e in exposures}!={"early","late"}:
        raise ValueError("No usable two-epoch exposure set")
    pmap={};fmap={};cmap={};meta={};templates={}
    for e in exposures:
        cmap[e.filename]=c[c.filename.eq(e.filename)]
        try:
            p,info=pilot.psf_from_controls(e,cmap[e.filename])
            pmap[e.filename]=p;templates.setdefault(e.filter_name,(p,e.filename))
            meta[e.filename]=dict(psf=info,origin=e.filename)
        except Exception:
            meta[e.filename]={}
    for e in exposures:
        if e.filename not in pmap:
            if e.filter_name not in templates:raise ValueError("No empirical PSF "+e.filter_name)
            p,origin=templates[e.filter_name];pmap[e.filename]=p;meta[e.filename]["origin"]=origin
        obs=m[m.filename.eq(e.filename)].iloc[0]
        _,bad=measurement.masks(e.sci,e.err,e.dq)
        ap,_,_,_=measurement.aperture_measure(e.sci,e.err,bad,float(obs.x_2dg),float(obs.y_2dg))
        Y,X=np.indices(pmap[e.filename].shape);frac=float(pmap[e.filename][np.hypot(X-7,Y-7)<=3].sum())
        if not np.isfinite(ap) or ap<=0 or frac<.4:raise ValueError("Unusable aperture flux/PSF "+e.filename)
        fmap[e.filename]=float(ap/frac)
        meta[e.filename].update(aperture_flux=float(ap),aperture_fraction=frac,injection_flux=fmap[e.filename])
    save(meta,out/"injection_psf_flux.json")
    rng=np.random.default_rng(423357);ref=next(e for e in exposures if e.epoch_label=="early")
    centers=[];rejected={}
    for _ in range(max(2500,250*n)):
        x=rng.uniform(13,ref.sci.shape[1]-14);y=rng.uniform(13,ref.sci.shape[0]-14)
        ra,dec=map(float,ref.gwcs(x+ref.x0,y+ref.y0))
        if not np.isfinite([ra,dec]).all():continue
        if not pilot.clean_site(exposures,cmap,ra,dec,rejected):continue
        sky=SkyCoord(ra*u.deg,dec*u.deg)
        if any(sky.separation(v).arcsec<.7 for v in centers):continue
        centers.append(sky)
        if len(centers)>=n:break
    save(dict(requested=n,accepted=len(centers),rejected=rejected),out/"injection_site_selection.json")
    if len(centers)<5:raise ValueError("Fewer than five clean injection sites")
    rows=[]
    for k,sky in enumerate(centers):
        for moving in (False,True):
            vec,flag=pilot.measure_fake(exposures,pmap,fmap,sky,DISCOVERY,moving,ref.mjd)
            rows.append(dict(trial=k,moving=moving,ra=sky.ra.deg,dec=sky.dec.deg,mu_east=vec[0],mu_north=vec[1],status=flag))
        pd.DataFrame(rows).to_csv(out/"injection_trials.csv",index=False)
        if (k+1)%10==0:print("423357 CAL injection pairs",k+1,len(centers),flush=True)
    t=pd.DataFrame(rows);z={}
    observed=np.array([result["mu_alpha_cosdec_masyr"],result["mu_delta_masyr"]])
    for move in (False,True):
        q=t[t.moving.eq(move)];v=q[["mu_east","mu_north"]].to_numpy(float)
        valid=np.isfinite(v).all(axis=1);vv=v[valid];amps=np.linalg.norm(vv,axis=1)
        z["moving" if move else "stationary"]=dict(n=len(q),n_measured=int(valid.sum()),
            median_vector=np.median(vv,axis=0).tolist() if len(vv) else None,
            n_amplitude_ge_observed=int((amps>=np.linalg.norm(observed)).sum()),
            n_within_10_masyr_of_injected=int((np.linalg.norm(vv-(DISCOVERY if move else 0),axis=1)<=10).sum()),
            n_positive_projection=int((vv@DISCOVERY>0).sum()))
    save(dict(status="CONDITIONAL_CAL_INJECTION_DIAGNOSTIC",observed=observed.tolist(),injected=DISCOVERY.tolist(),results=z,
       notes=["Empirical compact field PSFs, not target-color PSFs.",
              "Vector recovery, not a guaranteed correct source match. Blank sites selected within common cutout overlap.",
              "Null exceedance is a descriptive finite-sample count; no calibrated Gaussian significance.",
              "Injection and actual target use the same DQ-aware centroid and registration estimator."]),out/"injection_summary.json")

def main(a):
    repo=a.repo.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
    if subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip()!=PIN:
        raise ValueError("Wrong pinned CAL pipeline")
    sys.path[:0]=[str(repo/"src"),str(repo),str(repo/"first26"),str(repo/"scripts")]
    from remote_io_patch import install
    install()
    from pm86 import archive,astrometry
    from defensible.exhaustive_pm import _load_all_covering,measure_exposure_dq_aware
    from astropy.io import fits
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    # Reuse full local CALs whenever available. Do not change the original
    # remote loader's dataURI logic for products not already on disk.
    index={}
    for p in a.root.rglob("*_cal.fits"):
        index.setdefault(p.name,p)
    original_open=archive._open_remote_cal
    def local_first(uri):
        name=str(uri).rsplit("/",1)[-1]
        if name in index:
            return fits.open(index[name],memmap=False,lazy_load_hdus=True)
        return original_open(uri)
    archive._open_remote_cal=local_first
    inventory=pd.read_csv(a.inventory)
    if "candidate_id" in inventory and set(inventory.candidate_id)!={CID}:raise ValueError("Wrong inventory")
    cache={};ex_cache={};attempts=[]
    for band in ("F444W","F356W","F410M"):
        dest=out/band;dest.mkdir(exist_ok=True)
        try:
            if band in BANDS:
                obs,t0,t1=BANDS[band]
                r=inventory[inventory.obs_id.eq(obs)]
                if len(r)!=1:raise ValueError("Expected exact discovery observation "+obs)
                if not (np.isclose(r.t_min.iloc[0],t0,atol=1e-5,rtol=0) and np.isclose(r.t_max.iloc[0],t1,atol=1e-5,rtol=0)):
                    raise ValueError("Discovery metadata time mismatch")
                products=archive._get_products_with_retry(r)
                if len(products):products=products[products.productFilename.str.contains(r"_nrc[ab]long_cal\.fits$",regex=True,na=False)].drop_duplicates("productFilename")
            else:
                t0,t1=60773.707889,60773.734607
                products=pd.DataFrame(dict(productFilename=F410,dataURI=["mast:JWST/product/"+f for f in F410],productType="SCIENCE"))
            if products.empty:raise ValueError("No CAL product list")
            products.to_csv(dest/"products.csv",index=False)
            ex,au=_load_all_covering(CID,RA,DEC,"early" if band=="F444W" else "late",band,products)
            pd.DataFrame(au).to_csv(dest/"coverage.csv",index=False)
            rows=[];controls=[]
            for e in ex:
                if e.filter_name!=band or not t0-.02<=e.mjd<=t1+.02:raise ValueError("Unexpected actual filter/date "+e.filename)
                # Record the raw cutout and mask irrespective of target
                # usability. A clean centroid does not alone establish identity.
                tx,ty=e.x_full-e.x0,e.y_full-e.y0
                row,ct=measure_exposure_dq_aware(e)
                rows.append(row)
                if len(ct):controls.append(ct)
                fig,axs=plt.subplots(1,2,figsize=(7,3.5))
                x,y=int(round(tx)),int(round(ty));r=14
                sl=np.s_[max(0,y-r):y+r+1,max(0,x-r):x+r+1]
                z=np.asarray(e.sci[sl],float);med=np.nanmedian(z);sig=1.4826*np.nanmedian(abs(z-med))
                if not np.isfinite(sig) or sig<=0:sig=1e-9
                axs[0].imshow(np.arcsinh((z-med)/sig),origin="lower",cmap="gray",interpolation="nearest",vmin=np.arcsinh(-3),vmax=np.arcsinh(15))
                axs[1].imshow(e.dq[sl]!=0,origin="lower",cmap="gray",interpolation="nearest")
                for ax in axs:
                    ax.plot(tx-max(0,x-r),ty-max(0,y-r),"r+",ms=9)
                    if np.isfinite(row.get("x_2dg",np.nan)) and np.isfinite(row.get("y_2dg",np.nan)):
                        ax.plot(row["x_2dg"]-max(0,x-r),row["y_2dg"]-max(0,y-r),"co",mfc="none",ms=8)
                axs[0].set_title("SCI; red=catalog, cyan=fit");axs[1].set_title("Nonzero DQ (not all fatal)")
                fig.suptitle(e.filename,fontsize=9);fig.tight_layout();fig.savefig(dest/(e.filename+".png"),dpi=120);plt.close(fig)
                print(band,e.filename,row.get("astrometrically_usable"),flush=True)
            m=pd.DataFrame(rows);c=pd.concat(controls,ignore_index=True) if controls else pd.DataFrame()
            m.to_csv(dest/"measurements.csv",index=False);c.to_csv(dest/"controls.csv",index=False)
            cache[band]=(m,c);ex_cache[band]=ex
            attempts.append(dict(band=band,n_products=len(products),n_covering=len(ex),n_usable=int(m.astrometrically_usable.eq(True).sum()) if len(m) else 0,status="MEASURED"))
        except Exception as exc:
            attempts.append(dict(band=band,status="UNKNOWN",reason=repr(exc)))
            (dest/"error.txt").write_text(traceback.format_exc())
        pd.DataFrame(attempts).to_csv(out/"epoch_audit.csv",index=False)
    results=[]
    for band in ("F356W","F410M"):
        dest=out/("pair_F444W_"+band);dest.mkdir(exist_ok=True)
        try:
            m=pd.concat([cache["F444W"][0],cache[band][0]],ignore_index=True)
            c=pd.concat([cache["F444W"][1],cache[band][1]],ignore_index=True)
            # Enforce actual DQ-aware usability, not merely the S/N field.
            m=m[m.astrometrically_usable.eq(True)].copy()
            if set(m.epoch_label)!={"early","late"}:raise ValueError("Both epochs not securely centroidable")
            def fit(meas):
                reg,q,mc=astrometry.register_exposures(meas,c[c.filename.isin(meas.filename)])
                result,pair=astrometry.infer_proper_motion(reg,q,"CROSS_FILTER_JWST",mc)
                return result,reg,q,mc,pair
            result,reg,q,mc,pair=fit(m)
            save(result,dest/"fit.json")
            for name,tab in [("registered",reg),("registration",q),("matched_controls",mc),("pairwise",pair)]:
                tab.to_csv(dest/(name+".csv"),index=False)
            loo=[]
            for fn in m.filename.unique():
                try:
                    z,rr,_,_,_=fit(m[m.filename.ne(fn)])
                    loo.append(dict(omitted=fn,**z))
                except Exception as exc:loo.append(dict(omitted=fn,pm_status="UNKNOWN",reason=repr(exc)))
            pd.DataFrame(loo).to_csv(dest/"leave_one_exposure_out.csv",index=False)
            # Held-out local control offsets: remove the control being
            # predicted before refitting the affine mapping. These are
            # per-exposure spatial controls, not independent motion trials.
            residuals=[]
            for (fn,rf),g in mc.groupby(["filename","reference_file"]) if len(mc) else []:
                src=c[c.filename.eq(fn)].reset_index(drop=True)
                ref=c[c.filename.eq(rf)].reset_index(drop=True)
                g=g[g.used.eq(True)].copy()
                if len(g)<7:continue
                cols=["east_arcsec_raw_wcs","north_arcsec_raw_wcs"]
                x=src.iloc[g.current_control_index.astype(int)][cols].to_numpy(float)
                y=ref.iloc[g.reference_control_index.astype(int)][cols].to_numpy(float)
                X=np.c_[np.ones(len(x)),x]
                for i in range(len(x)):
                    keep=np.arange(len(x))!=i
                    coef,_,rank,_=np.linalg.lstsq(X[keep],y[keep],rcond=None)
                    if rank!=3:continue
                    d=(X[i]@coef-y[i])*1000
                    residuals.append(dict(filename=fn,reference_file=rf,control=int(g.reference_control_index.iloc[i]),east_mas=d[0],north_mas=d[1]))
            pd.DataFrame(residuals).to_csv(dest/"heldout_control_offsets.csv",index=False)
            z=dict(band=band,**result,n_early=int(reg.epoch_label.eq("early").sum()) if len(reg) else 0,n_late=int(reg.epoch_label.eq("late").sum()) if len(reg) else 0)
            if result.get("pm_status")=="PM_MEASURED":
                vec=np.array([result["mu_alpha_cosdec_masyr"],result["mu_delta_masyr"]])
                z.update(apparent_motion_masyr=float(np.linalg.norm(vec)),
                         difference_from_i2d_masyr=float(np.linalg.norm(vec-DISCOVERY)),
                         same_direction=bool(vec@DISCOVERY>0),
                         independent_heldout_controls=len(residuals))
                if residuals:
                    d=pd.DataFrame(residuals)
                    z["control_offset_median_mas"]=float(np.median(np.hypot(d.east_mas,d.north_mas)))
                    z["control_offset_p95_mas"]=float(np.quantile(np.hypot(d.east_mas,d.north_mas),.95))
            results.append(z)
            if band=="F356W" and a.trials>0 and result.get("pm_status")=="PM_MEASURED":
                try:
                    inject_check(repo,ex_cache["F444W"]+ex_cache[band],reg,c,result,dest,a.trials)
                except Exception:
                    (dest/"injection_error.txt").write_text(traceback.format_exc())
        except Exception as exc:
            results.append(dict(band=band,pm_status="UNKNOWN",reason=repr(exc)))
            (dest/"error.txt").write_text(traceback.format_exc())
    pd.DataFrame(results).to_csv(out/"pair_summary.csv",index=False)
    save(dict(status="AUDIT_COMPLETE_NOT_AUTOMATIC_CONFIRMATION",candidate=CID,epochs=attempts,pairs=results,
      notes=["CAL and i2d share photons; independent reduction/exposure consistency, not independent discovery.",
             "F356W discovery pair predeclared; F410M is separate support. No strongest-pair selection.",
             "Dithers are not independent time epochs; LOO controls are not a calibrated false-alarm probability.",
             "Two-epoch cross-filter displacement includes possible parallax and chromatic systematics.",
             "Inspect cutouts, product failures, all LOO fits and control residuals before classifying."]),out/"summary.json")
    print(pd.DataFrame(results).to_string(index=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=Path,required=True)
    p.add_argument("--inventory",type=Path,required=True)
    p.add_argument("--root",type=Path,default=Path("/mnt/E_202/JWST"))
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--trials",type=int,default=100)
    main(p.parse_args())
