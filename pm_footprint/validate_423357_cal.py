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
    cache={};attempts=[]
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
            cache[band]=(m,c)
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
    main(p.parse_args())
