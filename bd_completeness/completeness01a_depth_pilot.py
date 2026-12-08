#!/usr/bin/env python3
"""COMPLETENESS01A: read-only point-source depth pilot on existing dated I2D.
No downloads, no injection, no morphology/SED selection. The frozen inventory
determines input products. A circular EE-constrained PSF is a pilot proxy,
not the final detector/position-dependent PSF. Random-position robust noise,
not a segmentation-masked final blank-sky map. No survey-wide extrapolation.
"""
import argparse, hashlib, json, sys, traceback, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs.utils import proj_plane_pixel_scales
from pm_footprint import local_pm_sensitivity as p1
from pm_footprint import refine_pm_recovery as s3
from pm_footprint import audit_red_pm_recovery as s4

SEED=20261208
def need(ok,msg):
    if not ok: raise ValueError(msg)
def say(x):print(x,flush=True)
def depth(e):
    return 23.9-2.5*np.log10(5*e) if np.isfinite(e) and e>0 else np.nan
def robust(v):
    return 1.482602218505602*np.median(np.abs(v-np.median(v)))
def measure(z,e,k,sr):
    # Constant sky removed by zero-sum PSF kernel; total-flux amplitude.
    return float(np.sum(z*k)*sr*1e12),float(np.sqrt(np.sum((e*k)**2))*sr*1e12)
def self_test():
    p=s3.Profile("F444W","ee"); pix=.03; r=max(3,int(np.ceil(3*p.fwhm/(2.355*pix))))
    y,x=np.mgrid[-r:r+1,-r:r+1]
    k=s4.filter_kernel(p,pix,r); model=p.pixels(x,y,0.,0.,pix); sr=2e-14
    f,e=measure(10+model*.12/(sr*1e12),np.ones_like(model),k,sr)
    need(abs(f-.12)<1e-10 and e>0 and abs(k.sum())<1e-10,"Total flux kernel self-test failed")
    need(abs(depth(.02)-26.4)<1e-10,"AB depth self-test")
    say("COMPLETENESS01A math self-test passed")

def inspect(row,tiles,n):
    path=Path(row.local_path)
    need(path.is_file() and path.name==row.filename,"Missing or wrong product")
    band=row.filter;profile=s3.Profile(band,"ee")
    with fits.open(path,memmap=True,lazy_load_hdus=False) as h:
        hdr=h[0].header; sc,er,wh=h["SCI"],h["ERR"],h["WHT"]
        need(str(hdr.get("FILTER","")).upper()==band,"Filter mismatch")
        program=str(hdr.get("PROGRAM","")).lstrip("0")
        need(program==str(row.program).removesuffix(".0").lstrip("0"),"Program mismatch")
        t0=float(hdr.get("EXPSTART",hdr.get("MJD-BEG",np.nan))); t1=float(hdr.get("EXPEND",hdr.get("MJD-END",np.nan)))
        need(np.isfinite(t0+t1) and abs(t0-float(row.t_min))<=.1 and abs(t1-float(row.t_max))<=.1,"Epoch mismatch")
        need(sc.shape==er.shape==wh.shape and len(sc.shape)==2,"Image shape mismatch")
        need(str(sc.header.get("BUNIT","")).strip()=="MJy/sr" and str(er.header.get("BUNIT","")).strip()=="MJy/sr","SCI/ERR units not MJy/sr")
        sr=float(sc.header.get("PIXAR_SR",hdr.get("PIXAR_SR",np.nan)))
        w=p1.celestial(h,sc)
        scales=np.asarray(proj_plane_pixel_scales(w))*3600
        pix=float(np.sqrt(np.prod(scales)))
        need(.015<pix<.1 and 0<sr<1e-10 and abs(sr/(pix/206264.80624709636)**2-1)<.1,"Pixel geometry/solid angle mismatch")
        need(max(scales)/min(scales)<1.1,"Anisotropic pixels: circular PSF not appropriate")
        rad=max(3,int(np.ceil(3*profile.fwhm/(2.355*pix))))
        k=s4.filter_kernel(profile,pix,rad)
        ny,nx=sc.shape
        edges_x=np.linspace(rad,nx-rad,tiles+1,dtype=int);edges_y=np.linspace(rad,ny-rad,tiles+1,dtype=int)
        result=[]; trials=[]
        seed=int(hashlib.sha256(row.filename.encode()).hexdigest()[:8],16)
        for iy in range(tiles):
            for ix in range(tiles):
                x0,x1=edges_x[ix:ix+2];y0,y1=edges_y[iy:iy+2]
                rng=np.random.default_rng(np.random.SeedSequence([SEED,seed,ix,iy]))
                rec=dict(filename=row.filename,program=program,filter=band,mjd_start=t0,mjd_end=t1,
                         pixel_scale_arcsec=pix,pixar_sr=sr,tile_x=ix,tile_y=iy,x_min=int(x0),x_max_exclusive=int(x1),y_min=int(y0),y_max_exclusive=int(y1))
                rr,dd=w.all_pix2world((x0+x1-1)/2,(y0+y1-1)/2,0)
                rec.update(ra_deg=float(rr),dec_deg=float(dd))
                # Fixed number of uniform proposals: no replacing holes with
                # deeper locations elsewhere. Nonoverlap within one tile.
                xy=np.column_stack([rng.integers(x0,x1,n),rng.integers(y0,y1,n)])
                used=[];flux=[];err=[];invalid=0;overlap=0
                for x,y in xy:
                    if any(abs(x-a)<=2*rad and abs(y-b)<=2*rad for a,b in used):
                        overlap+=1;continue
                    used.append((x,y))
                    sl=np.s_[y-rad:y+rad+1,x-rad:x+rad+1]
                    z=np.asarray(sc.data[sl],float);e=np.asarray(er.data[sl],float);wt=np.asarray(wh.data[sl],float)
                    if z.shape!=k.shape or not (np.isfinite(z)&np.isfinite(e)&(e>0)&np.isfinite(wt)&(wt>0)).all():
                        invalid+=1;continue
                    f,s=measure(z,e,k,sr)
                    if not np.isfinite(f+s) or s<=0:invalid+=1;continue
                    flux.append(f);err.append(s)
                    trials.append(dict(filename=row.filename,tile_x=ix,tile_y=iy,x=int(x),y=int(y),flux_ujy=f,formal_error_ujy=s))
                rec.update(n_proposed=n,n_overlap_skipped=overlap,n_invalid=invalid,n_valid=len(flux),status="INSUFFICIENT_VALID_POSITIONS")
                if len(flux)>=64:
                    v=np.asarray(flux);med=float(np.median(v));emp=float(robust(v));formal=float(np.median(err))
                    # No clipping of valid amplitudes before robust MAD.
                    # Positive bright-source tails retained in the audit.
                    if np.isfinite(emp) and emp>0:
                        neg=v[v<=med];lower=float(np.median(med-neg)/.6744897501960817) if len(neg)>0 else np.nan
                        adopted=max(emp,formal)
                        rec.update(status="PILOT_MEASURED",median_flux_ujy=med,empirical_mad_ujy=emp,negative_side_sigma_ujy=lower,
                                   median_formal_sigma_ujy=formal,empirical_to_formal=emp/formal,adopted_sigma_ujy=adopted,
                                   empirical_5sigma_ab=depth(emp),formal_5sigma_ab=depth(formal),adopted_5sigma_ab=depth(adopted),
                                   adopted_5sigma_ujy=5*adopted,positive_tail_fraction=float(np.mean(v-med>5*emp)))
                result.append(rec)
        return result,trials

def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    inv=pd.read_csv(a.inventory/"dated_image_inventory.csv",dtype={"program":str})
    rows=inv[(inv.scope=="DAVE_F444W_RED_I2D")&(inv.local_status=="HEADER_OK")].copy()
    need(len(rows)>0 and rows.filename.is_unique,"No unique local header-checked I2D products")
    need(set(rows["filter"])<=set(s3.EE),"Unsupported pilot PSF band")
    rows.to_csv(a.out/"input_products.csv",index=False)
    cells=[];draws=[];audit=[]
    for r in rows.itertuples(index=False):
        try:
            c,t=inspect(r,a.tiles,a.proposals);cells.extend(c);draws.extend(t)
            audit.append(dict(filename=r.filename,status="PROCESSED",measured_tiles=sum(x["status"]=="PILOT_MEASURED" for x in c),planned_tiles=len(c)))
        except Exception as exc:
            audit.append(dict(filename=r.filename,status="FAILED",reason=repr(exc)))
        say(str(audit[-1]))
        pd.DataFrame(cells).to_csv(a.out/"depth_tiles.csv",index=False)
        pd.DataFrame(audit).to_csv(a.out/"product_audit.csv",index=False)
    d=pd.DataFrame(cells);t=pd.DataFrame(draws)
    t.to_csv(a.out/"random_position_fluxes.csv.gz",index=False)
    g=d[d.status.eq("PILOT_MEASURED")].copy() if len(d) else pd.DataFrame()
    if len(g):
        def agg(keys):
            return g.groupby(keys).agg(n_measured_tiles=("adopted_5sigma_ab","size"),median_depth_ab=("adopted_5sigma_ab","median"),
                p16_depth_ab=("adopted_5sigma_ab",lambda x:x.quantile(.16)),p84_depth_ab=("adopted_5sigma_ab",lambda x:x.quantile(.84)),
                median_empirical_to_formal=("empirical_to_formal","median")).reset_index()
        agg(["program","filter","filename","mjd_start","mjd_end"]).to_csv(a.out/"depth_by_product_epoch.csv",index=False)
        agg(["program","filter"]).to_csv(a.out/"depth_by_program_filter_PILOT.csv",index=False)
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(8,4.5),layout="constrained")
        for i,((p,b),q) in enumerate(g.groupby(["program","filter"])):
            ax.scatter(np.full(len(q),i)+np.random.default_rng(SEED+i).uniform(-.14,.14,len(q)),q.adopted_5sigma_ab,s=10,alpha=.6)
            ax.plot([i-.2,i+.2],[q.adopted_5sigma_ab.median()]*2,color="black",lw=2)
        ax.set_xticks(range(g.groupby(["program","filter"]).ngroups),[p+" / "+b for p,b in g.groupby(["program","filter"]).groups],rotation=25,ha="right")
        ax.set_ylabel("Point-source 5-sigma depth (AB)")
        fig.savefig(a.out/"depth_pilot.png",dpi=200);plt.close(fig)
    summary=dict(status="PILOT_COMPLETE" if len(g) else "NO_VALID_DEPTH",gate="HOLD_FOR_REVIEW",products_planned=len(rows),products_processed=sum(x["status"]=="PROCESSED" for x in audit),
                 measured_tiles=len(g),planned_tiles=len(rows)*a.tiles**2,random_position_valid_count=len(t),
                 inventory_sha256=hashlib.sha256((a.inventory/"dated_image_inventory.csv").read_bytes()).hexdigest(),
                 notes=["Only existing header-checked dated I2D products; not a survey-wide depth estimate.",
                        "Each tile samples random valid PSF-fit positions with robust MAD. Real sources not explicitly segmentation-masked; this pilot retains bright tails and reports negative-side scatter.",
                        "The PSF is the same circular EE-constrained proxy as prior Dave injection tests, not a final image-specific PSF. No new injections or morphology completeness.",
                        "Adopt max(empirical MAD, median formal noise); empirical scatter includes correlated noise. Tile summaries are unweighted diagnostic distributions, not area fractions.",
                        "No photometric magnitude selection threshold used. Final multi-filter image/epoch plan and validated PSFs remain pending."])
    (a.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    say(json.dumps(summary,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--inventory",type=Path);p.add_argument("--out",type=Path);p.add_argument("--tiles",type=int,default=4);p.add_argument("--proposals",type=int,default=256);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:
        self_test()
    else:
        if not a.inventory or not a.out or not 2<=a.tiles<=8 or a.proposals<128:p.error("Require inventory/out, tiles 2-8, proposals >=128")
        if a.out.exists():p.error("Output already exists; choose a new directory")
        code=0
        try:
            self_test()
            main(a)
        except Exception:
            traceback.print_exc()
            code=1
            a.out.mkdir(parents=True,exist_ok=True)
            (a.out/"failure.txt").write_text(traceback.format_exc())
        finally:
            sys.stdout.flush();sys.stderr.flush()
            target=a.out/"review_completeness01a.zip"
            with zipfile.ZipFile(target,"w",zipfile.ZIP_DEFLATED) as z:
                for f in sorted(a.out.iterdir()):
                    if f.is_file() and (f.suffix in {".csv",".json",".png",".txt"} or f.name.endswith(".csv.gz")):
                        z.write(f,f.name)
                log=Path(str(a.out)+".log")
                if log.is_file():z.write(log,"run.log")
            say("REVIEW_ZIP="+str(target))
        raise SystemExit(code)
