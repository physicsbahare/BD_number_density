"""Dave 125: reuse the frozen whole-field SExtractor/PSFEx catalog.
Preserve every v13 ID, no automatic exclusions. Additional native-pixel
PSF-vs-spike diagnostics on original bkgsub mosaic. No new extraction.
PSF fitting helpers copied unchanged from Brown_dwarf_search snapshot
20261206T094534Z/payload/scripts/bd_step02c_psf_validation.py.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import shift as ndi_shift
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from .compare_original_v13_mosaic import image_hdu
from . import local_pm_sensitivity as p1
STAMP_SIZE=61
ROOT=Path("/mnt/E_202/JWST/Zhenkai")
SIDE=Path.home()/"projects/F444W_morphology_SPATIAL_v31/v13_ID_morphology_ALL_3M.csv"
EXPECTED_SHA="4128cb60de07de5f92713869aeddff9ef81bd30a42dd9f9723996e42c7e3ba7f"
def mad_sigma(v):
    v = np.asarray(v, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) < 20:
        return np.nan
    return float(1.4826 * np.median(np.abs(v - np.median(v))))


def fwhm_section(a, axis, peak_y, peak_x):
    sec = np.asarray(a[peak_y, :] if axis == 'x' else a[:, peak_x], float)
    center = peak_x if axis == 'x' else peak_y
    half = 0.5 * sec[center]
    # Nearest half-max crossings around actual peak. Sub-pixel linear interpolation.
    left, right = np.nan, np.nan
    for i in range(center - 1, 0, -1):
        if sec[i] <= half < sec[i+1]:
            left = i + (half - sec[i]) / (sec[i+1] - sec[i])
            break
    for i in range(center + 1, len(sec)):
        if sec[i] <= half < sec[i-1]:
            right = i-1 + (sec[i-1] - half)/(sec[i-1] - sec[i])
            break
    return float(right-left) if np.isfinite(left) and np.isfinite(right) else np.nan


def load_psf(path):
    with fits.open(path, memmap=False) as h:
        a = np.asarray(h[0].data, dtype=np.float64)
    if a.shape != (201, 201) or not np.all(np.isfinite(a)) or not a.max() > 0:
        raise ValueError(f'Unexpected PSF dimensions/content: {a.shape}')
    peak_y, peak_x = np.unravel_index(int(np.nanargmax(a)), a.shape)
    if abs(peak_x-100) > 3 or abs(peak_y-100) > 3:
        raise ValueError(f'PSF peak is far from file center: {(peak_x,peak_y)}; stop and inspect.')
    crop = a[70:131, 70:131].copy()
    if crop.shape != (STAMP_SIZE, STAMP_SIZE):
        raise AssertionError('PSF crop failure')
    psf_info = {
        'path': str(path), 'file_shape': list(a.shape), 'file_sum': float(a.sum()),
        'stamp_sum': float(crop.sum()), 'peak_xy_0based': [int(peak_x), int(peak_y)],
        'fwhm_x_pixels': fwhm_section(a, 'x', peak_y, peak_x),
        'fwhm_y_pixels': fwhm_section(a, 'y', peak_y, peak_x),
        'fwhm_x_arcsec_if_native': 0.03*fwhm_section(a, 'x', peak_y, peak_x),
        'fwhm_y_arcsec_if_native': 0.03*fwhm_section(a, 'y', peak_y, peak_x),
    }
    return crop, psf_info


def shifted_model(crop, dx, dy):
    # Shifts are in detector/pixel coordinates.  No smoothing augmentation.
    return ndi_shift(crop, shift=(float(dy), float(dx)), order=3,
                     mode='constant', cval=0.0, prefilter=True)


def fit_one(stamp, crop, dx_catalog, dy_catalog):
    image = np.asarray(stamp, dtype=np.float64)
    yy, xx = np.indices(image.shape, dtype=float)
    center_x, center_y = 30.0+dx_catalog, 30.0+dy_catalog
    rr = np.hypot(xx-center_x, yy-center_y)
    outer = (rr >= 19) & (rr <= 28) & np.isfinite(image)
    sigma = mad_sigma(image[outer])
    if not np.isfinite(sigma) or sigma <= 0:
        return {'status': 'bad_background'} , None
    region = (rr <= 13) & np.isfinite(image)
    if region.sum() < 400:
        return {'status': 'missing_central_pixels'}, None
    obs = image[region]

    def lsq(x, include_arrays=False):
        p = shifted_model(crop, x[0], x[1])
        t = p[region]
        design = np.column_stack([t, np.ones(t.size)])
        amp, sky = np.linalg.lstsq(design, obs, rcond=None)[0]
        model = amp*p + sky
        resid = obs - model[region]
        obj = float(np.mean(resid**2))
        if include_arrays:
            return obj, float(amp), float(sky), model
        return obj

    bounds = [(float(dx_catalog)-1.2, float(dx_catalog)+1.2),
              (float(dy_catalog)-1.2, float(dy_catalog)+1.2)]
    fit = minimize(lsq, [float(dx_catalog), float(dy_catalog)],
                   method='Powell', bounds=bounds,
                   options={'maxiter':45, 'maxfev':450, 'xtol':0.002, 'ftol':1e-6})
    objective, amp, sky, model = lsq(fit.x, include_arrays=True)
    resid = image-model
    r0 = np.hypot(xx-(30.0+fit.x[0]), yy-(30.0+fit.x[1]))
    core = r0 <= 4
    allfit = r0 <= 13
    sum_obs = float(np.sum((image-sky)[allfit & np.isfinite(image)]))
    sum_model = float(np.sum((model-sky)[allfit]))
    data_frac = float(np.sum((image-sky)[core & np.isfinite(image)])/sum_obs) if sum_obs>0 else np.nan
    psf_frac = float(np.sum((model-sky)[core])/sum_model) if sum_model>0 else np.nan
    dxy = float(np.hypot(fit.x[0]-dx_catalog, fit.x[1]-dy_catalog))
    res_rms = float(np.sqrt(objective))
    stats = {
        'status':'ok' if amp>0 and np.isfinite(objective) else 'nonpositive_amplitude',
        'fit_amp_MJy_sr_pixels_if_native': amp,
        'fit_background_MJy_sr': sky,
        'fit_dx_pix': float(fit.x[0]), 'fit_dy_pix':float(fit.x[1]),
        'fitted_minus_catalog_centroid_pix':dxy,
        'hit_centroid_search_boundary': bool(abs(fit.x[0]-dx_catalog)>1.15 or abs(fit.x[1]-dy_catalog)>1.15),
        'rms_residual_over_local_mad':res_rms/sigma,
        'local_mad_MJy_sr':sigma,
        'core_fraction_observed':data_frac,
        'core_fraction_model':psf_frac,
        'core_fraction_difference':data_frac-psf_frac,
        'fit_optimizer_success':bool(fit.success),
    }
    return stats, (image, model, resid)



def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(4*1024**2),b""):h.update(b)
    return h.hexdigest()
def unique_file(root,name):
    paths=sorted({p.resolve() for p in root.rglob(name) if p.is_file()})
    if len(paths)!=1:raise ValueError(f"Expected exactly one {name}: {paths}")
    return paths[0]
def stamp(h,w,ra,dec):
    x,y=w.all_world2pix(float(ra),float(dec),0)
    if not np.isfinite([x,y]).all():raise ValueError("Invalid WCS")
    ix,iy=int(round(float(x))),int(round(float(y)))
    if ix<30 or iy<30 or ix+31>h.shape[1] or iy+31>h.shape[0]:raise ValueError("Mosaic edge")
    z=np.asarray(h.section[iy-30:iy+31,ix-30:ix+31],float)
    if z.shape!=(61,61):raise ValueError("Unexpected cutout")
    return z,float(x)-ix,float(y)-iy
def aligned_weight(h,w,wh,ww,ra,dec):
    """Sample the WHT mask at each SCI pixel center via the two WCSs.
    Nearest neighbor preserves mask validity; no SCI resampling.
    Read only the required small rectangular FITS section.
    """
    x,y=w.all_world2pix(float(ra),float(dec),0)
    ix,iy=int(round(float(x))),int(round(float(y)))
    yy,xx=np.mgrid[iy-30:iy+31,ix-30:ix+31]
    lon,lat=w.all_pix2world(xx,yy,0)
    u,v=ww.all_world2pix(lon,lat,0)
    if not np.isfinite(u).all() or not np.isfinite(v).all():
        raise ValueError("Nonfinite SCI-to-WHT mapping")
    delta=np.hypot(u-xx,v-yy)
    ui,vi=np.rint(u).astype(int),np.rint(v).astype(int)
    x0,x1=int(ui.min()),int(ui.max())+1
    y0,y1=int(vi.min()),int(vi.max())+1
    if min(x0,y0)<0 or x1>wh.shape[1] or y1>wh.shape[0]:
        raise ValueError("WHT mapping outside image")
    if x1-x0>125 or y1-y0>125:raise ValueError("Unexpected WHT local distortion")
    patch=np.asarray(wh.section[y0:y1,x0:x1],float)
    wt=patch[vi-y0,ui-x0]
    return wt,dict(wht_dx_center_pix=float(u[30,30]-xx[30,30]),
        wht_dy_center_pix=float(v[30,30]-yy[30,30]),
        wht_offset_max_pix=float(delta.max()),
        wht_remapped_fraction=float(((ui!=xx)|(vi!=yy)).mean()),
        wht_valid_fraction=float((np.isfinite(wt)&(wt>0)).mean()))

def self_test():
    from astropy.wcs import WCS
    w=WCS(naxis=2);w.wcs.crpix=[101.,101.];w.wcs.crval=[150.,2.]
    w.wcs.cdelt=[-.03/3600,.03/3600];w.wcs.ctype=["RA---TAN","DEC--TAN"]
    ww=w.deepcopy();ww.wcs.crpix += [1.2,-.2]
    yy,xx=np.indices((201,201))
    # ImageHDU.section requires a file-backed HDU. Exercise the same
    # on-disk section-reading path used for the real science mosaics.
    from tempfile import TemporaryDirectory
    data=(1000*yy+xx).astype(float)
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/"wht_test.fits"
        fits.PrimaryHDU(data).writeto(path)
        with fits.open(path,memmap=True,lazy_load_hdus=True) as hdul:
            h=hdul[0]
            wt,info=aligned_weight(h,w,h,ww,150.,2.)
            assert wt.shape==(61,61) and np.array_equal(wt,data[70:131,71:132])
            assert np.isclose(info["wht_dx_center_pix"],1.2,atol=1e-5)
            assert np.isclose(info["wht_dy_center_pix"],-.2,atol=1e-5)
            assert info["wht_remapped_fraction"]==1.
            wt,info=aligned_weight(h,w,h,w,150.,2.)
            assert np.array_equal(wt,data[70:131,70:131])
    print("SCI-to-WHT mapping self-test passed",flush=True)

def run(a):
    a.out.mkdir(parents=True,exist_ok=True)
    cat=pd.read_csv(p1.HERE/"results/v13_epoch_candidate_photometry_fixture_20261031.csv")
    if len(cat)!=125 or cat.candidate_id.nunique()!=125:raise ValueError("Wrong Dave sample")
    expected=set(cat.candidate_id)
    if not a.sidecar.is_file():raise FileNotFoundError(a.sidecar)
    digest=sha(a.sidecar)
    if digest!=EXPECTED_SHA:raise ValueError("Frozen morphology sidecar checksum differs; inspect provenance before using")
    header=pd.read_csv(a.sidecar,nrows=0).columns.tolist()
    idcols=[c for c in header if c.lower() in ("v13_id","id","candidate_id")]
    if len(idcols)!=1:raise ValueError(f"Ambiguous ID column {idcols}; header {header}")
    key=idcols[0]; parts=[]; n=0
    for c in pd.read_csv(a.sidecar,chunksize=100000,low_memory=False):
        n+=len(c);i=pd.to_numeric(c[key],errors="coerce")
        parts.append(c.loc[i.isin(expected)].copy())
    side=pd.concat(parts,ignore_index=True).rename(columns={key:"candidate_id"})
    if n!=3280023 or len(side)!=125 or side.candidate_id.nunique()!=125 or set(side.candidate_id)!=expected:
        raise ValueError("Sidecar roster/row mismatch")
    if "match_status" not in side:raise ValueError("Missing match_status")
    side.to_csv(a.out/"original_sextractor_125.csv",index=False)
    joined=cat.merge(side,on="candidate_id",how="left",validate="one_to_one",suffixes=("_v13","_sex"))
    # Prior fixed morphology lines are diagnostics, not automatic cuts.
    if {"concentration_048_032","MAG_AUTO","CLASS_STAR","FWHM_arcsec"}.issubset(joined.columns):
        m=pd.to_numeric(joined.MAG_AUTO,errors="coerce")
        eligible=joined.match_status.eq("unique")&m.notna()
        for col,val in [("apratio",pd.to_numeric(joined.concentration_048_032,errors="coerce")),
                         ("classstar",pd.to_numeric(joined.CLASS_STAR,errors="coerce")),
                         ("fwhm",pd.to_numeric(joined.FWHM_arcsec,errors="coerce"))]:
            bound={"apratio":1.2858033618,"classstar":-.03*(m-26)+.7710379042,"fwhm":.018*(m-26)+.2376833935}[col]
            ok=val>bound if col=="classstar" else val<bound
            joined["prior_"+col]=np.where(eligible&np.isfinite(val)&(val>0),"", "UNASSESSED")
            sel=joined["prior_"+col].eq("")
            joined.loc[sel,"prior_"+col]=np.where(ok[sel],"PASS","FAIL")
    joined.to_csv(a.out/"dave125_morphology_no_cut.csv",index=False)
    print("SExtractor status",side.match_status.value_counts().to_dict(),flush=True)
    sci=unique_file(a.root,"F444W_psf_matched_F444W_SCI_v13_bkgsub.fits")
    wht=unique_file(a.root,"F444W_psf_matched_F444W_WHT_v13.fits")
    # Preserve the exact PSF path used in the original BD Step 02C.
    psf=a.psf if a.psf is not None else a.root/"F444W_catalog_update"/"psf_F444W_003.fits"
    if not psf.is_file():raise FileNotFoundError(f"Original PSF missing: {psf}; specify --psf explicitly")
    print(f"Using PSF: {psf}",flush=True)
    crop,psfinfo=load_psf(psf)
    if not all(3<=psfinfo[k]<=10 for k in ("fwhm_x_pixels","fwhm_y_pixels")):
        raise ValueError("PSF sampling not consistent with original BD sanity test")
    diag=[]; panels=[]
    yy,xx=np.indices((61,61))
    with fits.open(sci,memmap=True,lazy_load_hdus=True) as hs,fits.open(wht,memmap=True,lazy_load_hdus=True) as hw:
        h=image_hdu(hs); wh=image_hdu(hw)
        w=WCS(h.header).celestial; ww=WCS(wh.header).celestial
        if h.shape!=(115593,109890) or wh.shape!=h.shape or h.header.get("BUNIT","").strip()!="MJy/sr":raise ValueError("Original mosaic identity")
        from astropy.wcs.utils import proj_plane_pixel_scales
        if not np.allclose(proj_plane_pixel_scales(w)*3600,.03,atol=1e-5):raise ValueError("Mosaic pixel scale")
        for row in cat.itertuples(index=False):
            entry=dict(candidate_id=int(row.candidate_id),mag_F444W=row.mag_F444W)
            try:
                im,dx,dy=stamp(h,w,row.ra_deg,row.dec_deg)
                wt,alignment=aligned_weight(h,w,wh,ww,row.ra_deg,row.dec_deg)
                entry.update(alignment)
                im=np.where(np.isfinite(wt)&(wt>0),im,np.nan)
                stats,panel=fit_one(im,crop,dx,dy);entry.update(stats)
                if panel is not None:
                    obs,model,res=panel; bg=stats["fit_background_MJy_sr"]
                    rr=np.hypot(xx-(30+dx),yy-(30+dy))
                    core=(rr<=4)&np.isfinite(im)
                    region=(rr<=10)&np.isfinite(im)
                    signal=np.maximum(obs-bg,0.)
                    pred=np.maximum(model-bg,0.)
                    total=signal[region].sum();pt=pred[region].sum()
                    entry["peak_fraction_r10"]=float(signal[core].max()/total) if total>0 else np.nan
                    entry["psf_peak_fraction_r10"]=float(pred[core].max()/pt) if pt>0 else np.nan
                    entry["peak_fraction_excess"]=entry["peak_fraction_r10"]-entry["psf_peak_fraction_r10"]
                    # Compare residual to a single pixel + constant model at
                    # the brightest central pixel, same fitting region.
                    fitreg=(rr<=13)&np.isfinite(im)
                    pk=np.unravel_index(np.nanargmax(np.where(core,im,np.nan)),im.shape)
                    impulse=np.zeros(im.shape);impulse[pk]=1
                    X=np.c_[impulse[fitreg],np.ones(fitreg.sum())]
                    co=np.linalg.lstsq(X,im[fitreg],rcond=None)[0]
                    rss_spike=float(np.sum((im[fitreg]-X@co)**2))
                    rss_psf=float(np.sum(res[fitreg]**2))
                    entry.update(rss_spike=rss_spike,rss_psf=rss_psf,
                        spike_beats_psf=bool(rss_spike<rss_psf),spike_amplitude=float(co[0]))
                    sigma=stats["local_mad_MJy_sr"]
                    panels.append((entry["candidate_id"],(obs-bg)/sigma,(model-bg)/sigma,res/sigma))
            except Exception as exc:entry.update(status="UNKNOWN",reason=repr(exc))
            diag.append(entry)
            print("MORPH",entry["candidate_id"],entry.get("status"),flush=True)
    d=pd.DataFrame(diag);d.to_csv(a.out/"native_psf_spike_diagnostics.csv",index=False)
    final=joined.merge(d,on="candidate_id",validate="one_to_one",suffixes=("","_native"))
    final.to_csv(a.out/"dave125_combined_review_NO_CUT.csv",index=False)
    for start in range(0,len(panels),10):
        part=panels[start:start+10];fig,axs=plt.subplots(len(part),3,figsize=(9,2.4*len(part)),squeeze=False)
        for ax,(cid,*images) in zip(axs,part):
            for v,z,label in zip(ax,images,("Observed","PSF","Residual")):
                v.imshow(np.arcsinh(z[15:46,15:46]),origin="lower",cmap="gray",interpolation="nearest",vmin=np.arcsinh(-3),vmax=np.arcsinh(15))
                v.set_title(f"{cid} {label}",fontsize=9);v.set_xticks([]);v.set_yticks([])
        fig.tight_layout();fig.savefig(a.out/f"native_gallery_{start//10+1:02}.png",dpi=130);plt.close(fig)
    report=dict(n_original=125,sidecar_sha256=digest,match_counts=side.match_status.value_counts().to_dict(),
        native_fit_status=d.status.value_counts().to_dict(),psf=psfinfo,
        spike_better_count=int(d.get("spike_beats_psf",pd.Series(dtype=bool)).eq(True).sum()),
        notes=["All original IDs retained. Unmatched is not equivalent to artifact.",
        "PSF/spike residual comparison is descriptive, not calibrated classification; correlated noise and blends matter.",
        "No new morphology cuts, no source removal. Reuse frozen SExtractor and PSFEx; prior lines only diagnostics.",
        "WHT validity mask mapped to native SCI pixel centers via both WCSs, nearest-neighbor only; no SCI resampling."])
    (a.out/"summary.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT);p.add_argument("--sidecar",type=Path,default=SIDE)
    p.add_argument("--psf",type=Path,default=None,help="Explicit PSF file; defaults to original BD Step 02C path under --root")
    p.add_argument("--out",type=Path,default=Path.home()/"Dave125_morphology_audit")
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    self_test()
    if not a.self_test:run(a)
