"""Dave125 local conditional astrometric sensitivity, using actual JWST CAL ERR/DQ.

This is a pilot sensitivity model, NOT measured motions or injection-calibrated
completeness. Uses frozen PUBLIC MAST metadata and the local v13 WHT map.
Download only relevant observation-level i2d or detector CAL files, one at a time; cache samples.
Run from repo root. See --help. No changes to input data.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from urllib.parse import quote

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from shapely import contains_xy, STRtree
from shapely.ops import unary_union
from .exact_geometry import (compute, polygon_region, lambert, bands,
                             RA0, SIN_DEC0, COS_DEC0, DEG2_PER_SR)

HERE = Path(__file__).resolve().parent
ROOT = Path("/mnt/E_202/JWST")
ZK = ROOT/"Zhenkai"
FWHM = {"F356W":115., "F410M":135., "F444W":145.}  # approximate mas
KNOWN = {387132, 1651050}
EXPOSURE = re.compile(r"^jw\d{11}_\d{5}_\d{5}_nrc[ab](?:long|[1-4])$", re.I)
MOSAIC = re.compile(r"^jw\d{5}-[oc]\d+_t\d+_nircam_[a-z0-9-]+$", re.I)

def say(x):
    print(x, flush=True)

def inv_lambert(x,y):
    rho=np.hypot(x,y)
    c=2*np.arcsin(np.minimum(rho/2,1))
    s=np.divide(np.sin(c),rho,out=np.ones_like(rho),where=rho!=0)
    dec=np.arcsin(np.cos(c)*SIN_DEC0+y*s*COS_DEC0)
    ra=RA0+np.arctan2(x*s,np.cos(c)*COS_DEC0-y*s*SIN_DEC0)
    return np.rad2deg(ra)%360,np.rad2deg(dec)

def hdu(h, choices):
    for k in choices:
        try:
            a=h[k]
            if a.header.get("NAXIS")==2:
                return a
        except (KeyError,IndexError):
            pass
    raise ValueError("Missing 2D HDU "+str(choices))

def celestial(h,a):
    for hdr in (a.header,h[0].header):
        w=WCS(hdr,relax=True)
        if w.has_celestial:
            return w.celestial
    raise ValueError("Missing celestial WCS")

def wht_sample(wht,sci,ra,dec):
    with fits.open(wht,memmap=True) as h, fits.open(sci,memmap=True) as sh:
        a=hdu(h,["WHT",0,1]); sa=hdu(sh,["SCI",1,0])
        if a.shape!=sa.shape:
            raise ValueError("v13 WHT/SCI shape mismatch")
        sw=celestial(sh,sa)
        try:
            w=celestial(h,a)
        except ValueError:
            w=sw
            say("Using matching v13 SCI WCS for WHT without celestial header")
        ny,nx=a.shape
        xx=np.array([0,nx-1,0,nx-1,(nx-1)/2])
        yy=np.array([0,0,ny-1,ny-1,(ny-1)/2])
        rr,dd=sw.all_pix2world(xx,yy,0)
        x2,y2=w.all_world2pix(rr,dd,0)
        if not np.all(np.isfinite(x2+y2)) or np.max(np.hypot(x2-xx,y2-yy))>.2:
            raise ValueError("v13 WHT/SCI WCS mismatch")
        x,y=w.all_world2pix(ra,dec,0,quiet=True)
        valid=np.isfinite(x+y)&(x>=0)&(x<nx-.5)&(y>=0)&(y<ny-.5)
        out=np.full(len(ra),np.nan)
        ii=np.flatnonzero(valid)
        ix=np.rint(x[ii]).astype(int); iy=np.rint(y[ii]).astype(int)
        order=np.argsort(iy)
        # Read sparse pixels only; do not load a 51 GB map into RAM.
        for b in range(0,len(order),10000):
            jj=order[b:b+10000]
            out[ii[jj]]=a.data[iy[jj],ix[jj]]
        return out

def rows_and_pairs(raw, survey, gap, mode):
    """Select one product family; do not double count CAL and i2d."""
    rows=[]
    for r in raw.itertuples(index=False):
        name=str(r.obs_id).lower()
        if not (EXPOSURE if mode=='cal' else MOSAIC).fullmatch(name):
            continue
        if (str(r.dataRights).upper()!="PUBLIC" or
            str(r.obs_collection).upper()!="JWST" or
            str(r.instrument_name).upper()!="NIRCAM/IMAGE" or
            str(r.dataproduct_type).lower()!="image" or
            str(r.intentType).lower()!="science"):
            continue
        f=bands(r.filters)&set(FWHM)
        if len(f)!=1:
            continue
        t0,t1=float(r.t_min),float(r.t_max)
        if not np.isfinite(t0+t1) or t1<t0 or t1-t0>(1 if mode=='cal' else 30):
            continue
        geom=polygon_region(r.s_region).intersection(survey)
        if geom.is_empty or geom.area<=0:
            continue
        rows.append(dict(obs_id=name,filename=name+("_cal.fits" if mode=="cal" else "_i2d.fits"),band=f.pop(),
                         program=str(r.proposal_id).removesuffix(".0").lstrip("0"),
                         t0=t0,t1=t1,geom=geom,visit=name[:13] if mode=="cal" else name,mode=mode))
    # Exact exposure ID duplicates are not independent measurements.
    rows=list({r["obs_id"]:r for r in rows}.values())
    if not rows:
        raise RuntimeError("No matching CAL/i2d observations in frozen MAST metadata")
    geoms=[r["geom"] for r in rows]
    tree=STRtree(geoms)
    pairs=[]
    for i,r in enumerate(rows):
        if r["program"]!="1727" or r["band"]!="F444W":
            continue
        for j in tree.query(r["geom"],predicate="intersects"):
            j=int(j); s=rows[j]
            if i==j or r["visit"]==s["visit"]:
                continue
            dt=max(s["t0"]-r["t1"],r["t0"]-s["t1"])
            if dt>=gap:
                pairs.append((i,j))
    keep=sorted({i for p in pairs for i in p})
    if not keep:
        raise RuntimeError("No eligible separated reference/second detector exposures")
    return rows,pairs,keep

def local_index(root, cache):
    result={}
    for directory, dirs, files in os.walk(root):
        dirs[:]=[d for d in dirs if d not in {".git","__pycache__"}]
        for name in files:
            if name.lower().endswith(("_cal.fits","_i2d.fits")):
                result.setdefault(name.lower(),Path(directory)/name)
    # Prefer local archive copies over temporary downloads.
    for p in list(cache.glob("*_cal.fits"))+list(cache.glob("*_i2d.fits")):
        result.setdefault(p.name.lower(),p)
    return result

def obtain(r, local, cache, download, reserve_gb):
    name=r["filename"]
    if name in local and local[name].is_file():
        return local[name],False
    target=cache/name
    if target.exists():
        return target,True
    if not download:
        raise FileNotFoundError("Not local; rerun with --download: "+name)
    if shutil.disk_usage(cache).free < reserve_gb*1024**3:
        raise RuntimeError("Scratch free space below reserve; stop downloads")
    url="https://mast.stsci.edu/api/v0.1/Download/file/?uri="+quote("mast:JWST/product/"+name,safe=":/")
    part=target.with_suffix(".part")
    try:
        subprocess.run(["curl","--fail","--location","--retry","3",
                        "--retry-all-errors","--connect-timeout","25",
                        "--max-time","1800","--silent","--show-error",
                        "--output",str(part),url],check=True)
        if part.stat().st_size<1024*1024:
            raise ValueError("Suspiciously small JWST download")
        part.replace(target)
    finally:
        part.unlink(missing_ok=True)
    return target,True

def cal_samples(path,r,ra,dec,idx):
    """Sample CAL with gWCS/DQ, or a dated i2d observation with SCI WCS/WHT."""
    with fits.open(path,memmap=True,lazy_load_hdus=True) as h:
        hdr=h[0].header
        f=str(hdr.get("FILTER","")).upper()
        t0=float(hdr.get("EXPSTART",hdr.get("MJD-BEG",np.nan))); t1=float(hdr.get("EXPEND",hdr.get("MJD-END",np.nan)))
        prog=str(hdr.get("PROGRAM","")).lstrip("0")
        if (f!=r["band"] or prog!=r["program"] or not np.isfinite(t0+t1)
            or t1<t0 or abs(t0-r["t0"])>.1 or abs(t1-r["t1"])>.1):
            raise ValueError("FITS filter/program/date disagrees with frozen metadata")
        er=h["ERR"]; sc=h["SCI"]
        if r["mode"]=="i2d":
            w=celestial(h,sc)
            x,y=w.all_world2pix(ra[idx],dec[idx],0,quiet=True)
            mask=h["WHT"]
        else:
            try:
                from stdatamodels import asdf_in_fits
            except ImportError:
                asdf_in_fits=None
            if asdf_in_fits is not None:
                with asdf_in_fits.open(h) as af:
                    w=af.tree["meta"]["wcs"]
                    x,y=w.invert(ra[idx],dec[idx])
            else:
                try:
                    from stdatamodels.jwst import datamodels
                except ImportError:
                    from jwst import datamodels
                with datamodels.open(str(path)) as dm:
                    x,y=dm.meta.wcs.invert(ra[idx],dec[idx])
            mask=h["DQ"]
        x=np.asarray(x); y=np.asarray(y)
        if er.shape!=mask.shape or er.shape!=sc.shape:
            raise ValueError("SCI/ERR/mask shape mismatch")
        ny,nx=er.shape
        good=np.isfinite(x+y)&(x>=3)&(x<nx-4)&(y>=3)&(y<ny-4)
        ii=idx[good]; ix=np.rint(x[good]).astype(int); iy=np.rint(y[good]).astype(int)
        if not len(ii):
            return ii,np.array([],float)
        if str(sc.header.get("BUNIT","")).strip()!="MJy/sr":
            raise ValueError("Unexpected SCI BUNIT; no silent unit conversion")
        if str(er.header.get("BUNIT","MJy/sr")).strip()!="MJy/sr":
            raise ValueError("Unexpected ERR BUNIT")
        sr=float(sc.header.get("PIXAR_SR",hdr.get("PIXAR_SR",np.nan)))
        if not np.isfinite(sr) or not 0<sr<1e-10:
            raise ValueError("Missing/invalid PIXAR_SR")
        pixmas=np.sqrt(sr)*180/np.pi*3600000
        if not (15<pixmas<100 if r["mode"]=="i2d" else 45<pixmas<80):
            raise ValueError("Unexpected image pixel scale")
        # Per-observation products are not combined with overlapping CAL data.
        # Reject bad central/core pixels; WHT>0 for i2d, DQ mask for CAL.
        try:
            d=mask.data
        except ValueError:
            with fits.open(path,memmap=False) as hh:
                d=np.asarray(hh["DQ" if r["mode"]=="cal" else "WHT"].data)
        if r["mode"]=="cal":
            d=np.asarray(d,dtype=np.uint32)
        e=er.data; im=sc.data
        vals=[]; usable=np.ones(len(ii),bool)
        for dy in (-1,0,1):
            for dx in (-1,0,1):
                xx,yy=ix+dx,iy+dy
                z=e[yy,xx]
                mv=d[yy,xx]
                m=(np.isfinite(mv)&(mv>0)) if r["mode"]=="i2d" else ((mv&31)==0)
                ok=np.isfinite(z)&(z>0)&np.isfinite(im[yy,xx])&m
                usable&=ok
                vals.append(np.where(ok,z,np.nan))
        noise=np.median(np.stack(vals),axis=0)
        # Approximate Gaussian matched-filter noise-equivalent pixel count.
        # Uncorrelated ERR and Gaussian PSF: not empirical PSF photometry.
        neff=4*np.pi*(FWHM[f]/(2.355*pixmas))**2
        sig=noise*np.sqrt(neff)*sr*1e12
        good=usable&np.isfinite(sig)&(sig>0)
        return ii[good],sig[good]

def digest_grid(ra,dec,args):
    h=hashlib.sha256()
    h.update(np.asarray(ra,dtype="<f8").tobytes())
    h.update(np.asarray(dec,dtype="<f8").tobytes())
    h.update(Path(__file__).read_bytes())
    return h.hexdigest()[:20]

def build_groups(rows,keep,pairs,samples,n):
    groups={}
    for i in keep:
        r=rows[i]
        k=(r["program"],r["visit"],r["band"])
        if k not in groups:
            groups[k]={"iv":np.zeros(n,np.float64),"t0":r["t0"],"t1":r["t1"],
                       "band":r["band"],"program":r["program"],"visit":r["visit"]}
        g=groups[k]
        g["t0"]=min(g["t0"],r["t0"]); g["t1"]=max(g["t1"],r["t1"])
        if i in samples:
            ix,err=samples[i]
            g["iv"][ix]+=1/err**2
    # Keep only geometrically eligible group pairs. Use conservative group gaps.
    gp=set()
    for i,j in pairs:
        a,b=rows[i],rows[j]
        ka=(a["program"],a["visit"],a["band"])
        kb=(b["program"],b["visit"],b["band"])
        if ka!=kb:
            gp.add((ka,kb))
    return groups,sorted(gp)

def evaluate(groups,pairs,n,mag,ratio,floor,snr_min,gap,noise_scale):
    """Best conditional 5-sigma sensitivity across visit pairs, mas/yr.
    Direction-independent isotropic approximation, no parallax separation."""
    f444=10**((23.9-mag)/2.5)
    best=np.full(n,np.inf)
    valid=np.zeros(n,bool)
    for ka,kb in pairs:
        a,b=groups[ka],groups[kb]
        dt=max(a["t0"]-b["t1"],b["t0"]-a["t1"])
        if dt<gap:
            continue
        fa=f444*(1 if a["band"]=="F444W" else ratio)
        fb=f444*(1 if b["band"]=="F444W" else ratio)
        sa=fa*np.sqrt(a["iv"])/noise_scale
        sb=fb*np.sqrt(b["iv"])/noise_scale
        ok=(sa>=snr_min)&(sb>=snr_min)
        if not np.any(ok):
            continue
        valid|=ok
        ca=FWHM[a["band"]]/(2.355*sa[ok])
        cb=FWHM[b["band"]]/(2.355*sb[ok])
        # floor per visit, independent; not fitted from sky controls yet.
        lim=5*np.sqrt(ca**2+cb**2+2*floor**2)/(dt/365.25)
        best[ok]=np.minimum(best[ok],lim)
    return best,valid

def self_test():
    x,y=lambert(np.array([150.12,149.9]),np.array([2.2,2.5]))
    a,b=inv_lambert(x,y)
    assert np.allclose(a,[150.12,149.9],atol=1e-9)
    assert np.allclose(b,[2.2,2.5],atol=1e-9)
    g={"a":{"t0":60000,"t1":60000,"band":"F444W","iv":np.array([1e6,0])},
       "b":{"t0":60730,"t1":60730,"band":"F356W","iv":np.array([1e6,1e6])}}
    lim,ok=evaluate(g,[("a","b")],2,26.2,.3,10,5,365,1)
    assert ok.tolist()==[True,False] and np.isfinite(lim[0]) and np.isinf(lim[1])
    assert lim[0]>5*np.sqrt(200)/(730/365.25)
    say("Synthetic projection and conditional sensitivity tests passed")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--wht",type=Path,default=ZK/"F444W_psf_matched_F444W_WHT_v13.fits")
    p.add_argument("--sci",type=Path,default=ZK/"F444W_psf_matched_F444W_SCI_v13.fits")
    p.add_argument("--metadata",type=Path,default=HERE/"results/mast_observations.csv")
    p.add_argument("--candidates",type=Path,default=HERE/"dave125_positions.csv")
    p.add_argument("--out",type=Path,default=Path("local_results/dave125_pm_sensitivity"))
    p.add_argument("--cache",type=Path,default=None)
    p.add_argument("--step-arcsec",type=float,default=12)
    p.add_argument("--baseline-days",type=float,default=365)
    p.add_argument("--product-mode",choices=["i2d","cal"],default="i2d",help="i2d observation-level products cover more of frozen MAST geometry; CAL is an independent audit")
    p.add_argument("--download",action="store_true")
    p.add_argument("--keep-downloads",action="store_true")
    p.add_argument("--reserve-gb",type=float,default=10)
    p.add_argument("--max-new-downloads",type=int,default=0,help="0 = no count cap")
    p.add_argument("--inventory-only",action="store_true")
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    self_test()
    if a.self_test:
        return
    if a.step_arcsec<2 or a.baseline_days<1:
        p.error("step >=2 arcsec and baseline >=1 day")
    out=a.out.resolve(); out.mkdir(parents=True,exist_ok=True)
    cache=(a.cache or out/"cache").resolve(); cache.mkdir(parents=True,exist_ok=True)
    for f in (a.wht,a.sci,a.metadata,a.candidates):
        if not f.is_file():
            raise FileNotFoundError(f)
    raw=pd.read_csv(a.metadata)
    cand=pd.read_csv(a.candidates)
    geo,mem,survey,masks=compute(raw,cand,baselines=(int(a.baseline_days),),return_masks=True)
    mask=masks[str(int(a.baseline_days))]["f444w_plus_red"]
    mem.to_csv(out/"geometric_membership.csv",index=False)
    (out/"geometric_summary.json").write_text(json.dumps(geo,indent=2))
    rows,pairs,keep=rows_and_pairs(raw,survey,a.baseline_days,a.product_mode)
    planned_mask=unary_union([rows[i]["geom"].intersection(rows[j]["geom"]) for i,j in pairs])
    planned_area=float(planned_mask.area*DEG2_PER_SR)
    plan=pd.DataFrame([{k:v for k,v in rows[i].items() if k!="geom"} for i in keep])
    local=local_index(a.root,cache)
    plan["local"]=plan.filename.isin(local)
    plan.to_csv(out/"exposure_download_plan.csv",index=False)
    programs=plan.groupby(["program","band"]).agg(exposures=("filename","size"),
        first_mjd=("t0","min"),last_mjd=("t1","max")).reset_index()
    programs.to_csv(out/"program_inventory.csv",index=False)
    # Referee-facing geometric coverage by SECOND program/filter, not
    # summed across overlapping programs. Actual dates are in the plan.
    from astropy.time import Time
    cx0,cy0=lambert(cand.ra_deg.to_numpy(),cand.dec_deg.to_numpy())
    second={}
    for i,j in pairs:
        b=rows[j]
        key=(b["program"],b["band"])
        second.setdefault(key,[]).append((i,j))
    program_cover=[]
    for (program,band), pp in sorted(second.items()):
        geom=unary_union([rows[i]["geom"].intersection(rows[j]["geom"]) for i,j in pp])
        members=contains_xy(geom,cx0,cy0)
        ss=[rows[j] for j in sorted({j for i,j in pp})]
        tmin=min(r["t0"] for r in ss); tmax=max(r["t1"] for r in ss)
        program_cover.append({"second_program":program,"second_filter":band,
            "first_date_utc":Time(tmin,format="mjd").isot,
            "last_date_utc":Time(tmax,format="mjd").isot,
            "area_deg2":geom.area*DEG2_PER_SR,"geometric_candidates":int(members.sum()),
            "candidate_ids":";".join(str(v) for v in cand.candidate_id[members])})
    pd.DataFrame(program_cover).to_csv(out/"program_geometric_coverage.csv",index=False)
    say("Product plan: "+str(len(plan))+" "+a.product_mode+" files; local "+str(int(plan.local.sum())))
    say("Eligible product-pair geometric area: %.6f deg2 (all-red archive mask %.6f deg2)"%(planned_area,mask.area*DEG2_PER_SR))
    say(programs.to_string(index=False))
    if a.inventory_only:
        return
    step=np.deg2rad(a.step_arcsec/3600)
    xmin,ymin,xmax,ymax=survey.bounds
    xx,yy=np.meshgrid(np.arange(xmin+step/2,xmax,step),np.arange(ymin+step/2,ymax,step))
    x=xx.ravel(); y=yy.ravel()
    inside=contains_xy(survey,x,y)
    x,y=x[inside],y[inside]
    ra,dec=inv_lambert(x,y)
    ng=len(ra); cx,cy=lambert(cand.ra_deg.to_numpy(),cand.dec_deg.to_numpy())
    x=np.r_[x,cx]; y=np.r_[y,cy]
    ra=np.r_[ra,cand.ra_deg.to_numpy()]; dec=np.r_[dec,cand.dec_deg.to_numpy()]
    wht=wht_sample(a.wht,a.sci,ra,dec)
    valid_wht=np.isfinite(wht)&(wht>0)
    geometric=contains_xy(mask,x,y)&valid_wht
    area=step**2*DEG2_PER_SR
    base_area=valid_wht[:ng].sum()*area
    if not .45<base_area<.57 or not np.all(valid_wht[ng:]):
        raise RuntimeError("Reference grid/125 WHT check failed; inspect WCS and inputs")
    say("Sampled reference WHT area: %.6f deg2; geometric overlap %.3f%%" %
        (base_area,100*geometric[:ng].sum()*area/base_area))
    pd.DataFrame({"ra_deg":ra[:ng],"dec_deg":dec[:ng],"wht":wht[:ng],
                  "in_geometry":geometric[:ng]}).to_csv(out/"reference_grid.csv.gz",index=False)
    signature=digest_grid(ra,dec,a)
    samples={}; audit=[]; new_downloads=0
    for seq,i in enumerate(keep,1):
        r=rows[i]; fp=cache/(r["obs_id"]+"_"+signature+".npz")
        status=""; reason=""; num=0
        try:
            if fp.is_file():
                with np.load(fp,allow_pickle=False) as z:
                    ix=z["ix"]; err=z["err"]
                status="CACHED"
            else:
                idx=np.flatnonzero(valid_wht&contains_xy(r["geom"],x,y))
                if not len(idx):
                    ix=np.array([],int); err=np.array([],float)
                    status="NO_GRID_POINTS"
                else:
                    if (r["filename"] not in local and not (cache/r["filename"]).exists()
                        and a.max_new_downloads and new_downloads>=a.max_new_downloads):
                        raise RuntimeError("Download count cap reached; rerun to resume")
                    path,owned=obtain(r,local,cache,a.download,a.reserve_gb)
                    if owned and r["filename"] not in local:
                        new_downloads+=1
                    ix,err=cal_samples(path,r,ra,dec,idx)
                    status="PROCESSED"
                    # Atomic per-exposure cache: safe restart on interruption.
                    tmp=fp.with_suffix(".tmp")
                    with tmp.open("wb") as fo:
                        np.savez_compressed(fo,ix=ix,err=err)
                    tmp.replace(fp)
                    if not a.keep_downloads and path.parent==cache:
                        path.unlink(missing_ok=True)
                if status=="NO_GRID_POINTS":
                    np.savez_compressed(fp,ix=ix,err=err)
            if len(ix)!=len(err) or np.any(ix<0) or np.any(ix>=len(ra)) or np.any(~np.isfinite(err)) or np.any(err<=0):
                raise ValueError("Invalid cached samples")
            samples[i]=(ix,err); num=len(ix)
        except Exception as exc:
            status="FAILED"; reason=str(exc)
        audit.append({"filename":r["filename"],"program":r["program"],"band":r["band"],
                      "visit":r["visit"],"status":status,"n_samples":num,"reason":reason})
        pd.DataFrame(audit).to_csv(out/"exposure_processing.csv",index=False)
        say("[%d/%d] %s %s n=%d %s"%(seq,len(keep),r["filename"],status,num,reason))
    groups,gp=build_groups(rows,keep,pairs,samples,len(ra))
    complete=not any(z["status"]=="FAILED" for z in audit)
    report={"status":"CONDITIONAL_PROXY_COMPLETE_INPUTS" if complete else "PARTIAL_INPUTS_DO_NOT_QUOTE",
            "grid_arcsec":a.step_arcsec,"reference_wht_area_deg2":base_area,
            "geometric_area_deg2":float(geometric[:ng].sum()*area),
            "geometric_candidate_count":int(geometric[ng:].sum()),
            "planned_exposures":len(keep),"processed_or_cached":len(samples),
            "failed_exposures":sum(z["status"]=="FAILED" for z in audit),
            "grid_signature":signature,"product_mode":a.product_mode,
            "planned_product_pair_area_deg2":planned_area,
            "planned_product_pair_wht_area_deg2":float((contains_xy(planned_mask,x[:ng],y[:ng])&valid_wht[:ng]).sum()*area),
            "scenarios":[],
            "warnings":["Conditional sensitivity to apparent displacement, not intrinsic proper motion or confirmed BD fraction.",
                "Gaussian PSF/ERR approximation, assumed cross-filter colors, independent detector ERR, and assumed registration floor.",
                "No injection recovery, empirical local registration, blending, population velocities, or parallax modeling yet.",
                "Frozen public MAST exposure metadata; F277W excluded from sensitivity because these are F277W dropouts.",
                "CAL visit-level inverse-variance approximation; i2d observation products evaluated independently, not coadded with each other; missing products lower modeled coverage.",
                "Geometric mask includes F277W; sensitivity uses actual F356W/F410M/F444W only.",
                "Area denominator WHT-positive, not full photometric selection completeness.",
                "Repeat at finer grid and empirically calibrate before manuscript use."]}
    grid=pd.DataFrame({"ra_deg":ra[:ng],"dec_deg":dec[:ng],"wht":wht[:ng],
                       "geometric":geometric[:ng]})
    ct=cand.copy()
    ct["wht"]=wht[ng:]; ct["geometric"]=geometric[ng:]
    for mag in (25.2,26.2):
        for ratio in (.1,.3,1.0):
            for floor in (10.,20.):
                for scale in (1.,1.5):
                    key="m%s_r%s_floor%s_noise%s"%(mag,ratio,int(floor),scale)
                    lim,ok=evaluate(groups,gp,len(ra),mag,ratio,floor,5,a.baseline_days,scale)
                    ok&=valid_wht
                    lim[~ok]=np.inf
                    s={"scenario":key,"m444":mag,"f356_or_f410_over_f444":ratio,
                       "per_visit_floor_mas":floor,"noise_multiplier":scale,
                       "two_visit_snr5_area_fraction":float(ok[:ng].sum()*area/base_area),
                       "two_visit_snr5_candidates":int(ok[ng:].sum())}
                    for mu in (20,50,100):
                        good=lim<=mu
                        s["area_fraction_mu"+str(mu)]=float(good[:ng].sum()*area/base_area)
                        s["candidate_count_mu"+str(mu)]=int(good[ng:].sum())
                        s["known_movers_inside_mu"+str(mu)]=[int(v) for v in cand.candidate_id[good[ng:]] if v in KNOWN]
                    report["scenarios"].append(s)
                    ct[key+"_mu5_masyr"]=np.where(np.isfinite(lim[ng:]),lim[ng:],np.nan)
                    if (mag,ratio,floor,scale)==(26.2,.3,10.,1.5):
                        grid["fiducial_mu5_masyr"]=np.where(np.isfinite(lim[:ng]),lim[:ng],np.nan)
    ct.to_csv(out/"candidate_sensitivity.csv",index=False)
    grid.to_csv(out/"sensitivity_grid.csv.gz",index=False)
    pd.DataFrame(report["scenarios"]).to_csv(out/"sensitivity_scenarios.csv",index=False)
    (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(8,7))
        g=grid.loc[grid.wht>0]
        ax.scatter(g.ra_deg,g.dec_deg,s=2,c=".85",label="v13 WHT>0")
        z=g[g.geometric]
        ax.scatter(z.ra_deg,z.dec_deg,s=2,c="#6baed6",label="Geometric overlap")
        z=g[g.fiducial_mu5_masyr<=50]
        ax.scatter(z.ra_deg,z.dec_deg,s=2,c="#238b45",label="Conditional 50 mas/yr")
        ax.scatter(ct.ra_deg,ct.dec_deg,s=10,facecolors="none",edgecolors="k",label="Dave125")
        z=ct[ct.candidate_id.isin(KNOWN)]
        ax.scatter(z.ra_deg,z.dec_deg,s=55,c="red",marker="*",label="Two reported movers")
        ax.set(xlabel="RA (deg)",ylabel="Dec (deg)",title="Conditional PM sensitivity (not completeness)")
        ax.invert_xaxis(); ax.set_aspect("equal"); ax.legend(loc="best",fontsize=8)
        fig.tight_layout(); fig.savefig(out/"conditional_pm_map.png",dpi=180); plt.close(fig)
    except Exception as exc:
        say("Plot failed (numeric outputs retained): "+str(exc))
    say("Finished: "+report["status"]+"; "+str(out/"summary.json"))
    if not complete:
        raise SystemExit(2)

if __name__=="__main__":
    main()
