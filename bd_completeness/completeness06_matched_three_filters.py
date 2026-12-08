#!/usr/bin/env python3
"""Matched Dave125 three-filter experiment, frozen 05A locations and spectra.
No morphology cuts; no new area sample. Separate fixed-reference coverage,
missing inputs, calibration, matched common-support and all-roster recovery.
All output is private/local. Only code belongs in Git.
"""
import argparse, hashlib, json, math, shutil, sys, time, traceback, zipfile
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
from astropy.io import fits
from shapely import contains_xy
from pm_footprint import empirical_pm_recovery as s2
from pm_footprint import refine_pm_recovery as s3
from pm_footprint import audit_red_pm_recovery as s4
from pm_footprint import local_pm_sensitivity as p1
from completeness05a_physical_injection import detect, MUS
from completeness05b_f410m_field import download

BANDS=("F444W","F356W","F410M")
SEED=20261212
PLAN_SHA="3682f052c7aa7c6cdc3d8dee1c5067ae87d1d09ca7b95c5c4dddf00954b15ef5"
SPECTRA_SHA="d69f60cb51ad714f07f387bd109327d7aa7679846580e6c2aba7835c21c84c5f"
GAIA_COLS=["source_id","ra","dec","pmra","pmdec","phot_g_mean_mag","ruwe","parallax_over_error","astrometric_params_solved"]
def need(ok,msg):
    if not ok:raise ValueError(msg)
def say(x):print(x,flush=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p,o):p.write_text(json.dumps(o,indent=2,default=str)+"\n")
def read_gaia(a):
    paths=[a.gaia] if a.gaia else []
    if not paths:
        for root in (a.bd/"data",a.bd/"results",Path.home()):
            if not root.is_dir():continue
            # Bounded searches: project data/results and previous Gaia runs,
            # not every file beneath HOME or the large JWST tree.
            if root==Path.home():
                for pattern in ("bd_step02e*","BD_step02e*","step02e*","bd_step02f*"):
                    for d in root.glob(pattern):
                        if d.is_dir():paths.extend(d.rglob("gaia_dr3_reference_cached.csv"))
                paths.extend(root.glob("gaia_dr3_reference_cached.csv"))
            else:paths.extend(root.rglob("gaia_dr3_reference_cached.csv"))
    audit=[];best=None
    for p in sorted(set(paths),key=str):
        try:
            d=pd.read_csv(p,dtype={"source_id":str},usecols=GAIA_COLS)
            for k in GAIA_COLS[1:]:d[k]=pd.to_numeric(d[k],errors="coerce")
            d=d.dropna(subset=["ra","dec"]).drop_duplicates("source_id")
            z=d[d.astrometric_params_solved.isin([31,95])&d.ruwe.between(0,1.4)&(d.parallax_over_error>=5)&d.phot_g_mean_mag.between(18,21)&np.isfinite(d.pmra)&np.isfinite(d.pmdec)&(np.hypot(d.pmra,d.pmdec)<80)].copy()
            audit.append(dict(path=str(p),sha256=sha(p),n_raw=len(d),n_quality=len(z)))
            if len(z) and (best is None or len(z)>len(best[1])):best=(d,z)
        except Exception as e:audit.append(dict(path=str(p),error=repr(e)))
    js(a.out/"gaia_input_audit.json",audit)
    if best is None:say("No verified local Gaia table; PSF remains EE proxy.")
    else:say(f"Gaia: {len(best[1])} quality stars; propagate J2016 positions to each epoch.")
    return best
def propagated(d,mjd):
    dt=(float(mjd)-57388.5)/365.25
    de=d.dec.to_numpy(float)
    return d.ra.to_numpy(float)+dt*d.pmra.fillna(0).to_numpy(float)/(3.6e6*np.cos(np.deg2rad(de))),de+dt*d.pmdec.fillna(0).to_numpy(float)/3.6e6
def star_stamp(im,err,valid,x,y,pix):
    # Isolated high-SNR, non-flat, fully covered pixel stamps. No selection
    # based on agreement with the proxy PSF. i2d masks cannot prove absence
    # of saturation; explicitly retain that qualification.
    n=int(np.ceil(.95/pix))+3;xc,yc=int(round(x)),int(round(y))
    if xc<n or yc<n or xc+n>=im.shape[1] or yc+n>=im.shape[0]:return None
    sl=np.s_[yc-n:yc+n+1,xc-n:xc+n+1]
    z=np.asarray(im[sl],float);e=np.asarray(err[sl],float);v=np.asarray(valid[sl],bool)
    if not v.all() or not np.isfinite(z).all() or not np.isfinite(e).all() or np.any(e<=0):return None
    Y,X=np.indices(z.shape);px=x-xc+n;py=y-yc+n
    dr=np.hypot(X-px,Y-py)*pix
    ann=(dr>.72)&(dr<.90)
    if ann.sum()<20:return None
    bg=float(np.median(z[ann]));z=z-bg
    noise=max(1.4826*np.median(np.abs(z[ann]-np.median(z[ann]))),np.median(e[ann]))
    if not np.isfinite(noise) or noise<=0:return None
    peak=np.where(dr<.22,z,-np.inf)
    iy,ix=np.unravel_index(np.argmax(peak),peak.shape)
    if peak[iy,ix]<20*noise:return None
    if np.sum(z>=.995*peak[iy,ix])>3:return None
    if np.hypot(ix-px,iy-py)*pix>.20:return None
    # Local neighbours detected from real pixels; reject an obvious secondary
    # peak in annulus but do not cut on PSF residual or FWHM.
    from scipy.ndimage import maximum_filter
    rpeak=np.hypot(X-ix,Y-iy)*pix
    if np.any((z==maximum_filter(z,size=3))&(z>max(8*noise,.10*z[iy,ix]))&(rpeak>.25)&(rpeak<.9)):return None
    w=np.maximum(z,0)*(rpeak<.15);sw=w.sum()
    if sw<=0:return None
    cx=float((X*w).sum()/sw);cy=float((Y*w).sum()/sw)
    dr=np.hypot(X-cx,Y-cy)*pix;ap=dr<=.6
    flux=float(z[ap].sum());snr=flux/(noise*np.sqrt(ap.sum()))
    if not np.isfinite(snr) or snr<40 or flux<=0:return None
    # Return odd-sized common stamps cropped to fixed angular support.
    m=int(np.ceil(.64/pix))+1
    if ix<m or iy<m or ix+m>=z.shape[1] or iy+m>=z.shape[0]:return None
    ss=np.s_[iy-m:iy+m+1,ix-m:ix+m+1]
    return dict(data=z[ss].copy(),center=(cx-ix+m,cy-iy+m),snr=float(snr),pix=pix)
def collect_stars(path,r,gaia):
    if gaia is None:return []
    raw,stars=gaia;out=[]
    with fits.open(path,memmap=True,lazy_load_hdus=True) as h:
        hdr=h[0].header;sc,er,wh=h["SCI"],h["ERR"],h["WHT"]
        need(str(hdr.get("FILTER","")).upper()==r["band"] and str(hdr.get("PROGRAM","")).lstrip("0")==r["program"],"Wrong PSF product metadata")
        t0=float(hdr.get("EXPSTART",hdr.get("MJD-BEG",np.nan)));t1=float(hdr.get("EXPEND",hdr.get("MJD-END",np.nan)))
        need(np.isfinite(t0+t1) and abs(t0-r["t0"])<.1 and abs(t1-r["t1"])<.1,"Wrong PSF product date")
        need(sc.shape==er.shape==wh.shape and str(sc.header.get("BUNIT","")).strip()=="MJy/sr","Bad PSF product HDUs/units")
        w=p1.celestial(h,sc);ra,de=propagated(stars,(t0+t1)/2);ar,ad=propagated(raw,(t0+t1)/2)
        cos=np.cos(np.deg2rad(np.median(de)));tree=cKDTree(np.c_[ar*cos*3600,ad*3600])
        dist,_=tree.query(np.c_[ra*cos*3600,de*3600],k=2)
        x,y=w.all_world2pix(ra,de,0,quiet=True);ny,nx=sc.shape
        ids=np.flatnonzero(np.isfinite(x+y)&(x>50)&(x<nx-51)&(y>50)&(y<ny-51)&(dist[:,1]>1.2))
        for i in ids:
            # Derive exact local scale from WCS, not file name.
            xx,yy=w.all_world2pix([ra[i],ra[i]+1/3600/np.cos(np.deg2rad(de[i])),ra[i]],[de[i],de[i],de[i]+1/3600],0,quiet=True)
            J=np.array([[xx[1]-xx[0],xx[2]-xx[0]],[yy[1]-yy[0],yy[2]-yy[0]]]);pix=1/np.sqrt(abs(np.linalg.det(J)))
            if not .015<pix<.1:continue
            n=int(np.ceil(.95/pix))+4;xc,yc=int(round(x[i])),int(round(y[i]))
            if xc<n or yc<n or xc+n>=nx or yc+n>=ny:continue
            sl=np.s_[yc-n:yc+n+1,xc-n:xc+n+1]
            im=np.asarray(sc.data[sl],float);e=np.asarray(er.data[sl],float);v=np.isfinite(im)&np.isfinite(e)&(e>0)&(np.asarray(wh.data[sl])>0)
            st=star_stamp(im,e,v,x[i]-xc+n,y[i]-yc+n,pix)
            if st is not None:st.update(source_id=str(stars.source_id.iloc[i]),obs_id=r["obs_id"],band=r["band"]);out.append(st)
    return out
class Hybrid:
    """Oversampled ePSF core, smoothly joined to existing EE-model wings.
    ePSF is already a pixel-integrated response: interpolate, do not integrate
    it twice. Absolute core/wing scale anchored to the proxy aperture flux.
    """
    def __init__(self,band,data,oversampling,pix,origin):
        self.proxy=s3.Profile(band,"ee");self.fwhm=self.proxy.fwhm
        self.radius=self.proxy.radius;self.data=np.array(data,float);self.os=float(oversampling);self.pix=float(pix);self.origin=np.asarray(origin,float)
        need(self.data.ndim==2 and np.isfinite(self.data).all() and self.data.max()>0,"Invalid ePSF")
        # Negative outer pixels are noisy; preserve sign for validation but
        # physical injection uses nonnegative core and smooth wing blend.
        self.data=np.maximum(self.data,0)
        n=int(np.ceil(.6/pix))+2;Y,X=np.mgrid[-n:n+1,-n:n+1];R=np.hypot(X,Y)*pix
        e=self.core(X,Y,pix);p=self.proxy.pixels(X,Y,0,0,pix)
        need(e[R<=.35].sum()>0,"Empty ePSF core")
        self.scale=float(p[R<=.35].sum()/e[R<=.35].sum())
        # Flux integral at common subpixel phases must remain near unity.
        nn=int(np.ceil(self.radius/pix))+3;Y,X=np.mgrid[-nn:nn+1,-nn:nn+1]
        self.norm=1.;tot=[]
        for x,y in ((0,0),(.25,.25),(-.4,.2),(.45,-.45)):
            tot.append(float(self.pixels(X,Y,x,y,pix).sum()))
        need(np.isfinite(tot).all() and .85<min(tot)<=max(tot)<1.15 and max(tot)-min(tot)<.04,"Hybrid flux integral/phase check failed")
        self.norm=float(np.mean(tot))
    def core(self,dx,dy,pix):
        f=pix/self.pix
        return map_coordinates(self.data,[self.origin[1]+dy*f*self.os,self.origin[0]+dx*f*self.os],order=1,mode="constant",cval=0,prefilter=False)*f*f
    def pixels(self,x,y,cx,cy,pix,stretch=1.,angle=0.):
        # Keep the measured image orientation fixed. Use the same modest
        # width perturbation as the existing EE injection.
        dx=(x-cx)/stretch;dy=(y-cy)/stretch;r=np.hypot(dx,dy)*pix
        w=np.clip((.55-r)/.15,0,1);w=w*w*(3-2*w)
        e=self.core(dx,dy,pix)*self.scale/(stretch*stretch)
        p=self.proxy.pixels(x,y,cx,cy,pix,stretch=stretch)
        return (w*e+(1-w)*p)/self.norm
def rel_growth(st,profile):
    z=st["data"];cx,cy=st["center"];pix=st["pix"];Y,X=np.indices(z.shape)
    # Identical fractional-pixel aperture and background normalization.
    from completeness05cd_psf_native_detection import weights
    ap=weights(X,Y,cx,cy,pix,.6);p=profile.pixels(X,Y,cx,cy,pix)
    a=(z*ap).sum();b=(p*ap).sum()
    need(a>0 and b>0,"Invalid growth normalization")
    return np.array([(z*weights(X,Y,cx,cy,pix,r)).sum()/a-(p*weights(X,Y,cx,cy,pix,r)).sum()/b for r in (.10,.15,.25,.35,.45)])
def build_profiles(stars,rows,out):
    # Product-specific ePSF if the data actually support it. No combining
    # unregistered orientations or treating arbitrary compact galaxies as stars.
    profiles={};audit=[];growth=[]
    for k,g0 in sorted(stars.items()):
        r=rows[k];g=sorted(g0,key=lambda z:(z["source_id"],-z["snr"]));g=list({z["source_id"]:z for z in reversed(g)}.values())
        rec=dict(obs_id=r["obs_id"],filter=r["band"],n_gaia_controls=len(g),status="EE_PROXY_INSUFFICIENT_STARS")
        if not g:audit.append(rec);continue
        # Fixed source-ID split independent of any PSF residual, distinct
        # stars used for fitting and validation.
        rng=np.random.default_rng(SEED);ix=rng.permutation(len(g));nh=max(5,len(g)//3)
        held=[g[i] for i in ix[:nh]];train=[g[i] for i in ix[nh:]]
        rec.update(n_train=len(train),n_holdout=len(held))
        proxy=s3.Profile(r["band"],"ee")
        pdelt=[]
        for z in held:
            try:
                d=rel_growth(z,proxy);pdelt.append(d)
                for radius,v in zip((.10,.15,.25,.35,.45),d):growth.append(dict(obs_id=r["obs_id"],filter=r["band"],source_id=z["source_id"],model="EE_PROXY",radius=radius,observed_minus_model=float(v)))
            except Exception:pass
        if pdelt:rec["proxy_max_abs_median_relative_growth_error"]=float(np.max(np.abs(np.median(pdelt,axis=0))))
        try:
            need(len(train)>=12 and len(held)>=5,"Insufficient independent Gaia stars for product-specific ePSF")
            from photutils.psf import EPSFBuilder, EPSFStar, EPSFStars
            pix=float(np.median([z["pix"] for z in g]))
            need(all(abs(z["pix"]/pix-1)<.015 for z in g),"Pixel scales differ")
            need(len({z["data"].shape for z in train})==1,"Star stamp shapes differ")
            es=EPSFStars([EPSFStar(z["data"],cutout_center=z["center"]) for z in train])
            model,_=EPSFBuilder(oversampling=4,maxiters=5,progress_bar=False)(es)
            osamp=np.asarray(model.oversampling,float).ravel()
            need(np.allclose(osamp,osamp[0]),"Anisotropic ePSF")
            origin=getattr(model,"origin",None)
            if origin is None:origin=((model.data.shape[1]-1)/2,(model.data.shape[0]-1)/2)
            H=Hybrid(r["band"],model.data,osamp[0],pix,origin)
            ds=[]
            for z in held:
                d=rel_growth(z,H);ds.append(d)
                for radius,v in zip((.10,.15,.25,.35,.45),d):growth.append(dict(obs_id=r["obs_id"],filter=r["band"],source_id=z["source_id"],model="GAIA_HYBRID",radius=radius,observed_minus_model=float(v)))
            delta=float(np.max(np.abs(np.median(ds,axis=0))))
            rec["hybrid_max_abs_median_relative_growth_error"]=delta
            need(delta<=.08 and delta<=rec.get("proxy_max_abs_median_relative_growth_error",np.inf)+.01,"Held-out relative aperture growth not improved/sufficient")
            f=out/"empirical_psfs";f.mkdir(exist_ok=True)
            np.savez_compressed(f/(r["obs_id"]+".npz"),data=H.data,oversampling=H.os,pix=H.pix,origin=H.origin,scale=H.scale,norm=H.norm)
            profiles[k]=H;rec["status"]="GAIA_HYBRID_RELATIVE_GROWTH_VALIDATED"
        except Exception as e:rec["reason"]=repr(e)
        audit.append(rec)
    pd.DataFrame(audit).to_csv(out/"PSF_product_audit.csv",index=False)
    pd.DataFrame(growth).to_csv(out/"PSF_heldout_growth.csv",index=False)
    return profiles
def associate(A,B,shift,sky,i1,i2,radius):
    # Exactly the same blind matching and broad non-truth color gate for
    # all three bands. No same-filter-only flux-ratio advantage.
    first=A.candidates(sky,max(.12,2*A.p.pix),i1)
    if len(first)!=1:return None,"REF_MISSING_OR_AMBIGUOUS"
    ref=first[0];late=B.candidates(ref[0]+shift,radius,i2)
    if not late:return None,"SECOND_MISSING"
    competitors=A.candidates(ref[0],radius+.20,i1);viable=[]
    for x in late:
        if not .005<=x[2]/ref[2]<=4.:continue
        if any(np.linalg.norm(c[0]-ref[0])>.12 and np.linalg.norm(c[0]-(x[0]-shift))<.12 for c in competitors):continue
        viable.append(x)
    return ((ref,viable[0]),"ACCEPTED") if len(viable)==1 else (None,"AMBIGUOUS_OR_COLOR")
def trial(A,B,shift,res,C,sc,mu,q,h,rep):
    # Common sky offset, direction, reference injection and subpixel width
    # draws across bands; epoch-specific actual dt and registration scatter.
    rg=np.random.default_rng(np.random.SeedSequence([SEED,q,int(sc.scenario),h,rep,0]))
    sky=rg.uniform(-3.5,3.5,2);theta=rg.uniform(0,2*np.pi);u=rg.random()
    dt=(float(B.p.mjd)-float(A.p.mjd))/365.25
    motion=mu*dt/1000*np.array([np.cos(theta),np.sin(theta)])
    late=sky+shift+motion+res[min(int(u*len(res)),len(res)-1)]
    ratio={"F444W":1.,"F356W":sc.ratio356,"F410M":sc.ratio410}[B.p.band]
    i1=A.injected(sky,sc.flux444_ujy,np.random.default_rng(np.random.SeedSequence([SEED,q,int(sc.scenario),h,rep,1])))
    i2=B.injected(late,sc.flux444_ujy*ratio,np.random.default_rng(np.random.SeedSequence([SEED,q,int(sc.scenario),h,rep,2])))
    a=detect(A,sky,i1);b=detect(B,late,i2)
    z=dict(det_ref=a,det_second=b,det_both=a and b,detected=False,matched=False,q=np.nan,q_error=np.nan,reason="MASKED")
    if i1 is None or i2 is None:return z
    m,reason=associate(A,B,shift,sky,i1,i2,.10+100*abs(dt)/1000);z["reason"]=reason
    if m is None:return z
    x,y=m;d=y[0]-x[0]-shift;s=.6*A.profile.fwhm/x[1];t=.6*B.profile.fwhm/y[1]
    iv=np.linalg.inv(C+np.eye(2)*(s*s+t*t));e=d-motion
    match=np.linalg.norm(x[0]-sky)<max(.5*A.profile.fwhm,3*s) and np.linalg.norm(y[0]-late)<max(.5*B.profile.fwhm,3*t)
    z.update(detected=True,matched=bool(match),q=float(np.sqrt(max(0,d@iv@d))),q_error=float(np.sqrt(max(0,e@iv@e))))
    return z
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    f=a.previous/"planned_sites.csv";g=a.previous/"physical_scenarios.csv"
    need(sha(f)==PLAN_SHA and sha(g)==SPECTRA_SHA,"Frozen 05A table SHA mismatch; do not substitute another run")
    sites=pd.read_csv(f);sc=pd.read_csv(g)
    need(len(sites)==278 and sites.site.is_unique and sites.kind.value_counts().to_dict()=={"area_test":178,"area_train":94,"candidate":6} and len(sc)==42 and sc.scenario.is_unique,"Wrong frozen roster")
    sc.to_csv(a.out/"physical_scenarios.csv",index=False);sites.to_csv(a.out/"fixed_sites.csv",index=False)
    info,rows,pairs,keep,grid,cand,ra,dec=s2.reconstruct(a.phase1);_,_,work=s3.load_stage2(a.phase2,a.phase1)
    ids=sites.site.to_numpy(int);need(np.allclose(ra[ids],sites.ra_deg,rtol=0,atol=1e-9) and np.allclose(dec[ids],sites.dec_deg,rtol=0,atol=1e-9),"Site coordinate mismatch")
    X,Y=p1.lambert(ra[ids],dec[ids]);geom={k:contains_xy(rows[k]["geom"],X,Y) for k in keep}
    byobs={r["obs_id"]:i for i,r in enumerate(rows)}
    cache={}
    roots=[work/"patches",a.regular/"patches"]
    if a.f410:roots.append(a.f410/"patches")
    for root in roots:
        if not root.is_dir():continue
        for p in root.glob("*.npz"):
            site,sep,obs=p.stem.partition("_")
            if sep and site.isdigit() and obs in byobs:cache.setdefault((int(site),byobs[obs]),p)
    noise={}
    for k in keep:
        p=a.phase1/"cache"/(rows[k]["obs_id"]+"_"+info["grid_signature"]+".npz")
        if not p.is_file():continue
        with np.load(p,allow_pickle=False) as z:ix=z["ix"];e=z["err"]
        need(len(ix)==len(e) and np.all(np.diff(ix)>0) and np.all(np.isfinite(e)&(e>0)),"Invalid proxy cache")
        n=np.full(len(ra),np.inf);n[ix]=e;noise[k]=n[ids]
    ratios={"F444W":1.,"F356W":float(sc.ratio356.median()),"F410M":float(sc.ratio410.median())}
    plan=[];selected={}
    for h,r in enumerate(sites.itertuples(index=False)):
        q=int(r.site);i=int(r.ref_index);need(rows[i]["filename"]==r.ref_file and rows[i]["band"]=="F444W","Reference mismatch")
        for b in BANDS:
            allc=[(x,y) for x,y in pairs if rows[y]["band"]==b and geom[x][h] and geom[y][h]]
            c=[y for x,y in allc if x==i]
            rec=dict(site=q,kind=r.kind,candidate_id=r.candidate_id,band_second=b,ref_index=i,ref_file=r.ref_file,n_fixed_ref_pairs=len(c),n_any_ref_pairs=len(allc))
            if not c:
                rec["geometry_status"]="NO_FIXED_REFERENCE_PAIR" if allc else "NO_PAIR_IN_FROZEN_GEOMETRY";plan.append(rec);continue
            def rank(j):
                e1=noise[i][h] if i in noise else np.inf;e2=noise[j][h] if j in noise else np.inf
                dt=max(rows[j]["t0"]-rows[i]["t1"],rows[i]["t0"]-rows[j]["t1"])/365.25
                score=np.hypot(p1.FWHM["F444W"]*e1,p1.FWHM[b]*e2/ratios[b])/dt
                return (not np.isfinite(score),score,-dt,rows[j]["filename"])
            j=min(c,key=rank);selected[q,b]=(i,j)
            rec.update(geometry_status="PAIR_PLANNED",second_index=j,second_file=rows[j]["filename"],baseline_year=((rows[j]["t0"]+rows[j]["t1"])-(rows[i]["t0"]+rows[i]["t1"]))/2/365.25,ref_cached=(q,i) in cache,second_cached=(q,j) in cache,rank_proxy_finite=bool(np.isfinite(rank(j)[1])))
            plan.append(rec)
    P=pd.DataFrame(plan);P.to_csv(a.out/"matched_pair_plan.csv",index=False)
    P.groupby(["kind","band_second","geometry_status"]).size().rename("n_sites").reset_index().to_csv(a.out/"coverage_counts.csv",index=False)
    say(P.groupby(["band_second","geometry_status"]).size().to_string())
    # Plan before downloading; store exact fixed reference and selected second.
    if a.plan_only:js(a.out/"summary.json",dict(status="MATCHED_PLAN_READY",n_sites=len(sites),n_pairs=len(selected)));return
    gaia=read_gaia(a);needed=defaultdict(set)
    for (q,b),(i,j) in selected.items():
        for k in (i,j):needed[k].add(q)
    a.scratch.mkdir(parents=True,exist_ok=True);dl=a.scratch/("matched_"+a.out.name);dl.mkdir(exist_ok=False)
    local={}
    if a.plan:
        d=pd.read_csv(a.plan/"field_i2d_product_pool.csv")
        for r in d.itertuples(index=False):
            if r.filename not in {rows[k]["filename"] for k in needed}:continue
            try:
                for f in json.loads(r.local_paths):
                    p=Path(f)
                    if p.is_file():local.setdefault(r.filename,p)
            except Exception:pass
    for name,p in p1.local_index(a.root,dl).items():
        if name in {rows[k]["filename"] for k in needed}:local.setdefault(name,p)
    dest=a.out/"patches";dest.mkdir()
    budget={"remaining":int(a.max_gib*1024**3)};deadline=time.monotonic()+a.download_minutes*60;attempted=0
    pa=[];stars={}
    order=sorted(needed,key=lambda k:(rows[k]["filename"] not in local,-sum((q,k) not in cache for q in needed[k]),rows[k]["filename"]))
    for k in order:
        r=rows[k];qs=sorted(q for q in needed[k] if (q,k) not in cache);p=local.get(r["filename"]);own=False
        rec=dict(obs_id=r["obs_id"],filter=r["band"],n_needed=len(needed[k]),missing_patches=len(qs),status="CACHE_ONLY")
        try:
            if p is None and qs and a.download and attempted<a.max_products and budget["remaining"]>0 and time.monotonic()<deadline:
                attempted+=1;say(f"DOWNLOAD {attempted} {r['filename']}");p=download(r,dl/r["filename"],budget,deadline);own=True
            if p is not None:
                if qs:
                    s2.cutouts(p,r,qs,ra,dec,dest)
                    for q in qs:
                        f=dest/(str(q)+"_"+r["obs_id"]+".npz")
                        if f.is_file():cache[q,k]=f
                try:stars[k]=collect_stars(p,r,gaia);rec["n_gaia_stamps"]=len(stars[k])
                except Exception as e:rec["PSF_reason"]=repr(e)
                rec["status"]="LOCAL_OR_DOWNLOADED"
            elif qs:rec["status"]="MISSING_PRODUCT_OR_DOWNLOAD_CAP"
        except Exception as e:rec.update(status="UNKNOWN",reason=repr(e))
        finally:
            if own:p.unlink(missing_ok=True)
        rec["available_patches"]=sum((q,k) in cache for q in needed[k]);pa.append(rec);pd.DataFrame(pa).to_csv(a.out/"product_audit.csv",index=False);say(rec)
    # Recover additional genuine Gaia stellar controls from exact cached
    # cutouts without fetching full products just to build a PSF.
    if gaia is not None:
        raw,quality=gaia
        for k in needed:
            rr=rows[k];mjd=(rr["t0"]+rr["t1"])/2
            gr,gd=propagated(quality,mjd);ar,ad=propagated(raw,mjd)
            cos=np.cos(np.deg2rad(np.median(gd)))
            nearest=cKDTree(np.c_[ar*cos*3600,ad*3600]).query(np.c_[gr*cos*3600,gd*3600],k=2)[0][:,1]
            already={x["source_id"] for x in stars.get(k,[])}
            for q in sorted(needed[k]):
                f=cache.get((q,k))
                if f is None:continue
                east=(gr-ra[q])*np.cos(np.deg2rad(dec[q]))*3600;north=(gd-dec[q])*3600
                near=np.flatnonzero((np.hypot(east,north)<13)&(nearest>1.2))
                if not len(near):continue
                try:
                    with np.load(f,allow_pickle=False) as z:
                        need(str(z["band"])==rr["band"] and abs(float(z["mjd"])-mjd)<.1,"Gaia cache metadata mismatch")
                        for ii in near:
                            sid=str(quality.source_id.iloc[ii])
                            if sid in already:continue
                            xy=z["center"]+z["J"]@np.array([east[ii],north[ii]])
                            st=star_stamp(z["im"],z["err"],z["valid"].astype(bool),*xy,float(z["pix"]))
                            if st is not None:
                                st.update(source_id=sid,obs_id=rr["obs_id"],band=rr["band"])
                                stars.setdefault(k,[]).append(st);already.add(sid)
                except Exception as e:say("GAIA_PATCH_UNKNOWN "+str(f)+" "+repr(e))
    # Record even products without available stars.
    for k in needed:stars.setdefault(k,[])
    profiles=build_profiles(stars,rows,a.out)
    say(f"Validated hybrid product PSFs: {len(profiles)} / {len(needed)}; remaining products use explicit EE proxy.")
    # Process one site at a time; common reference frame object across bands.
    audit=[];files=[];td=a.out/"site_trials";td.mkdir()
    for h,r in enumerate(sites.itertuples(index=False),1):
        q=int(r.site);i=int(r.ref_index);A=None;ref_reason=""
        try:
            if any((q,b) in selected for b in BANDS):
                p=s2.Patch(cache[q,i]);need(p.band=="F444W" and abs(float(p.mjd)-(rows[i]["t0"]+rows[i]["t1"])/2)<.1,"Reference metadata mismatch")
                A=s4.ConsistentFrame(p,profiles.get(i,s3.Profile(p.band,"ee")))
        except Exception as e:ref_reason=repr(e)
        for b in BANDS:
            rec=dict(site=q,kind=r.kind,band_second=b,status="UNKNOWN")
            if (q,b) not in selected:
                rec["status"]="NO_FIXED_REFERENCE_PAIR";audit.append(rec);continue
            _,j=selected[q,b]
            try:
                need(A is not None,"Missing/invalid reference: "+ref_reason)
                p=s2.Patch(cache[q,j]);need(p.band==b and abs(float(p.mjd)-(rows[j]["t0"]+rows[j]["t1"])/2)<.1,"Second metadata mismatch")
                B=s4.ConsistentFrame(p,profiles.get(j,s3.Profile(b,"ee")));shift,res,C=s2.registration(A.p,B.p)
                ss=sc if r.kind!="candidate" else sc[sc.candidate_id==r.candidate_id]
                data=[];both_emp=i in profiles and j in profiles
                for x in ss.itertuples(index=False):
                    for m,mu in enumerate(MUS):
                        reps=a.null_repeats if mu==0 else a.repeats
                        if r.kind=="candidate":reps=max(reps,a.candidate_repeats)
                        for rep in range(reps):
                            z=trial(A,B,shift,res,C,x,mu,q,m,rep)
                            data.append(dict(site=q,kind=r.kind,band_second=b,scenario=int(x.scenario),candidate_id=int(x.candidate_id),mu=mu,repeat=rep,both_hybrid=both_emp,**z))
                t=pd.DataFrame(data);f=td/(str(q)+"_"+b+".csv.gz");t.to_csv(f,index=False,compression="gzip");files.append(f)
                rec.update(status="TESTED",n_trials=len(t),baseline_year=abs(float(B.p.mjd)-float(A.p.mjd))/365.25,n_controls=len(res),ref_psf="GAIA_HYBRID" if i in profiles else "EE_PROXY",second_psf="GAIA_HYBRID" if j in profiles else "EE_PROXY")
            except Exception as e:rec["reason"]=repr(e)
            audit.append(rec)
        pd.DataFrame(audit).to_csv(a.out/"matched_site_audit.csv",index=False)
        say(f"SITE {h}/{len(sites)} {q}: "+str([(x["band_second"],x["status"]) for x in audit[-3:]]))
    need(files,"No paired injection trials")
    t=pd.concat([pd.read_csv(f) for f in files],ignore_index=True)
    keys=["band_second","scenario"];train=t[(t.kind=="area_train")&(t.mu==0)&t.detected&t.matched]
    scales={k:max(1.,float(np.quantile(v.q,.9)/np.sqrt(chi2.ppf(.9,2)))) for k,v in train.groupby(keys) if len(v)>=30 and v.site.nunique()>=10}
    t["scale"]=[scales.get(k,np.nan) for k in t[keys].itertuples(index=False,name=None)]
    t["nominal_hit"]=t.detected&(t.q>=5)&((t.mu==0)|(t.matched&(t.q_error<=3)))
    t["hit"]=np.isfinite(t.scale)&t.detected&(t.q>=5*t.scale)&((t.mu==0)|(t.matched&(t.q_error<=3*t.scale)))
    test=t[t.kind=="area_test"];qa=[]
    for b in BANDS:
        for sid in sc.scenario:
            z=test[(test.band_second==b)&(test.scenario==sid)&(test.mu==0)];n=len(z);f=int(z.hit.sum());scale=scales.get((b,sid),np.nan)
            qa.append(dict(band_second=b,scenario=sid,n_null=n,n_sites=z.site.nunique(),scale=scale,false_motion=f,false_fraction=f/n if n and np.isfinite(scale) else np.nan,QA_pass=bool(np.isfinite(scale) and n>=60 and z.site.nunique()>=20 and f/n<=.01)))
    Q=pd.DataFrame(qa);Q.to_csv(a.out/"stationary_QA.csv",index=False);t=t.merge(Q[keys+["QA_pass"]],on=keys,validate="many_to_one")
    t.to_csv(a.out/"all_trials.csv.gz",index=False,compression="gzip")
    test=t[t.kind=="area_test"].copy();test["validated_hit"]=test.hit.astype(float).where(test.QA_pass)
    metrics=["det_ref","det_second","det_both","matched","nominal_hit","validated_hit"]
    # Fixed denominator: 178 held-out sites. Zero only if no pair with the
    # fixed reference, not if product missing or registration/QA failed.
    field=[];base=sites[sites.kind=="area_test"].site.to_numpy(int)
    for b in BANDS:
        no=set(P[(P.band_second==b)&(P.geometry_status!="PAIR_PLANNED")].site)
        for sid in sc.scenario:
            for mu in MUS:
                g=test[(test.band_second==b)&(test.scenario==sid)&(test.mu==mu)]
                for met in metrics:
                    x=g.groupby("site")[met].mean().reindex(base).to_numpy(float);x[np.isin(base,list(no))]=0
                    unk=~np.isfinite(x)
                    field.append(dict(band_second=b,scenario=sid,mu=mu,metric=met,n_sites=len(base),n_unknown=int(unk.sum()),lower=float(np.nan_to_num(x,nan=0).mean()),upper=float(np.where(unk,1,x).mean())))
    pd.DataFrame(field).to_csv(a.out/"fixed_roster_recovery_bounds.csv",index=False)
    # Matched support at the individual trial level. Same site, spectrum,
    # motion, direction, repetition. Compare only identical available rows.
    # QA-passing subset is shared across all compared bands; nominal
    # percentages remain labelled diagnostic, never presented as validated.
    from itertools import combinations
    common=[]
    for bands in (*combinations(BANDS,2),BANDS):
        for met in metrics:
            wide=test.pivot(index=["site","scenario","mu","repeat"],columns="band_second",values=met).reindex(columns=list(bands)).dropna()
            for (sid,mu),v in wide.groupby(level=["scenario","mu"]):
                for b in bands:common.append(dict(comparison="+".join(bands),band_second=b,scenario=sid,mu=mu,metric=met,n_trials=len(v),n_sites=v.index.get_level_values("site").nunique(),fraction=float(v[b].astype(float).mean())))
    pd.DataFrame(common,columns=["comparison","band_second","scenario","mu","metric","n_trials","n_sites","fraction"]).to_csv(a.out/"matched_common_support.csv",index=False)
    # All 272 area sites, including the calibration sites, for explicitly
    # descriptive nominal recovery, never used as held-out validation.
    # The six targeted candidates have their own source-specific spectra.
    allarea=t[t.kind.isin(["area_train","area_test"])]
    allbase=sites[sites.kind.isin(["area_train","area_test"])].site.to_numpy(int)
    descriptive=[]
    for b in BANDS:
        no=set(P[(P.band_second==b)&(P.geometry_status!="PAIR_PLANNED")].site)
        for (sid,mu),g in allarea[allarea.band_second==b].groupby(["scenario","mu"]):
            for met in ("det_ref","det_second","det_both","matched","nominal_hit"):
                v=g.groupby("site")[met].mean().reindex(allbase).to_numpy(float)
                v[np.isin(allbase,list(no))]=0;miss=~np.isfinite(v)
                descriptive.append(dict(band_second=b,scenario=sid,mu=mu,metric=met,n_sites=len(allbase),n_unknown=int(miss.sum()),lower=float(np.nan_to_num(v,nan=0).mean()),upper=float(np.where(miss,1,v).mean())))
    pd.DataFrame(descriptive).to_csv(a.out/"all272_descriptive_recovery.csv",index=False)
    cdesc=[]
    for bands in (*combinations(BANDS,2),BANDS):
        for met in ("det_both","matched","nominal_hit"):
            wide=allarea.pivot(index=["site","scenario","mu","repeat"],columns="band_second",values=met).reindex(columns=list(bands)).dropna()
            for (sid,mu),v in wide.groupby(level=["scenario","mu"]):
                for b in bands:cdesc.append(dict(comparison="+".join(bands),band_second=b,scenario=sid,mu=mu,metric=met,n_trials=len(v),n_sites=v.index.get_level_values("site").nunique(),fraction=float(v[b].astype(float).mean())))
    pd.DataFrame(cdesc,columns=["comparison","band_second","scenario","mu","metric","n_trials","n_sites","fraction"]).to_csv(a.out/"all272_matched_descriptive.csv",index=False)
    # Union over the same injected source, including missing/QA states as
    # lower/upper bounds; no addition of overlapping filter percentages.
    union=[]
    for sid in sc.scenario:
        for mu in MUS:
            v=test[(test.scenario==sid)&(test.mu==mu)].pivot(index=["site","repeat"],columns="band_second",values="validated_hit")
            reps=a.null_repeats if mu==0 else a.repeats
            idx=pd.MultiIndex.from_product([base,range(reps)],names=["site","repeat"])
            v=v.reindex(index=idx,columns=BANDS)
            for b in BANDS:
                no=set(P[(P.band_second==b)&(P.geometry_status!="PAIR_PLANNED")].site)
                v.loc[v.index.get_level_values("site").isin(no),b]=0.
            z=v.to_numpy(float);lo=np.any(z==1,axis=1);hi=lo|np.isnan(z).any(axis=1)
            union.append(dict(scenario=sid,mu=mu,n_trials=len(z),lower=float(lo.mean()),upper=float(hi.mean()),n_indeterminate=int((hi&~lo).sum())))
    pd.DataFrame(union).to_csv(a.out/"matched_union_bounds.csv",index=False)
    t[t.kind=="candidate"].groupby(["site","band_second","scenario","mu","QA_pass"]).agg(n=("hit","size"),both_detection=("det_both","mean"),association=("matched","mean"),nominal_PM=("nominal_hit","mean"),calibrated_PM=("hit","mean")).reset_index().to_csv(a.out/"candidate_site_recovery.csv",index=False)
    # Clean descriptive plot: medians of scenario-specific fractions, with
    # the same three-way common-support and shared QA scenario set. If
    # no supported three-way result exists, do not draw invented curves.
    c=pd.DataFrame(common)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if len(c):
        z=c[(c.comparison=="+".join(BANDS))&(c.metric=="validated_hit")&(c.mu>0)]
        if len(z):
            fig,ax=plt.subplots(figsize=(5.5,3.7),layout="constrained")
            for b,m in zip(BANDS,("o","s","^")):
                w=z[z.band_second==b].groupby("mu").fraction.median()
                ax.plot(w.index,100*w.values,marker=m,label="F444W–"+b)
            ax.set(xlabel="Injected proper motion (mas/yr)",ylabel="Recovery (%)",ylim=(0,102));ax.legend(frameon=False,fontsize=8);fig.savefig(a.out/"matched_three_filter_recovery.png",dpi=250);plt.close(fig)
    js(a.out/"summary.json",dict(status="MATCHED_THREE_FILTER_REVIEW",n_fixed_sites=len(sites),n_area_train=94,n_area_test=178,n_candidate_sites=6,n_scenarios=len(sc),n_trials=len(t),n_planned_pairs=len(selected),n_tested_pairs=int(t[["site","band_second"]].drop_duplicates().shape[0]),qa_pass_by_band=Q.groupby("band_second").QA_pass.sum().to_dict(),n_validated_hybrid_products=len(profiles),downloads_attempted=attempted,download_bytes=int(a.max_gib*1024**3)-budget["remaining"],notes=["Fixed 05A roster, exact same F444W reference and trial truth. Actual dates, noise, registration and spectral filter flux vary. Uniform association gate. Ranking by frozen ERR proxy and baseline, not outcome.","Fixed-roster percentages are descriptive on the 178 original successful held-out sites, not unbiased full-survey area completeness; six candidate sites separate. No fixed-reference pair is zero only for this prescribed experiment; another reference may exist.","Shared common-support table compares identical site/scenario/motion/repeat rows; QA failure is unknown, not zero. Nominal hits not validated. Union calculated trial by trial.","Gaia product-specific ePSF core with proxy wings only when independent relative-growth validation succeeds; other products retain EE proxy. This does not certify absolute PSF wings or detector CAL astrometry."]));say((a.out/"summary.json").read_text())
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    root=Path("/mnt/E_202/JWST")
    p.add_argument("--previous",type=Path,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--plan",type=Path);p.add_argument("--f410",type=Path);p.add_argument("--gaia",type=Path)
    p.add_argument("--root",type=Path,default=root);p.add_argument("--phase1",type=Path,default=root/"Dave125_PM_revision");p.add_argument("--phase2",type=Path,default=root/"Dave125_PM_stage2");p.add_argument("--regular",type=Path,default=root/"Dave125_PM_regular_map_120");p.add_argument("--bd",type=Path,default=Path("/mnt/bahareh/projects/Brown_Dwarf_Search"));p.add_argument("--scratch",type=Path,default=root/"Dave_matched_scratch")
    p.add_argument("--repeats",type=int,default=3);p.add_argument("--null-repeats",type=int,default=8);p.add_argument("--candidate-repeats",type=int,default=30);p.add_argument("--download",action="store_true");p.add_argument("--max-products",type=int,default=12);p.add_argument("--max-gib",type=float,default=20);p.add_argument("--download-minutes",type=float,default=90);p.add_argument("--plan-only",action="store_true")
    a=p.parse_args()
    if a.out.exists() or min(a.repeats,a.null_repeats,a.candidate_repeats)<1 or not 0<=a.max_products<=12 or not 0<a.max_gib<=20:p.error("Fresh output and bounded positive parameters required")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        with zipfile.ZipFile(a.out/"review_Dave_matched_three_filters.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in {".csv",".json",".txt",".png"}:z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        say("REVIEW_ZIP="+str(a.out/"review_Dave_matched_three_filters.zip"))
    raise SystemExit(rc)
