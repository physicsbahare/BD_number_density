#!/usr/bin/env python3
"""05C/D: observed compact-control profile audit and native F444W detection.
No downloads. Reuse 04A dated patches, 01A local F410M and 04B native depths.
No candidate morphology selection. Relative aperture-growth comparison is not
a certification of absolute PSF wings or a catalog/SExtractor selection test.
"""
import argparse,json,sys,traceback,zipfile,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import correlate,maximum_filter,map_coordinates
from scipy.signal import fftconvolve
from astropy.io import fits
from astropy.wcs.utils import proj_plane_pixel_scales
from pm_footprint import local_pm_sensitivity as p1
from pm_footprint import empirical_pm_recovery as s2
from pm_footprint import refine_pm_recovery as s3
from pm_footprint import audit_red_pm_recovery as s4
import completeness01c_native_depth as native

SEED=20261211
RADII=np.array([.10,.15,.25,.35,.45])
AP=.60
MAGS=(24.2,25.2,26.2,27.2,27.6,28.2)
def say(x):print(x,flush=True)
def need(v,msg):
    if not v:raise ValueError(msg)
def js(p,o):p.write_text(json.dumps(o,indent=2,default=str)+"\n")
def mad(x):return 1.482602218505602*np.median(np.abs(x-np.median(x)))
def scalar(x):return float(np.asarray(x).item())
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def weights(x,y,cx,cy,pix,r):
    # Fractional pixel aperture area, same convention for observed and model.
    z=np.zeros(x.shape,float)
    for u in (-.375,-.125,.125,.375):
        for v in (-.375,-.125,.125,.375):
            z+=((x+u-cx)**2+(y+v-cy)**2<=(r/pix)**2)
    return z/16
def growth(im,valid,pix,band,source,group,site,max_controls=12,emp=None):
    """Bright isolated compact controls, not necessarily spectroscopic stars.
    Relative aperture growth normalized to 0.6 arcsec. No source photometry
    or shape cuts applied to the science candidates.
    """
    prof=s3.Profile(band,"ee");rad=max(3,int(np.ceil(3*prof.fwhm/(2.355*pix))))
    k=s4.filter_kernel(prof,pix,rad)
    if valid.sum()<1000:return []
    bg=float(np.median(im[valid]));clean=np.where(valid,im,bg).astype(float)
    response=correlate(clean,k,mode="constant",cval=bg)
    core=correlate(valid.astype(float),np.ones_like(k),mode="constant",cval=0)>k.size-.5
    v=response[core];noise=mad(v) if len(v)>100 else np.nan
    if not np.isfinite(noise) or noise<=0:return []
    peaks=(response==maximum_filter(response,size=2*max(1,int(round(.10/pix)))+1))&core
    yy,xx=np.nonzero(peaks&(response>8*noise));order=np.argsort(response[yy,xx])[::-1]
    out=[];rr=int(np.ceil(.95/pix))+1
    for idx in order[:100]:
        x,y=int(xx[idx]),int(yy[idx])
        if response[y,x]<30*noise:break
        if x<rr or y<rr or x+rr>=im.shape[1] or y+rr>=im.shape[0]:continue
        # No competing 8-sigma peak within the aperture/background annulus.
        if np.any(((xx-x)**2+(yy-y)**2>(.12/pix)**2)&((xx-x)**2+(yy-y)**2<(.95/pix)**2)):continue
        sl=np.s_[y-rr:y+rr+1,x-rr:x+rr+1]
        z=clean[sl];ok=valid[sl];Y,X=np.mgrid[y-rr:y+rr+1,x-rr:x+rr+1]
        if not ok.all():continue
        r0=np.hypot(X-x,Y-y)*pix
        b=float(np.median(z[(r0>=.72)&(r0<=.90)]));z=z-b
        w=np.maximum(z,0)*(r0<=.13)
        if w.sum()<=0:continue
        cx=float((w*X).sum()/w.sum());cy=float((w*Y).sum()/w.sum())
        if np.hypot(cx-x,cy-y)*pix>.075:continue
        # Broad compactness + symmetry gate for controls, fixed before seeing
        # PSF residuals; excludes resolved/clumpy objects and blends.
        r=np.hypot(X-cx,Y-cy)*pix
        central=weights(X,Y,cx,cy,pix,.20);outer=weights(X,Y,cx,cy,pix,AP)
        total=float((z*outer).sum());inner=float((z*central).sum())
        if total<=0 or not .40<inner/total<1.08:continue
        ww=np.maximum(z,0)*(r<=.20)
        dx=(X-cx)*pix;dy=(Y-cy)*pix
        mat=np.array([[(ww*dx*dx).sum(),(ww*dx*dy).sum()],[(ww*dx*dy).sum(),(ww*dy*dy).sum()]])/ww.sum()
        eig=np.linalg.eigvalsh(mat)
        if eig[0]<=0 or eig[1]/eig[0]>2.0:continue
        model=prof.pixels(X,Y,cx,cy,pix)
        # Apply the same local annular background subtraction to model.
        ann=(r0>=.72)&(r0<=.90);model=model-np.median(model[ann])
        mt=float((model*outer).sum())
        if mt<=0:continue
        e=None;et=None
        if emp is not None:
            e=emp.pixels(X,Y,cx,cy,pix);e-=np.median(e[ann]);et=float((e*outer).sum())
        for rcut in RADII:
            ap=weights(X,Y,cx,cy,pix,rcut)
            f=float((z*ap).sum()/total);m=float((model*ap).sum()/mt)
            v=dict(group=group,filter=band,source=source,site=site,control=len(out)//len(RADII),pixel_scale=pix,radius_arcsec=rcut,observed_relative_EE=f,proxy_relative_EE=m,proxy_delta=f-m,peak_score=float(response[y,x]/noise),compactness=inner/total)
            if e is not None and et>0:
                ef=float((e*ap).sum()/et);v.update(file_relative_EE=ef,file_delta=f-ef)
            out.append(v)
        if len(out)>=max_controls*len(RADII):break
    return out
class FilePSF:
    def __init__(self,path,pix):
        self.path=path;self.fwhm=s3.EE["F444W"][0]
        with fits.open(path,memmap=True) as h:
            hd=next((z for z in h if z.header.get("NAXIS",0)==2),None)
            need(hd is not None,"No 2D PSF image")
            a=np.asarray(hd.data,float).copy();head=hd.header.copy();primary=h[0].header.copy()
        need(min(a.shape)>=15 and max(a.shape)<=2001 and np.isfinite(a).all() and a.max()>0,"Invalid PSF array")
        self.original_sum=float(a.sum());negative=float(-a[a<0].sum()/a[a>0].sum())
        need(negative<=.02,"Excessive negative PSF flux")
        self.negative_fraction=negative
        self.z=np.maximum(a,0);self.z/=self.z.sum()
        scales=[]
        for hdr in (head,primary):
            for name in ("PIXELSCL","PIXSCALE","PIXSCAL"):
                try:
                    v=float(hdr[name])
                    if .001<v<.1:scales.append(v)
                except (KeyError,ValueError,TypeError):pass
        need(not scales or max(scales)/min(scales)<1.02,"Conflicting PSF pixel scales")
        self.scale=float(scales[0]) if scales else float(pix)
        self.scale_basis="EXPLICIT_ARCSEC_HEADER_KEY" if scales else "NATIVE_PIXEL_HYPOTHESIS_REQUIRES_CONTROL_AGREEMENT"
        Y,X=np.indices(a.shape);y,x=np.unravel_index(self.z.argmax(),a.shape)
        w=self.z*((X-x)**2+(Y-y)**2<=(.14/self.scale)**2)
        self.center=np.array([(w*X).sum(),(w*Y).sum()])/w.sum()
        edge=min(self.center[0],self.center[1],a.shape[1]-1-self.center[0],a.shape[0]-1-self.center[1])*self.scale
        need(edge>.60,"PSF support too small for aperture validation")
        self.radius=min(2.,edge);self.header={str(k):str(head[k]) for k in ("PIXELSCL","PIXSCALE","PIXSCAL","PSF_SAMP","FILTER","BUNIT") if k in head}
    def pixels(self,x,y,cx,cy,pix):
        # Bilinear interpolation of the sampled profile, integrate subpixels
        # only for oversampled input. Native-sampled input is shifted directly.
        d=pix/self.scale
        if abs(d-1)<.02:return map_coordinates(self.z,[self.center[1]+(y-cy)*d,self.center[0]+(x-cx)*d],order=1,mode="constant",cval=0,prefilter=False)*d*d
        z=np.zeros_like(x,float)
        for a in (-1/3,0,1/3):
            for b in (-1/3,0,1/3):
                z+=map_coordinates(self.z,[self.center[1]+(y-cy+b)*d,self.center[0]+(x-cx+a)*d],order=1,mode="constant",cval=0,prefilter=False)
        return z*d*d/9
def native_patch(sc,wh,w,ra,dec,pix,half):
    x,y=w.all_world2pix(ra,dec,0,quiet=True);x,y=scalar(x),scalar(y)
    need(np.isfinite(x+y),"Invalid WCS")
    cx,cy=int(round(x)),int(round(y));r=int(np.ceil(half/pix))
    ny,nx=sc.shape;x0,x1=max(0,cx-r),min(nx,cx+r+1);y0,y1=max(0,cy-r),min(ny,cy+r+1)
    need(x1-x0>=30 and y1-y0>=30,"Outside mosaic")
    im=np.array(sc.data[y0:y1,x0:x1],float);wt=np.array(wh.data[y0:y1,x0:x1],float)
    return im,np.isfinite(im)&np.isfinite(wt)&(wt>0),x-x0,y-y0
def dated_audit(a):
    d=pd.read_csv(a.depth04a/"dated_patch_depths.csv.gz")
    d=d[d.status=="EMPIRICAL_PATCH_MEASURED"]
    res=[];audit=[]
    rng=np.random.default_rng(SEED)
    for b,g in d.groupby("filter"):
        g=g.sort_values(["program","obs_id","site"])
        g=g.sample(n=min(a.control_patches,len(g)),random_state=SEED)
        for r in g.itertuples(index=False):
            try:
                with np.load(r.path,allow_pickle=False) as z:
                    need(str(z["band"])==b and abs(float(z["mjd"])-(r.mjd_start+r.mjd_end)/2)<.1,"Cached metadata mismatch")
                    v=growth(z["im"],z["valid"].astype(bool),float(z["pix"]),b,r.obs_id,"DATED_I2D",str(r.site))
                res.extend(v);audit.append(dict(filter=b,source=r.obs_id,site=r.site,status="MEASURED" if v else "NO_COMPACT_CONTROL",n_controls=len(v)//len(RADII)))
            except Exception as e:audit.append(dict(filter=b,source=r.obs_id,site=r.site,status="UNKNOWN",reason=repr(e)))
    # F410M products actually checked in 01A, extract new small patches locally.
    p=pd.read_csv(a.pilot/"input_products.csv",dtype={"program":str})
    t=pd.read_csv(a.pilot/"depth_tiles.csv")
    for r in p[p["filter"]=="F410M"].itertuples(index=False):
        name=r.filename.removesuffix("_i2d.fits");path=Path(r.local_path)
        g=t[(t.filename==r.filename)&(t.status=="PILOT_MEASURED")].sort_values(["tile_y","tile_x"])
        if not path.is_file():audit.append(dict(filter="F410M",source=name,status="LOCAL_FILE_MISSING"));continue
        if not len(g):continue
        g=g.iloc[np.unique(np.linspace(0,len(g)-1,min(6,len(g)),dtype=int))]
        out=a.out/"f410m_control_patches";out.mkdir(exist_ok=True)
        ra=g.ra_deg.to_numpy();de=g.dec_deg.to_numpy()
        meta=dict(obs_id=name,band="F410M",program=r.program,t0=float(r.t_min),t1=float(r.t_max))
        try:
            s2.cutouts(path,meta,range(len(g)),ra,de,out)
            for j in range(len(g)):
                f=out/(str(j)+"_"+name+".npz")
                if not f.is_file():audit.append(dict(filter="F410M",source=name,site=j,status="PATCH_MISSING"));continue
                try:
                    with np.load(f,allow_pickle=False) as z:v=growth(z["im"],z["valid"].astype(bool),float(z["pix"]),"F410M",name,"DATED_I2D",str(j))
                    res.extend(v);audit.append(dict(filter="F410M",source=name,site=j,status="MEASURED" if v else "NO_COMPACT_CONTROL",n_controls=len(v)//len(RADII)))
                except Exception as e:audit.append(dict(filter="F410M",source=name,site=j,status="UNKNOWN",reason=repr(e)))
        except Exception as e:audit.append(dict(filter="F410M",source=name,status="UNKNOWN",reason=repr(e)))
    pd.DataFrame(audit).to_csv(a.out/"dated_PSF_control_audit.csv",index=False)
    return res
def injection_templates(profile,pix,K):
    # Subpixel offsets sampled uniformly in four-by-four bins, fixed before
    # data analysis. Model has unit total flux; no renormalization to mask.
    n=max(8,int(np.ceil(max(profile.radius,1.5)/pix))+3)
    n=min(n,int(np.ceil(2.0/pix))+3)
    Y,X=np.mgrid[-n:n+1,-n:n+1];out=[]
    for dx in (-.375,-.125,.125,.375):
        for dy in (-.375,-.125,.125,.375):
            m=profile.pixels(X,Y,dx,dy,pix);s=float(m.sum())
            need(np.isfinite(s) and .94<s<1.03,"PSF finite-support flux outside tolerance")
            # Preserve modeled flux loss outside stamp; no forced rescale.
            h=fftconvolve(m,K[::-1,::-1],mode="same")
            out.append((dx,dy,h,n,s))
    return out
def inject_site(im,valid,cx,cy,pix,sr,sigma,prof,K,templates,site,reps):
    bg=float(np.median(im[valid])) if valid.any() else 0
    base=correlate(np.where(valid,im,bg),K,mode="constant",cval=bg)*sr*1e12
    core=correlate(valid.astype(float),np.ones_like(K),mode="constant",cval=0)>K.size-.5
    # Same small search radius as a catalog-position detection experiment;
    # real background peaks retained, not pre-masked. Distinguish confusion.
    rad=max(3,int(np.ceil(.12/pix)));ny,nx=im.shape;data=[]
    for i,mag in enumerate(MAGS):
        flux=10**((23.9-mag)/2.5)
        for j in range(reps):
            rg=np.random.default_rng(np.random.SeedSequence([SEED,int(site),i,j]))
            x=int(round(cx+rg.uniform(-3.5,3.5)/pix));y=int(round(cy+rg.uniform(-3.5,3.5)/pix))
            dx,dy,h,n,norm=templates[rg.integers(len(templates))]
            rec=dict(site=int(site),mag=mag,repeat=j,valid_core=False,detected=False,preexisting=False,recovered=False,flux_ratio=np.nan)
            if x-rad<0 or y-rad<0 or x+rad>=nx or y+rad>=ny or not core[y,x]:
                data.append(rec);continue
            Y,X=np.mgrid[-rad:rad+1,-rad:rad+1]
            dist=np.hypot(X-dx,Y-dy)*pix
            good=core[y-rad:y+rad+1,x-rad:x+rad+1]&(dist<=.12)
            before=base[y-rad:y+rad+1,x-rad:x+rad+1]
            after=before+flux*h[n-rad:n+rad+1,n-rad:n+rad+1]
            val=np.where(good,after,-np.inf);py,px=np.unravel_index(np.argmax(val),val.shape)
            match=dist[py,px]<=max(.5*prof.fwhm,2*pix)
            hit=bool(match and val[py,px]>=5*sigma)
            # Existing 5-sigma peak within the same matching radius cannot
            # certify a recovered injected source. Report conservatively.
            old=bool(np.any(good&(dist<=max(.5*prof.fwhm,2*pix))&(before>=5*sigma)))
            rec.update(valid_core=True,detected=hit,preexisting=old,recovered=hit and not old,flux_ratio=float(val[py,px]/flux) if hit else np.nan)
            data.append(rec)
    return data
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    s=json.loads((a.depth04b/"summary.json").read_text());need(s["sites"]==532 and s["measured_site_filter_pairs"]==2072,"Wrong reviewed native depth")
    sites=pd.read_csv(a.depth04b/"site_plan.csv");d=pd.read_csv(a.depth04b/"local_depth_sites.csv")
    need(len(sites)==532 and sites.site.is_unique and sites.grid_points.sum()==48022,"Wrong field grid weights")
    dd=d[d["filter"]=="F444W"].set_index("site")
    need(len(dd)==532 and dd.index.is_unique and int(dd.status.eq("PILOT_MEASURED").sum())==518,"Wrong F444W depth records")
    records=native.load_wcs_audit(a.wcs_audit)
    base=a.root/"Zhenkai";sp=base/"F444W_psf_matched_F444W_SCI_v13.fits";wp=base/"F444W_psf_matched_F444W_WHT_v13.fits"
    res=[];fa=[];fileaudit={}
    with fits.open(sp,memmap=True,lazy_load_hdus=True) as sh,fits.open(wp,memmap=True,lazy_load_hdus=True) as wh:
        sc=p1.hdu(sh,["SCI",0,1]);wt=p1.hdu(wh,["WHT",0,1]);w=p1.celestial(sh,sc)
        native.verify_science_wcs(sp,sc,w,records["F444W"])
        for path,h in ((sp,sc),(wp,wt)):need(native.payload_info(path,h)["status"]!="TRUNCATED_PAYLOAD","Incomplete native FITS")
        need(sc.shape==wt.shape and str(sc.header.get("BUNIT","")).strip().replace(" ","")=="MJy/sr","Native SCI/WHT shape/units")
        try:ww=p1.celestial(wh,wt)
        except ValueError:ww=None
        if ww is not None:need(native.wcs_match(w,ww,sc.shape),"WHT WCS mismatch")
        else:native.verify_wht_from_reference(sc,wt,w,a.root/"Dave125_PM_revision/reference_grid.csv.gz")
        scales=np.asarray(proj_plane_pixel_scales(w))*3600;pix=float(np.sqrt(np.prod(scales)));sr=(pix/206264.80624709636)**2
        need(.025<pix<.035 and max(scales)/min(scales)<1.1,"Unexpected native pixels")
        srh=float(sc.header.get("PIXAR_SR",sh[0].header.get("PIXAR_SR",sr)));need(abs(srh/sr-1)<.1,"Pixel solid angle mismatch");sr=srh
        empirical=None
        try:
            empirical=FilePSF(a.psf,pix)
            fileaudit=dict(status="FILE_READ",path=str(a.psf),sha256=digest(a.psf),shape=list(empirical.z.shape),input_sum=empirical.original_sum,negative_fraction=empirical.negative_fraction,pixel_scale=empirical.scale,scale_basis=empirical.scale_basis,header=empirical.header)
        except Exception as e:fileaudit=dict(status="FILE_NOT_USABLE",reason=repr(e))
        js(a.out/"PSF_file_audit.json",fileaudit)
        good=sites[sites.site.isin(dd.index[dd.status=="PILOT_MEASURED"])]
        control=good.sample(n=min(a.control_patches,len(good)),random_state=SEED)
        for r in control.sort_values("dec_deg").itertuples(index=False):
            try:
                im,v,_,_=native_patch(sc,wt,w,r.ra_deg,r.dec_deg,pix,7.5)
                z=growth(im,v,pix,"F444W","v13_F444W","NATIVE_COADD",int(r.site),emp=empirical)
                res.extend(z);fa.append(dict(site=r.site,n_controls=len(z)//len(RADII),status="MEASURED" if z else "NO_COMPACT_CONTROL"))
            except Exception as e:fa.append(dict(site=r.site,status="UNKNOWN",reason=repr(e)))
        pd.DataFrame(fa).to_csv(a.out/"native_PSF_control_audit.csv",index=False)
        df=pd.DataFrame(res)
        # Predeclared shape agreement diagnostic: at least 20 compact
        # controls on at least 10 sites, median relative-EE residual <= 0.08
        # in every measured aperture. Does not certify absolute wings.
        gate=False
        if empirical is not None and len(df) and "file_delta" in df:
            f=df.dropna(subset=["file_delta"]);med=f.groupby("radius_arcsec").file_delta.median().abs()
            gate=bool(f[["site","control"]].drop_duplicates().shape[0]>=20 and f.site.nunique()>=10 and len(med)==len(RADII) and med.max()<=.08)
            fileaudit.update(native_control_agreement=gate,n_compact_controls=int(f[["site","control"]].drop_duplicates().shape[0]),n_control_sites=int(f.site.nunique()),max_median_relative_EE_delta=float(med.max()) if len(med) else None)
        fileaudit["injection_profile"]="FILE_PSF_CONTROL_AGREEMENT" if gate else "EE_PROXY_NOT_FULLY_VALIDATED"
        js(a.out/"PSF_file_audit.json",fileaudit)
        # Independent native image injection; detect with same proxy kernel
        # used in 04B. If empirical PSF passes control audit, inject that
        # profile while retaining old estimator; otherwise explicit proxy.
        proxy=s3.Profile("F444W","ee");profile=empirical if gate else proxy
        rad=max(3,int(np.ceil(3*proxy.fwhm/(2.355*pix))));K=s4.filter_kernel(proxy,pix,rad)
        try:templates=injection_templates(profile,pix,K)
        except ValueError as e:
            need(gate,"Proxy injection normalization failed")
            fileaudit.update(injection_profile="EE_PROXY_FILE_NORMALIZATION_FAILED",normalization_error=repr(e));js(a.out/"PSF_file_audit.json",fileaudit)
            profile=proxy;templates=injection_templates(profile,pix,K)
        say("Native F444W PSF: "+fileaudit["injection_profile"])
        rows=[];audit=[];trdir=a.out/"native_trials";trdir.mkdir()
        for j,r in enumerate(sites.sort_values("dec_deg").itertuples(index=False),1):
            rec=dict(site=int(r.site),grid_points=int(r.grid_points),status="UNKNOWN")
            try:
                q=dd.loc[r.site];need(q.status=="PILOT_MEASURED","04B local depth unknown")
                need(abs(q.ra_deg-r.ra_deg)<1e-9 and abs(q.dec_deg-r.dec_deg)<1e-9,"Depth site coordinates mismatch")
                sigma=float(q.adopted_sigma_ujy);need(np.isfinite(sigma) and sigma>0,"Invalid empirical noise")
                im,v,cx,cy=native_patch(sc,wt,w,r.ra_deg,r.dec_deg,pix,5.)
                z=inject_site(im,v,cx,cy,pix,sr,sigma,proxy,K,templates,r.site,a.repeats)
                pd.DataFrame(z).to_csv(trdir/(str(r.site)+".csv"),index=False)
                rows.extend(z);rec.update(status="TESTED",n_trials=len(z),sigma_ujy=sigma,depth_ab=float(q.depth_5sigma_ab))
            except Exception as e:rec.update(reason=repr(e))
            audit.append(rec)
            if j%20==0 or j==len(sites):
                pd.DataFrame(audit).to_csv(a.out/"native_injection_site_audit.csv",index=False)
                say(f"Native injection {j}/{len(sites)}; success {sum(x['status']=='TESTED' for x in audit)}")
    need(len(rows)>0,"No successful native injections")
    t=pd.DataFrame(rows);t.to_csv(a.out/"native_injection_trials.csv.gz",index=False,compression="gzip")
    site=t.groupby(["site","mag"]).agg(n_trials=("recovered","size"),recovery=("recovered","mean"),detected=("detected","mean"),preexisting=("preexisting","mean"),valid_core=("valid_core","mean")).reset_index()
    site.to_csv(a.out/"native_site_recovery.csv",index=False)
    ar=[];w=sites.set_index("site").grid_points
    for mag in MAGS:
        z=site[site.mag==mag].set_index("site").reindex(w.index)
        ok=z.recovery.notna();weight=w.to_numpy()/w.sum()
        lo=float(np.sum(z.recovery.fillna(0)*weight));hi=float(lo+weight[~ok].sum())
        ar.append(dict(mag=mag,n_sites_measured=int(ok.sum()),n_sites_unknown=int((~ok).sum()),n_trials=int(z.n_trials.sum()),known_area_weight=float(weight[ok].sum()),recovery_full_field_lower=lo,recovery_full_field_upper=hi,conditional_measured_recovery=float(lo/weight[ok].sum()) if ok.any() else np.nan,preexisting_area_lower=float(np.sum(z.preexisting.fillna(0)*weight)),valid_core_area_lower=float(np.sum(z.valid_core.fillna(0)*weight))))
    aa=pd.DataFrame(ar);aa.to_csv(a.out/"F444W_detection_completeness.csv",index=False)
    # Dated PSF comparison after native output is saved, so native results
    # are not delayed by any absent F410M file.
    res.extend(dated_audit(a));df=pd.DataFrame(res);df.to_csv(a.out/"PSF_relative_growth_controls.csv",index=False)
    if len(df):
        df.groupby(["group","filter","radius_arcsec"]).agg(n_controls=("observed_relative_EE","size"),n_sites=("site","nunique"),observed_median=("observed_relative_EE","median"),proxy_median=("proxy_relative_EE","median"),median_proxy_delta=("proxy_delta","median"),p16_proxy_delta=("proxy_delta",lambda v:v.quantile(.16)),p84_proxy_delta=("proxy_delta",lambda v:v.quantile(.84))).reset_index().to_csv(a.out/"PSF_growth_summary.csv",index=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(5.2,3.5),layout="constrained")
    x=aa.mag.to_numpy(float);lo=aa.recovery_full_field_lower.to_numpy(float);hi=aa.recovery_full_field_upper.to_numpy(float)
    ax.fill_between(x,100*lo,100*hi,color=".8",label="Unknown-site bounds")
    ax.plot(x,100*lo,"o-",color="black",lw=1.3,label="Lower bound")
    ax.axvline(26.2,ls="--",color=".45",lw=1);ax.set(xlabel="F444W (AB mag)",ylabel="Detection recovery (%)",ylim=(0,102));ax.legend(frameon=False,fontsize=8)
    fig.savefig(a.out/"F444W_detection_completeness.png",dpi=250);fig.savefig(a.out/"F444W_detection_completeness.pdf");plt.close(fig)
    js(a.out/"summary.json",dict(status="NATIVE_DETECTION_AND_PSF_REVIEW",n_sites=len(sites),n_tested=int(t.site.nunique()),n_trials=len(t),injection_profile=fileaudit["injection_profile"],n_control_rows=len(df),F444W_26p2=aa[aa.mag==26.2].iloc[0].to_dict(),notes=["Weighted by frozen positive-WHT grid points per 120 arcsec cell; local sample, not every pixel. Unknown-site bounds not statistical confidence intervals.","5-sigma PSF-filter detection near injected positions on native coadd, not original SExtractor catalog pipeline or joint four-band dropout selection. Existing peaks counted separately; conservative recovery excludes them.","Native empirical noise from 04B same kernel. No formal ERR assumed. PSF file used only after shape agreement and normalization checks; if no scale header native pixel hypothesis is tested against compact controls, not independently certified.","Relative aperture growth of bright isolated compact image sources, normalized at 0.6 arcsec; not spectroscopically verified stars or absolute encircled energy, not a full field-dependent PSF validation. Dated PSFs separate from coadd PSF.","No morphology cut on candidates, no downloads, no reprocessing of 05A."]));say((a.out/"summary.json").read_text())
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("depth04a","depth04b","pilot","wcs-audit","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--root",type=Path,default=Path("/mnt/E_202/JWST"));p.add_argument("--psf",type=Path,default=Path("/mnt/E_202/JWST/Zhenkai/psf_F444W_003.fits"))
    p.add_argument("--control-patches",type=int,default=40);p.add_argument("--repeats",type=int,default=12)
    a=p.parse_args()
    if a.out.exists() or min(a.control_patches,a.repeats)<1:p.error("Fresh output and positive repeats required")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        with zipfile.ZipFile(a.out/"review_completeness05cd.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in {".csv",".json",".txt",".png",".pdf"}:z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        say("REVIEW_ZIP="+str(a.out/"review_completeness05cd.zip"))
    raise SystemExit(rc)
