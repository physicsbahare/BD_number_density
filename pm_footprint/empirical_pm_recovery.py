"""Stage 2: local, image-based injection/recovery of apparent motion.

Reuses stage-1 detector/mosaic noise caches to choose ONE image pair per site.
Random area sites (not candidate-weighted), separate candidate-site experiments,
local matched controls, actual image backgrounds, stationary nulls, held-out
calibration. Gaussian injected PSF is a pilot; not a population PM completeness
or an independent confirmation of either reported mover. No original FITS edited.
"""
from __future__ import annotations
import argparse, json, hashlib, math, os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from scipy.stats import chi2
from astropy.io import fits
from shapely import contains_xy
from . import local_pm_sensitivity as p1
from .exact_geometry import compute, lambert, DEG2_PER_SR

SCENARIOS=[(26.2,.1),(26.2,.3),(26.2,1.),(25.2,.3)]
MOTIONS=[0.,20.,23.,50.,57.6,100.]
ROOT=Path("/mnt/E_202/JWST")
def say(s): print(s,flush=True)
def atomic_npz(path,**kw):
    tmp=path.with_suffix(".tmp")
    with tmp.open("wb") as f: np.savez_compressed(f,**kw)
    tmp.replace(path)
def mad(a):
    a=np.asarray(a); a=a[np.isfinite(a)]
    if not len(a): return np.nan
    return 1.4826*np.median(np.abs(a-np.median(a)))

def reconstruct(phase):
    info=json.loads((phase/"summary.json").read_text())
    if info["status"]!="CONDITIONAL_PROXY_COMPLETE_INPUTS" or info["product_mode"]!="i2d":
        raise RuntimeError("Stage 1 must be complete i2d run")
    raw=pd.read_csv(p1.HERE/"results/mast_observations.csv")
    cand=pd.read_csv(p1.HERE/"dave125_positions.csv")
    _,_,survey,_=compute(raw,cand,baselines=(365,),return_masks=True)
    rows,pairs,keep=p1.rows_and_pairs(raw,survey,365,"i2d")
    step=np.deg2rad(info["grid_arcsec"]/3600)
    xmin,ymin,xmax,ymax=survey.bounds
    xx,yy=np.meshgrid(np.arange(xmin+step/2,xmax,step),np.arange(ymin+step/2,ymax,step))
    x,y=xx.ravel(),yy.ravel()
    sel=contains_xy(survey,x,y); x,y=x[sel],y[sel]
    ra,dec=p1.inv_lambert(x,y)
    ng=len(ra); grid=pd.read_csv(phase/"sensitivity_grid.csv.gz")
    ct=pd.read_csv(phase/"candidate_sensitivity.csv")
    if (len(grid)!=ng or not np.allclose(grid.ra_deg,ra,rtol=0,atol=1e-9)
        or not np.allclose(grid.dec_deg,dec,rtol=0,atol=1e-9)
        or not np.array_equal(ct.candidate_id,cand.candidate_id)
        or not np.allclose(ct.ra_deg,cand.ra_deg,rtol=0,atol=1e-9)
        or not np.allclose(ct.dec_deg,cand.dec_deg,rtol=0,atol=1e-9)):
        raise RuntimeError("Stage-1 grid/roster mismatch; never reuse incorrect indices")
    ra=np.r_[ra,cand.ra_deg.to_numpy()]; dec=np.r_[dec,cand.dec_deg.to_numpy()]
    if p1.digest_grid(ra,dec,None)!=info["grid_signature"]:
        raise RuntimeError("Stage-1 source/grid hash mismatch: use original stage-1 code")
    if len(keep)!=info["planned_exposures"]: raise RuntimeError("Exposure plan changed")
    return info,rows,pairs,keep,grid,cand,ra,dec

def select_pairs(phase,info,rows,pairs,keep,ids):
    err={}
    for i in keep:
        file=phase/"cache"/(rows[i]["obs_id"]+"_"+info["grid_signature"]+".npz")
        if not file.is_file(): raise FileNotFoundError(file)
        with np.load(file,allow_pickle=False) as z:
            ix=z["ix"]; e=z["err"]
        if len(ix)!=len(e) or np.any(np.diff(ix)<=0) or np.any(~np.isfinite(e)) or np.any(e<=0):
            raise ValueError("Invalid phase-1 cache "+str(file))
        k=np.searchsorted(ix,ids); ok=k<len(ix)
        ok[ok]&=ix[k[ok]]==ids[ok]
        a=np.full(len(ids),np.inf); a[ok]=e[k[ok]]; err[i]=a
    # Predeclared ranking uses only stage-1 expected noise and temporal separation.
    # No fitted displacement or injection outcome may influence pair selection.
    best=np.full(len(ids),np.inf); pair=np.full((len(ids),2),-1,int)
    f=10**((23.9-26.2)/2.5)
    for i,j in pairs:
        a,b=rows[i],rows[j]
        dt=max(a["t0"]-b["t1"],b["t0"]-a["t1"])/365.25
        sa=f/err[i]; sb=f*(1 if b["band"]=="F444W" else .3)/err[j]
        with np.errstate(divide="ignore",invalid="ignore"):
            score=np.sqrt((.6*p1.FWHM[a["band"]]/sa)**2+
                          (.6*p1.FWHM[b["band"]]/sb)**2+10**2)/dt
        ok=score<best
        best[ok]=score[ok]; pair[ok]=[i,j]
    return pair

def cutouts(path,r,sites,ra,dec,out):
    with fits.open(path,memmap=True) as h:
        sc,er,wh=h["SCI"],h["ERR"],h["WHT"]
        hdr=h[0].header
        if (str(hdr.get("FILTER","")).upper()!=r["band"] or
            str(hdr.get("PROGRAM","")).lstrip("0")!=r["program"]):
            raise ValueError("FITS metadata mismatch")
        t0=float(hdr.get("EXPSTART",hdr.get("MJD-BEG",np.nan)))
        t1=float(hdr.get("EXPEND",hdr.get("MJD-END",np.nan)))
        if not np.isfinite(t0+t1) or abs(t0-r["t0"])>.1 or abs(t1-r["t1"])>.1:
            raise ValueError("FITS time mismatch")
        if sc.shape!=er.shape or sc.shape!=wh.shape: raise ValueError("HDU shape mismatch")
        if str(sc.header.get("BUNIT","")).strip()!="MJy/sr": raise ValueError("SCI units")
        if str(er.header.get("BUNIT","MJy/sr")).strip()!="MJy/sr": raise ValueError("ERR units")
        sr=float(sc.header.get("PIXAR_SR",hdr.get("PIXAR_SR",np.nan)))
        if not 0<sr<1e-10: raise ValueError("PIXAR_SR")
        w=p1.celestial(h,sc); ny,nx=sc.shape
        for q in sites:
            dest=out/(str(q)+"_"+r["obs_id"]+".npz")
            if dest.exists(): continue
            try:
                a,d=ra[q],dec[q]
                x,y=w.all_world2pix([a,a+1/3600/np.cos(np.deg2rad(d)),a],
                                     [d,d,d+1/3600],0,quiet=True)
                J=np.array([[x[1]-x[0],x[2]-x[0]],[y[1]-y[0],y[2]-y[0]]])
                pix=1/np.sqrt(abs(np.linalg.det(J)))
                if not .015<pix<.1: raise ValueError("pixel scale")
                half=int(np.ceil(15/pix)); xc,yc=int(round(x[0])),int(round(y[0]))
                x0,x1=max(0,xc-half),min(nx,xc+half+1)
                y0,y1=max(0,yc-half),min(ny,yc+half+1)
                if x1-x0<20 or y1-y0<20: raise ValueError("patch too small")
                sl=np.s_[y0:y1,x0:x1]
                im=np.asarray(sc.data[sl],dtype=np.float32)
                e=np.asarray(er.data[sl],dtype=np.float32)
                wt=np.asarray(wh.data[sl],dtype=np.float32)
                valid=np.isfinite(im)&np.isfinite(e)&(e>0)&np.isfinite(wt)&(wt>0)
                atomic_npz(dest,im=im,err=e,valid=valid,J=J,
                    center=np.array([x[0]-x0,y[0]-y0]),sr=sr,pix=pix,
                    band=r["band"],mjd=(t0+t1)/2)
            except Exception as exc:
                say("PATCH_FAILED %s %s %s"%(q,r["obs_id"],exc))

class Patch:
    def __init__(self,path):
        with np.load(path,allow_pickle=False) as z:
            self.__dict__.update({k:z[k] for k in z.files})
        self.pix=float(self.pix); self.sr=float(self.sr); self.band=str(self.band)
        self.Jinv=np.linalg.inv(self.J); self.fwhm=p1.FWHM[self.band]/1000
        self.s=self.fwhm/(2.355*self.pix)
        if self.valid.sum()<100: raise ValueError("Too few usable pixels")
        bg=np.median(self.im[self.valid])
        self.clean=np.where(self.valid,self.im,bg).astype(float)
        # Broad smoothing removes slowly varying background; real correlated
        # noise is retained. Matched-filter flux scatter measured in this image.
        self.response=self.response_of(self.clean)
        margin=int(np.ceil(4*self.s))+2
        core=self.valid.copy()
        core[:margin]=False; core[-margin:]=False
        core[:,:margin]=False; core[:,-margin:]=False
        core &= gaussian_filter(self.valid.astype(float),self.s)>.99
        v=self.response[core]
        if len(v)<100: raise ValueError("No interior for noise estimate")
        for _ in range(3):
            med=np.median(v); sd=mad(v)
            if not np.isfinite(sd) or sd<=0: break
            v=v[np.abs(v-med)<3*sd]
        theory=np.median(self.err[self.valid])*np.sqrt(4*np.pi*self.s**2)
        empirical=mad(v)
        if not np.isfinite(empirical) or empirical<=0:
            raise ValueError("Empirical matched-filter noise failed")
        self.noise=max(empirical,theory)
        self.noise_ratio=float(empirical/theory)
    def response_of(self,im):
        return (gaussian_filter(im,self.s)-gaussian_filter(im,5*self.s))*4*np.pi*self.s**2
    def xy(self,sky): return self.center+self.J@np.asarray(sky)
    def sky(self,xy): return self.Jinv@(np.asarray(xy)-self.center)
    def inject(self,sky,flux,rng):
        xy=self.xy(sky); xc,yc=xy
        # Perturb width independently by 10% to avoid exact-model recovery.
        width=self.s*rng.uniform(.9,1.1)
        r=int(np.ceil(5*width))+1
        x0,x1=max(0,int(xc)-r),min(self.clean.shape[1],int(xc)+r+1)
        y0,y1=max(0,int(yc)-r),min(self.clean.shape[0],int(yc)+r+1)
        if x1<=x0 or y1<=y0: return None
        if not (0<=round(yc)<self.clean.shape[0] and 0<=round(xc)<self.clean.shape[1]):
            return None
        if not self.valid[int(round(yc)),int(round(xc))]: return None
        yy,xx=np.mgrid[y0:y1,x0:x1]
        model=np.exp(-((xx-xc)**2+(yy-yc)**2)/(2*width**2))/(2*np.pi*width**2)
        # flux in microJy, image MJy/sr. Do not renormalize at a masked edge.
        return (x0,x1,y0,y1,model*flux/(self.sr*1e12))
    def fit(self,sky,search_arcsec,injected=None):
        # Search near the reference position, NOT the true late injected position.
        # Take strongest matched-filter peak in circular search region.
        xy=self.xy(sky); x,y=xy; search=search_arcsec/self.pix
        pad=int(np.ceil(12*self.s+search+3))
        x0,x1=max(0,int(x)-pad),min(self.clean.shape[1],int(x)+pad+1)
        y0,y1=max(0,int(y)-pad),min(self.clean.shape[0],int(y)+pad+1)
        if x1-x0<7 or y1-y0<7: return None
        im=self.clean[y0:y1,x0:x1].copy()
        if injected is not None:
            a,b,c,d,v=injected
            aa,bb=max(a,x0),min(b,x1); cc,dd=max(c,y0),min(d,y1)
            if bb>aa and dd>cc:
                im[cc-y0:dd-y0,aa-x0:bb-x0]+=v[cc-c:dd-c,aa-a:bb-a]
        valid=self.valid[y0:y1,x0:x1]
        ee=self.err[y0:y1,x0:x1]
        yy,xx=np.mgrid[y0:y1,x0:x1]
        mask=valid&((xx-x)**2+(yy-y)**2<=search**2)
        if not mask.any(): return None
        resp=self.response_of(im); k=np.argmax(np.where(mask,resp,-np.inf))
        py,px=np.unravel_index(k,im.shape)
        rad=max(3,int(np.ceil(3*self.s)))
        u0,u1=max(0,px-rad),min(im.shape[1],px+rad+1)
        v0,v1=max(0,py-rad),min(im.shape[0],py+rad+1)
        good=valid[v0:v1,u0:u1]
        if good.size<(2*rad+1)**2*.8 or good.mean()<.9: return None
        U,V=np.meshgrid(np.arange(u0,u1),np.arange(v0,v1))
        U,V=U[good],V[good]
        data=im[v0:v1,u0:u1][good]; err=ee[v0:v1,u0:u1][good]
        bg=np.median(data); amp=max((data.max()-bg)*2*np.pi*self.s**2,1e-9)
        def res(t):
            flux,cx,cy,bg=t
            model=flux*np.exp(-((U-cx)**2+(V-cy)**2)/(2*self.s**2))/(2*np.pi*self.s**2)+bg
            return (model-data)/err
        try:
            opt=least_squares(res,[amp,px,py,bg],
                bounds=([0,px-1.5,py-1.5,-np.inf],[np.inf,px+1.5,py+1.5,np.inf]),
                max_nfev=40)
            if not opt.success: return None
            flux,cx,cy,bg=opt.x
            if abs(cx-px)>1.48 or abs(cy-py)>1.48: return None
            pos=self.sky([cx+x0,cy+y0])
            snr=flux/self.noise
            if not np.isfinite(snr): return None
            return pos,float(snr),float(flux*self.sr*1e12)
        except (ValueError,np.linalg.LinAlgError): return None
    def peaks(self):
        rad=max(3,int(np.ceil(4*self.s)))
        m=(self.response==maximum_filter(self.response,size=2*rad+1))
        m &= self.valid&(self.response>8*self.noise)
        y,x=np.nonzero(m); order=np.argsort(self.response[y,x])[::-1][:100]
        result=[]
        for k in order:
            sky=self.sky([x[k],y[k]])
            if not (2<np.linalg.norm(sky)<13): continue
            f=self.fit(sky,max(.08,1.2*self.pix))
            if f is not None and f[1]>=10: result.append(f[0])
        return np.array(result).reshape(-1,2)

def registration(a,b):
    x,y=a.peaks(),b.peaks()
    if min(len(x),len(y))<6: raise ValueError("Insufficient bright common controls")
    ab=cKDTree(y).query(x); ba=cKDTree(x).query(y)
    i=np.arange(len(x)); j=ab[1]
    ok=(ab[0]<.30)&(ba[1][j]==i)
    delta=y[j[ok]]-x[i[ok]]
    if len(delta)<6: raise ValueError("Insufficient mutual controls")
    med=np.median(delta,axis=0)
    radial=np.linalg.norm(delta-med,axis=1)
    cutoff=max(.025, np.median(radial)+3.5*mad(radial))
    good=radial<min(cutoff,.18)
    if good.sum()<6 or good.mean()<.65: raise ValueError("Unstable local registration")
    delta=delta[good]; med=np.median(delta,axis=0)
    # LOO translation residuals; includes bright-control centroid and color
    # scatter. Not subtracted in quadrature or assumed independent per epoch.
    residual=np.array([d-np.median(np.delete(delta,k,axis=0),axis=0)
                       for k,d in enumerate(delta)])
    C=np.cov(residual.T,ddof=1)+np.eye(2)*1e-8
    if np.linalg.norm(med)>.25: raise ValueError("Excessive relative shift")
    return med,residual,C

def one_trial(a,b,shift,residual,C,mag,ratio,mu,rng):
    dt=(float(b.mjd)-float(a.mjd))/365.25
    if abs(dt)<.95: raise ValueError("Unexpected short baseline")
    sky=rng.uniform(-3.5,3.5,2)
    theta=rng.uniform(0,2*np.pi)
    motion=mu*dt/1000*np.array([np.cos(theta),np.sin(theta)])
    # Sample empirical relative astrometric residual (not another independent
    # per-epoch floor). Include it in injected location to test coverage.
    jitter=residual[rng.integers(len(residual))]
    late=sky+shift+motion+jitter
    f=10**((23.9-mag)/2.5)
    g=f*(1 if b.band=="F444W" else ratio)
    inj1=a.inject(sky,f,rng); inj2=b.inject(late,g,rng)
    result=dict(q=np.nan,q_error=np.nan,snr1=np.nan,snr2=np.nan,
                matched=False,detected=False,dx_mas=np.nan,dy_mas=np.nan)
    if inj1 is None or inj2 is None: return result
    m1=a.fit(sky,max(.12,2*a.pix),inj1)
    if m1 is None: return result
    # Same search radius for all tested motion amplitudes, includes margin.
    search=.10+max(MOTIONS)*abs(dt)/1000
    m2=b.fit(m1[0]+shift,search,inj2)
    result["snr1"]=m1[1]
    if m2 is None: return result
    result["snr2"]=m2[1]
    if min(m1[1],m2[1])<5: return result
    d=m2[0]-m1[0]-shift
    s1=.6*a.fwhm/m1[1]; s2=.6*b.fwhm/m2[1]
    cov=C+np.eye(2)*(s1*s1+s2*s2)
    iv=np.linalg.inv(cov)
    q=float(np.sqrt(max(0,d@iv@d)))
    e=d-motion; qe=float(np.sqrt(max(0,e@iv@e)))
    match=(np.linalg.norm(m1[0]-sky)<max(.5*a.fwhm,3*s1)
           and np.linalg.norm(m2[0]-late)<max(.5*b.fwhm,3*s2))
    result.update(q=q,q_error=qe,matched=bool(match),detected=True,
                  dx_mas=float(d[0]*1000),dy_mas=float(d[1]*1000))
    return result

def self_test():
    # Known noiseless geometry plus correlated/noisy synthetic backgrounds.
    rng=np.random.default_rng(33); n=300; pix=.06
    def build(path,band,mjd):
        im=rng.normal(0,.004,(n,n)).astype("f4")
        atomic_npz(path,im=im,err=np.full_like(im,.004),valid=np.ones_like(im,bool),
                   J=np.eye(2)/pix,center=np.array([150.,150.]),
                   sr=(pix/206264.806)**2,pix=pix,band=band,mjd=mjd)
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/"a.npz"; build(path,"F444W",60000); a=Patch(path)
        path=Path(tmp)/"b.npz"; build(path,"F356W",60730.5); b=Patch(path)
        offset=np.array([.03,-.04])
        inj=a.inject(offset,2.,rng); m=a.fit(offset,.15,inj)
        assert m is not None and m[1]>5 and np.linalg.norm(m[0]-offset)<.03
        # An isolated artificial source has expected flux and correct sign.
        r=one_trial(a,b,np.zeros(2),np.zeros((8,2)),np.eye(2)*1e-8,22.,1.,50.,rng)
        assert r["detected"] and r["matched"] and r["q"]>5
        assert 60<np.hypot(r["dx_mas"],r["dy_mas"])<140
    say("Synthetic pixel/flux and moving-source tests passed")

def summarize(sites,trials,info,out):
    # Calibration and evaluation split by AREA SITE, never by repeated injection.
    # Null q is 2D Mahalanobis amplitude; q>=5 is a nominal statistic, not
    # an empirically demonstrated Gaussian 5-sigma tail.
    rows=[]; factors={}
    frac=info["geometric_area_deg2"]/info["reference_wht_area_deg2"]
    tests=sites[sites.kind=="area_test"]
    n=len(tests)
    if n<1: raise RuntimeError("No held-out area sites")
    rng=np.random.default_rng(601)
    for mag,ratio in SCENARIOS:
        sc=trials[(trials.mag==mag)&(trials.ratio==ratio)] if len(trials) else trials
        train=sc[(sc.kind=="area_train")&(sc.mu==0)&sc.matched&sc.detected] if len(sc) else sc
        # Conservative scale, fit from 90th percentile of correctly associated
        # stationary nulls. Do not tune using either real moving candidate.
        if len(train)>=30 and train.site.nunique()>=10:
            scale=max(1.,float(np.quantile(train.q,.9)/np.sqrt(chi2.ppf(.9,2))))
            cal="CALIBRATED_NULL_SCALE"
        else:
            scale=1.; cal="INSUFFICIENT_NULLS"
        factors[(mag,ratio)]=(scale,cal)
        for mu in MOTIONS:
            sub=sc[sc.mu==mu].copy() if len(sc) else sc.copy()
            if len(sub):
                nominal=sub.detected&(sub.q>=5*scale)
                sub["hit"]=nominal if mu==0 else (nominal&sub.matched&(sub.q_error<=3*scale))
                vals=sub[sub.kind=="area_test"].groupby("site").hit.mean()
            else: vals=pd.Series(dtype=float)
            # Missing image/registration failures unknown; no usable pair zero
            # under the specified single-pair pipeline. Denominator includes
            # all randomly selected held-out geometry sites.
            v=tests.site.map(vals).to_numpy(dtype=float)
            nopair=tests.status.eq("NO_PAIR").to_numpy()
            v[nopair]=0
            missing=~np.isfinite(v)
            low=np.nan_to_num(v,nan=0.)
            high=np.where(missing,1.,v)
            # Resample sites, not individual repeats. Lower-bound sampling
            # interval is not a bound on unmeasured sites or PSF model error.
            bs=low[rng.integers(0,n,size=(1000,n))].mean(axis=1)*frac
            csub=sub[sub.kind=="candidate"] if len(sub) else sub
            cc=csub.groupby("site").hit.mean() if len(csub) else pd.Series(dtype=float)
            rows.append(dict(mag=mag,ratio=ratio,mu=mu,calibration=cal,scale=scale,
                null_training_trials=len(train),null_training_sites=train.site.nunique() if len(train) else 0,
                area_sites=n,unknown_area_sites=int(missing.sum()),
                no_pair_area_sites=int(nopair.sum()),conditional_area_fraction_lower=float(low.mean()*frac),
                conditional_area_fraction_upper=float(high.mean()*frac),
                lower_estimate_bootstrap_p16=float(np.quantile(bs,.16)),
                lower_estimate_bootstrap_p84=float(np.quantile(bs,.84)),
                lower_estimate_bootstrap_p025=float(np.quantile(bs,.025)),
                lower_estimate_bootstrap_p975=float(np.quantile(bs,.975)),
                effective_area_lower_deg2=float(low.mean()*info["geometric_area_deg2"]),
                effective_area_upper_deg2=float(high.mean()*info["geometric_area_deg2"]),
                candidate_sites_tested=len(cc),
                candidate_sites_recovery_ge_half=int((cc>=.5).sum())))
    res=pd.DataFrame(rows); res.to_csv(out/"empirical_area.csv",index=False)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots(figsize=(8,5))
        for (mag,ratio),g in res[res.mu>0].groupby(["mag","ratio"]):
            g=g.sort_values("mu")
            x=g.mu.to_numpy(); lo=g.conditional_area_fraction_lower.to_numpy()*100
            hi=g.conditional_area_fraction_upper.to_numpy()*100
            ax.plot(x,lo,"o-",label="m444=%g, flux ratio=%g"%(mag,ratio))
            ax.fill_between(x,lo,hi,alpha=.12)
        ax.axhline(frac*100,ls="--",color=".4",label="Geometric overlap")
        ax.set(xlabel="Injected apparent motion (mas/yr)",ylabel="Effective recovery-weighted area (%)",
               ylim=(0,100),title="Pilot empirical recovery; shading: missing-site range")
        ax.legend(fontsize=8); fig.tight_layout()
        fig.savefig(out/"empirical_area.png",dpi=180); plt.close(fig)
    except Exception as exc:
        say("Plot failed; numerical outputs retained: "+str(exc))
    if len(trials):
        t=trials.copy()
        t["scale"]=[factors[(m,r)][0] for m,r in zip(t.mag,t.ratio)]
        t["hit"]=t.detected&(t.q>=5*t.scale)&((t.mu==0)|(t.matched&(t.q_error<=3*t.scale)))
        t.to_csv(out/"injection_trials.csv.gz",index=False)
        t[t.kind=="candidate"].groupby(["site","mag","ratio","mu"]).agg(
            n=("hit","size"),recovery=("hit","mean"),detected=("detected","mean")
            ).reset_index().merge(sites[["site","candidate_id"]],on="site").to_csv(
                out/"candidate_local_recovery.csv",index=False)
    report=dict(status="PILOT_EMPIRICAL_RECOVERY_NOT_PUBLICATION_FINAL",
        reference_area_deg2=info["reference_wht_area_deg2"],
        geometry_fraction=frac,site_status=sites.groupby(["kind","status"]).size().to_dict(),
        notes=["Area fractions integrated over uniformly sampled grid cells in the geometric mask; zero outside mask for this analysis.",
               "mu=0 rows are false-positive fractions, not motion sensitivity.",
               "One pre-selected i2d pair per site; a failed registration is unknown, not proof of no detectable motion.",
               "Matched local controls are not spectroscopically classified galaxies. Gaussian PSF injections with width perturbations.",
               "Candidate-site injections probe nearby positions, not actual candidate-specific motion detectability.",
               "Apparent motion only, no parallax or population distribution; nominal 5 Mahalanobis threshold is not verified at 5-sigma false-alarm probability.",
               "No observed source flux is used to tune scenarios or calibrate null threshold.",
               "Point estimates depend on finite sampling and the adopted photometric/motion scenarios."])
    report["site_status"]={str(k):int(v) for k,v in report["site_status"].items()}
    (out/"summary_stage2.json").write_text(json.dumps(report,indent=2)+"\n")
    say(res.to_string(index=False))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    ap.add_argument("--out",type=Path,default=ROOT/"Dave125_PM_stage2")
    ap.add_argument("--root",type=Path,default=ROOT)
    ap.add_argument("--sites",type=int,default=300)
    ap.add_argument("--repeats",type=int,default=3)
    ap.add_argument("--seed",type=int,default=20261205)
    ap.add_argument("--download",action="store_true")
    ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args(); self_test()
    if a.self_test: return
    if a.sites<60 or a.repeats<2: ap.error("Require >=60 sites and >=2 repeats")
    out=a.out.resolve(); out.mkdir(parents=True,exist_ok=True)
    info,rows,pairs,keep,grid,cand,ra,dec=reconstruct(a.phase1)
    ng=len(grid); eligible=np.flatnonzero(grid.geometric.to_numpy(dtype=bool)&(grid.wht>0))
    if a.sites>len(eligible): raise ValueError("Too many sample sites")
    rng=np.random.default_rng(a.seed); sample=rng.choice(eligible,a.sites,replace=False)
    ntrain=a.sites//3
    ids=np.r_[sample,np.arange(ng,ng+len(cand))]
    pair=select_pairs(a.phase1,info,rows,pairs,keep,ids)
    sites=pd.DataFrame(dict(site=ids,ra_deg=ra[ids],dec_deg=dec[ids],
        kind=["area_train"]*ntrain+["area_test"]*(a.sites-ntrain)+["candidate"]*len(cand),
        candidate_id=[-1]*a.sites+cand.candidate_id.tolist(),
        ref_index=pair[:,0],second_index=pair[:,1]))
    sites["ref_file"]=[rows[i]["filename"] if i>=0 else "" for i in pair[:,0]]
    sites["second_file"]=[rows[i]["filename"] if i>=0 else "" for i in pair[:,1]]
    signature=hashlib.sha256(sites.to_csv(index=False).encode()+
        Path(__file__).read_bytes()+str(a.repeats).encode()+info["grid_signature"].encode()).hexdigest()[:16]
    work=out/("work_"+signature); work.mkdir(exist_ok=True)
    patches=work/"patches"; patches.mkdir(exist_ok=True)
    downloads=work/"downloads"; downloads.mkdir(exist_ok=True)
    results=work/"sites"; results.mkdir(exist_ok=True)
    sites.to_csv(out/"site_plan.csv",index=False)
    say("Sampled %d random area sites and %d candidate sites; %d unique images"%
        (a.sites,len(cand),len(set(pair.ravel())-{-1})))
    index=p1.local_index(a.root,downloads)
    product_audit=[]
    for i in sorted(set(pair.ravel())-{-1}):
        r=rows[i]; use=ids[(pair==i).any(axis=1)]
        needed=[int(q) for q in use if not (patches/(str(q)+"_"+r["obs_id"]+".npz")).exists()]
        reason=""; status="CACHED"
        try:
            if needed:
                path,owned=p1.obtain(r,index,downloads,a.download,10)
                cutouts(path,r,needed,ra,dec,patches)
                if path.parent==downloads: path.unlink(missing_ok=True)
                status="PROCESSED"
        except Exception as e:
            status="FAILED"; reason=str(e)
        count=sum((patches/(str(q)+"_"+r["obs_id"]+".npz")).exists() for q in use)
        if count<len(use): status="PARTIAL"
        product_audit.append(dict(filename=r["filename"],status=status,
            expected_patches=len(use),made_patches=count,reason=reason))
        pd.DataFrame(product_audit).to_csv(out/"product_audit.csv",index=False)
        say("%s %s %d/%d %s"%(r["filename"],status,count,len(use),reason))
    statuses=[]; alltrials=[]
    for s in sites.itertuples(index=False):
        q=int(s.site); result=results/(str(q)+".csv"); meta=results/(str(q)+".json")
        row=dict(site=q,status="NO_PAIR",reason="",n_controls=0)
        if s.ref_index>=0:
            try:
                if result.exists() and meta.exists():
                    row=json.loads(meta.read_text()); tt=pd.read_csv(result)
                else:
                    rr,ss=rows[s.ref_index],rows[s.second_index]
                    p=Patch(patches/(str(q)+"_"+rr["obs_id"]+".npz"))
                    b=Patch(patches/(str(q)+"_"+ss["obs_id"]+".npz"))
                    shift,resid,C=registration(p,b)
                    row.update(status="TESTED",n_controls=len(resid),
                        shift_e_mas=float(shift[0]*1000),shift_n_mas=float(shift[1]*1000),
                        control_sigma_e_mas=float(np.sqrt(C[0,0])*1000),
                        control_sigma_n_mas=float(np.sqrt(C[1,1])*1000),
                        control_cov_en_mas2=float(C[0,1]*1e6),
                        noise_ratio_ref=p.noise_ratio,noise_ratio_second=b.noise_ratio,
                        baseline_year=float((b.mjd-p.mjd)/365.25),
                        band_second=b.band)
                    rg=np.random.default_rng(np.random.SeedSequence([a.seed,q]))
                    tt=[]
                    for mag,ratio in SCENARIOS:
                        for mu in MOTIONS:
                            for k in range(a.repeats):
                                r=one_trial(p,b,shift,resid,C,mag,ratio,mu,rg)
                                tt.append(dict(site=q,kind=s.kind,mag=mag,ratio=ratio,mu=mu,repeat=k,**r))
                    tt=pd.DataFrame(tt); tt.to_csv(result,index=False)
                    meta.write_text(json.dumps(row))
                alltrials.append(tt)
            except Exception as e:
                row.update(status="UNKNOWN",reason=str(e))
        statuses.append(row)
        say("SITE %d %s controls=%d %s"%(q,row["status"],row["n_controls"],row["reason"]))
        sites.merge(pd.DataFrame(statuses),on="site",how="left").to_csv(out/"site_audit.csv",index=False)
    sites=sites.merge(pd.DataFrame(statuses),on="site")
    t=pd.concat(alltrials,ignore_index=True) if alltrials else pd.DataFrame(
        columns=["site","kind","mag","ratio","mu","matched","detected","q","q_error"])
    summarize(sites,t,info,out)

if __name__=="__main__":
    main()
