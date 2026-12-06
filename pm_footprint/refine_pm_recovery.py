"""Stage 3: blind association audit and expanded recovery, reusing stage-2 patches.

No change to stage-1/2 modules or caches. Existing TESTED sites are re-used;
registration failures remain unknown. Association never sees the true injected
late position or injected flux ratio. Truth is used only to score recovery.
PSF option: circular mixture constrained to official resampled EE and core
FWHM, or externally supplied oversampled FITS PSFs with PIXELSCL in arcsec.
The circular model is a PSF proxy, not a field/epoch-specific empirical PSF.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, maximum_filter, map_coordinates
from scipy.optimize import nnls, least_squares
from scipy.special import erf
from scipy.stats import chi2
from astropy.io import fits
from . import empirical_pm_recovery as old
from . import local_pm_sensitivity as p1

KNOWN={387132:(26.198,23.,'F410M'),1651050:(25.180,57.6,'F356W')}
# STScI JDox NIRCam PSFs, Tables 1 (empirical native FWHM) and 3
# (simulated resampled EE50/EE80): arcsec. Core width is a proxy for i2d.
EE={"F356W":(.116,.105,.246),"F410M":(.137,.110,.277),"F444W":(.145,.113,.291)}
MAGS=[24.2,25.2,26.2]
RATIOS=[.03,.1,.3,1.,3.]
MUS=[0.,10.,20.,23.,50.,57.6,100.,200.,400.,800.]
def say(x): print(x,flush=True)

class Profile:
    def __init__(self,band,mode,psfdir=None):
        self.mode=mode
        self.fwhm,r50,r80=EE[band]
        if mode=="ee":
            self.sig=np.array([.65,1.,1.4,2.4,4.,8.])*self.fwhm/2.355
            A=np.vstack([np.ones(len(self.sig)),
               1-np.exp(-r50**2/(2*self.sig**2)),
               1-np.exp(-r80**2/(2*self.sig**2)),
               (np.exp(-(self.fwhm/2)**2/(2*self.sig**2))-.5)*(self.fwhm/self.sig)**2])
            self.w,err=nnls(A,np.array([1.,.5,.8,0.]))
            if err>.01: raise ValueError("EE fit failed")
            self.radius=8*self.sig.max()
        elif mode=="gaussian":
            self.sig=np.array([self.fwhm/2.355]); self.w=np.array([1.])
            self.radius=6*self.sig.max()
        elif mode=="fits":
            path=psfdir/(band+".fits")
            with fits.open(path) as h:
                hd=next((v for v in h if v.data is not None and v.data.ndim==2
                      and 0<float(v.header.get("PIXELSCL",99))<.03),None)
                if hd is None: raise ValueError("Require oversampled PSF with PIXELSCL: "+str(path))
                z=np.array(hd.data,float); self.scale=float(hd.header["PIXELSCL"])
            if not np.isfinite(z).all() or z.min()<-1e-8*z.max() or z.max()<=0:
                raise ValueError("Invalid PSF "+str(path))
            self.z=np.maximum(z,0); self.z/=self.z.sum()
            # Center by intensity centroid in a compact core.
            yy,xx=np.indices(z.shape); py,px=np.unravel_index(self.z.argmax(),z.shape)
            k=(xx-px)**2+(yy-py)**2<=(.15/self.scale)**2
            a=self.z*k; self.center=np.array([(a*xx).sum(),(a*yy).sum()])/a.sum()
            self.radius=min(2.,self.scale*min(z.shape)/2-.1)
            if self.radius<.5: raise ValueError("PSF stamp too small")
        else: raise ValueError(mode)

    def pixels(self,x,y,cx,cy,pix,stretch=1.,angle=0.):
        # Pixel-integrated radial mixture, or numerical quadrature for PSF FITS.
        dx=(x-cx)*pix/stretch; dy=(y-cy)*pix/stretch
        if self.mode!="fits":
            half=pix/stretch/2
            result=np.zeros_like(dx,dtype=float)
            for w,s in zip(self.w,self.sig):
                if w==0: continue
                u=np.sqrt(2)*s
                result+=w*.25*(erf((dx+half)/u)-erf((dx-half)/u))*(
                    erf((dy+half)/u)-erf((dy-half)/u))
            return result
        ca,sa=np.cos(angle),np.sin(angle)
        result=np.zeros_like(dx,dtype=float)
        for ix in (-1/3,0,1/3):
            for iy in (-1/3,0,1/3):
                a=dx+ix*pix/stretch; b=dy+iy*pix/stretch
                u=(ca*a+sa*b)/self.scale+self.center[0]
                v=(-sa*a+ca*b)/self.scale+self.center[1]
                result+=map_coordinates(self.z,[v,u],order=1,mode="constant",cval=0,
                                        prefilter=False)
        return result/9*(pix/stretch/self.scale)**2

class Frame:
    def __init__(self,p,profile):
        self.p=p; self.profile=profile
        # PSF weighted flux-noise calibration on the original image.
        # Keep the existing matched-filter detection noise conservative;
        # use fitted total flux with the profile's core throughput correction.
        self.rad=max(3,int(np.ceil(3*p.s)))
        yy,xx=np.mgrid[-self.rad:self.rad+1,-self.rad:self.rad+1]
        model=profile.pixels(xx,yy,0,0,p.pix)
        gauss=np.exp(-(xx**2+yy**2)/(2*p.s**2))/(2*np.pi*p.s**2)
        self.through=float((gauss*model).sum()/(gauss**2).sum())
        if not .1<self.through<2: raise ValueError("Bad PSF core throughput")
        self.noise=p.noise/self.through
        self.response=p.response

    def injected(self,sky,flux,rng):
        p=self.p; x,y=p.xy(sky); rr=int(np.ceil(self.profile.radius/p.pix*1.1))+1
        x0,x1=max(0,int(x)-rr),min(p.clean.shape[1],int(x)+rr+1)
        y0,y1=max(0,int(y)-rr),min(p.clean.shape[0],int(y)+rr+1)
        if not (0<=round(x)<p.clean.shape[1] and 0<=round(y)<p.clean.shape[0]):
            return None
        if not p.valid[int(round(y)),int(round(x))] or x1<=x0 or y1<=y0: return None
        yy,xx=np.mgrid[y0:y1,x0:x1]
        # Deliberate modest mismatch between injected and fitted PSF.
        m=self.profile.pixels(xx,yy,x,y,p.pix,stretch=rng.uniform(.95,1.05),
                             angle=rng.uniform(0,2*np.pi))
        return x0,x1,y0,y1,m*flux/(p.sr*1e12)

    def candidates(self,sky,radius,inj=None,threshold=3.):
        """All resolvable peaks in search circle, not just brightest."""
        p=self.p; x,y=p.xy(sky); search=radius/p.pix
        pad=int(np.ceil(search+12*p.s+5))
        x0,x1=max(0,int(x)-pad),min(p.clean.shape[1],int(x)+pad+1)
        y0,y1=max(0,int(y)-pad),min(p.clean.shape[0],int(y)+pad+1)
        if x1-x0<7 or y1-y0<7:return []
        im=p.clean[y0:y1,x0:x1].copy()
        if inj is not None:
            a,b,c,d,m=inj; aa,bb=max(a,x0),min(b,x1); cc,dd=max(c,y0),min(d,y1)
            if bb>aa and dd>cc:
                im[cc-y0:dd-y0,aa-x0:bb-x0]+=m[cc-c:dd-c,aa-a:bb-a]
        valid=p.valid[y0:y1,x0:x1]; er=p.err[y0:y1,x0:x1]
        # Local coordinates in the search cutout. Add its origin exactly
        # once when comparing against the patch-frame search center below.
        # Using mgrid[y0:y1,x0:x1] here double-counted the origin, rejecting
        # even bright isolated sources at nonzero offsets.
        yy,xx=np.indices(im.shape)
        resp=p.response_of(im)
        nms=max(1,int(round(p.s)))
        keep=(resp==maximum_filter(resp,size=2*nms+1))&valid
        keep&=((xx+x0-x)**2+(yy+y0-y)**2<=search**2)&(resp>threshold*p.noise)
        ys,xs=np.nonzero(keep)
        order=np.argsort(resp[ys,xs])[::-1]
        found=[]
        for k in order[:30]:
            py,px=int(ys[k]),int(xs[k]); rad=self.rad
            u0,u1=max(0,px-rad),min(im.shape[1],px+rad+1)
            v0,v1=max(0,py-rad),min(im.shape[0],py+rad+1)
            good=valid[v0:v1,u0:u1]
            if good.size<(2*rad+1)**2*.8 or good.mean()<.9: continue
            U,V=np.meshgrid(np.arange(u0,u1),np.arange(v0,v1)); U,V=U[good],V[good]
            data=im[v0:v1,u0:u1][good]; error=er[v0:v1,u0:u1][good]
            bg=float(np.median(data))
            flux0=max((data.max()-bg)*2*np.pi*p.s**2/self.through,1e-9)
            def res(t):
                flux,cx,cy,bg=t
                model=self.profile.pixels(U,V,cx,cy,p.pix)
                return (flux*model+bg-data)/error
            try:
                opt=least_squares(res,[flux0,px,py,bg],
                    bounds=([0,px-1.5,py-1.5,-np.inf],[np.inf,px+1.5,py+1.5,np.inf]),
                    max_nfev=30)
                if not opt.success:continue
                f,cx,cy,bg=opt.x
                if max(abs(cx-px),abs(cy-py))>1.48:continue
                pos=p.sky([cx+x0,cy+y0]); snr=f/self.noise
                if snr<5 or np.linalg.norm(pos-sky)>radius:continue
                if any(np.linalg.norm(pos-q[0])<.5*self.profile.fwhm for q in found):continue
                found.append((pos,float(snr),float(f*p.sr*1e12)))
            except (ValueError,np.linalg.LinAlgError):continue
        return found

def associate(a,b,shift,anchor,inj1,inj2,radius,wide_prior):
    # A catalog position is the only position prior. No injected ratio used.
    first=a.candidates(anchor,max(.12,2*a.p.pix),inj1)
    if len(first)!=1:return None,"REF_MISSING_OR_AMBIGUOUS"
    ref=first[0]; center=ref[0]+shift
    late=b.candidates(center,radius,inj2)
    if not late:return None,"SECOND_MISSING"
    # If the second-epoch object is already a different object at the first
    # epoch, reject that match. This uses the injected *observed* first image,
    # not the pre-injection truth/background. Conservative in crowded areas.
    # Detect early competitors once, rather than repeatedly fitting each.
    competitors=a.candidates(ref[0],radius+.20,inj1)
    viable=[]
    for cand in late:
        ratio=cand[2]/ref[2]
        lo,hi=(.45,2.2) if a.p.band==b.p.band else wide_prior
        if not lo<=ratio<=hi:continue
        back=cand[0]-shift
        veto=any(np.linalg.norm(c[0]-ref[0])>.12 and
                 np.linalg.norm(c[0]-back)<.12 for c in competitors)
        if not veto:viable.append(cand)
    if not viable:return None,"COLOR_OR_STATIONARY_NEIGHBOR"
    if len(viable)!=1:return None,"AMBIGUOUS_SECOND"
    return (ref,viable[0]),"ACCEPTED"

def legacy_on_same_frames(a,b,shift,C,sky,late,motion,inj1,inj2,radius):
    # Original brightest-peak association, evaluated on exactly the same
    # injected images. Includes the old Gaussian fit, so this compares the
    # combined association+fitting pipeline, not matching in isolation.
    r=dict(legacy_detected=False,legacy_matched=False,
           legacy_q=np.nan,legacy_q_error=np.nan)
    x=a.p.fit(sky,max(.12,2*a.p.pix),inj1)
    if x is None:return r
    y=b.p.fit(x[0]+shift,radius,inj2)
    if y is None or min(x[1],y[1])<5:return r
    d=y[0]-x[0]-shift
    s1=.6*a.profile.fwhm/x[1];s2=.6*b.profile.fwhm/y[1]
    inv=np.linalg.inv(C+np.eye(2)*(s1*s1+s2*s2))
    err=d-motion
    r.update(legacy_detected=True,
        legacy_matched=bool(np.linalg.norm(x[0]-sky)<max(.5*a.profile.fwhm,3*s1)
          and np.linalg.norm(y[0]-late)<max(.5*b.profile.fwhm,3*s2)),
        legacy_q=float(np.sqrt(max(0,d@inv@d))),
        legacy_q_error=float(np.sqrt(max(0,err@inv@err))))
    return r

def trial(a,b,shift,residual,C,mag,ratio,mu,rng,maxmu,wide_prior,paired=False):
    dt=(float(b.p.mjd)-float(a.p.mjd))/365.25
    sky=rng.uniform(-3.5,3.5,2)
    theta=rng.uniform(0,2*np.pi)
    motion=mu*dt/1000*np.array([np.cos(theta),np.sin(theta)])
    late=sky+shift+motion+residual[rng.integers(len(residual))]
    flux=10**((23.9-mag)/2.5)
    f2=flux*(1 if b.p.band=="F444W" else ratio)
    inj1=a.injected(sky,flux,rng);inj2=b.injected(late,f2,rng)
    r=dict(q=np.nan,q_error=np.nan,matched=False,detected=False,reason="MASKED",
           snr1=np.nan,snr2=np.nan,ratio_fit=np.nan,dx_mas=np.nan,dy_mas=np.nan,
           theta=theta)
    radius=.10+maxmu*abs(dt)/1000
    if paired:
        r.update(legacy_detected=False,legacy_matched=False,legacy_q=np.nan,legacy_q_error=np.nan)
    if inj1 is None or inj2 is None:return r
    if paired:
        r.update(legacy_on_same_frames(a,b,shift,C,sky,late,motion,inj1,inj2,radius))
    result,reason=associate(a,b,shift,sky,inj1,inj2,radius,wide_prior)
    r["reason"]=reason
    if result is None:return r
    x,y=result; d=y[0]-x[0]-shift
    s1=.6*a.profile.fwhm/x[1];s2=.6*b.profile.fwhm/y[1]
    cov=C+np.eye(2)*(s1*s1+s2*s2); iv=np.linalg.inv(cov)
    err=d-motion
    match=(np.linalg.norm(x[0]-sky)<max(.5*a.profile.fwhm,3*s1) and
           np.linalg.norm(y[0]-late)<max(.5*b.profile.fwhm,3*s2))
    r.update(q=float(np.sqrt(max(0,d@iv@d))),q_error=float(np.sqrt(max(0,err@iv@err))),
             matched=bool(match),detected=True,snr1=x[1],snr2=y[1],
             ratio_fit=y[2]/x[2],dx_mas=d[0]*1000,dy_mas=d[1]*1000)
    return r

def load_stage2(path,phase1):
    info=json.loads((phase1/"summary.json").read_text())
    plan=path/"site_plan.csv"
    signature=hashlib.sha256(plan.read_bytes()+Path(old.__file__).read_bytes()+
                b"3"+info["grid_signature"].encode()).hexdigest()[:16]
    work=path/("work_"+signature)
    if not (work/"patches").is_dir():raise RuntimeError("Exact stage-2 cache not found: "+str(work))
    sites=pd.read_csv(path/"site_audit.csv")
    if len(sites)!=425 or not sites.site.is_unique:raise ValueError("Expected original 425 site audit")
    return info,sites,work

def patches_for_site(row,work):
    a=work/"patches"/(str(row.site)+"_"+row.ref_file.removesuffix("_i2d.fits")+".npz")
    b=work/"patches"/(str(row.site)+"_"+row.second_file.removesuffix("_i2d.fits")+".npz")
    return old.Patch(a),old.Patch(b)

def targeted_pair(cid,site,phase1,work,root,download,out):
    # Select among cached phase-1 samples using the actual paper's second filter.
    # A single i2d pair matching that band is not the full original astrometry.
    info,rows,pairs,keep,grid,cand,ra,dec=old.reconstruct(phase1)
    allowed=[(i,j) for i,j in pairs if rows[j]["band"]==KNOWN[cid][2]]
    pair=old.select_pairs(phase1,info,rows,allowed,keep,np.array([site],int))[0]
    if min(pair)<0:raise RuntimeError("No phase-1 pair in required "+KNOWN[cid][2])
    # Reuse all existing patch files. Download ONLY if target patch absent.
    cache=out/"target_patches";cache.mkdir(exist_ok=True)
    downloads=out/"target_downloads";downloads.mkdir(exist_ok=True)
    index=p1.local_index(root,downloads)
    from .resume_empirical_pm import obtain_resumable
    pp=[]; names=[]
    for i in pair:
        r=rows[i]; name=str(site)+"_"+r["obs_id"]+".npz"
        path=work/"patches"/name
        if not path.exists():
            path=cache/name
            if not path.exists():
                f,owned=obtain_resumable(r,index,downloads,download,10)
                old.cutouts(f,r,[site],ra,dec,cache)
                if f.parent==downloads and path.exists(): f.unlink(missing_ok=True)
        pp.append(old.Patch(path));names.append(r["filename"])
    return pp,names

def calibration(trials,keys):
    train=trials[(trials.kind=="area_train")&(trials.mu==0)&trials.detected&trials.matched]
    scales={}
    for k,g in train.groupby(keys):
        if len(g)>=30 and g.site.nunique()>=10:
            scales[k]=(max(1.,float(np.quantile(g.q,.9)/np.sqrt(chi2.ppf(.9,2)))),"CALIBRATED")
    return scales

def summarize(t,sites,info,out):
    keys=["mag","ratio"]
    scales=calibration(t,keys)
    t=t.copy()
    t["scale"]=[scales.get((m,r),(1.,"INSUFFICIENT_NULLS"))[0] for m,r in zip(t.mag,t.ratio)]
    t["calibration"]=[scales.get((m,r),(1.,"INSUFFICIENT_NULLS"))[1] for m,r in zip(t.mag,t.ratio)]
    t["hit"]=t.detected&(t.q>=5*t.scale)&((t.mu==0)|(t.matched&(t.q_error<=3*t.scale)))
    if "legacy_q" in t.columns:
        prev=t.rename(columns={"detected":"new_detected","matched":"new_matched","q":"new_q",
                               "q_error":"new_q_error","legacy_detected":"detected",
                               "legacy_matched":"matched","legacy_q":"q",
                               "legacy_q_error":"q_error"})
        oldsc=calibration(prev,keys)
        t["legacy_scale"]=[oldsc.get((m,r),(1.,"INSUFFICIENT_NULLS"))[0] for m,r in zip(t.mag,t.ratio)]
        t["legacy_calibration"]=[oldsc.get((m,r),(1.,"INSUFFICIENT_NULLS"))[1] for m,r in zip(t.mag,t.ratio)]
        t["legacy_hit"]=t.legacy_detected&(t.legacy_q>=5*t.legacy_scale)&(
           (t.mu==0)|(t.legacy_matched&(t.legacy_q_error<=3*t.legacy_scale)))
        tt=t[t.kind=="area_test"].copy()
        tt["wrong_new"]=tt.detected&~tt.matched
        tt["wrong_legacy"]=tt.legacy_detected&~tt.legacy_matched
        tt.groupby(["mag","ratio","mu"],as_index=False).agg(
            trials=("hit","size"),new_hits=("hit","sum"),legacy_hits=("legacy_hit","sum"),
            new_wrong=("wrong_new","sum"),legacy_wrong=("wrong_legacy","sum"),
            new_calibration=("calibration","first"),legacy_calibration=("legacy_calibration","first")
        ).to_csv(out/"paired_comparison.csv",index=False)
    t.to_csv(out/"trials.csv.gz",index=False)
    tests=sites[sites.kind=="area_test"]; frac=info["geometric_area_deg2"]/info["reference_wht_area_deg2"]
    records=[];rng=np.random.default_rng(145)
    for (mag,ratio,mu),g in t[t.kind=="area_test"].groupby(["mag","ratio","mu"]):
        p=g.groupby("site").hit.mean()
        v=tests.site.map(p).to_numpy(dtype=float,copy=True)
        v[tests.status.eq("NO_PAIR").to_numpy()]=0
        miss=~np.isfinite(v); low=np.nan_to_num(v,nan=0.)
        hi=np.where(miss,1.,v); n=len(v)
        bs=low[rng.integers(n,size=(1000,n))].mean(1)*frac
        records.append(dict(mag=mag,ratio=ratio,mu=mu,scale=g.scale.iloc[0],
            calibration=g.calibration.iloc[0],area_fraction_lower=low.mean()*frac,
            area_fraction_upper=hi.mean()*frac,bootstrap_lo=np.quantile(bs,.025),
            bootstrap_hi=np.quantile(bs,.975),unknown_sites=int(miss.sum()),
            n_tested_trials=len(g),wrong_associations=int((g.detected&~g.matched).sum()),
            false_positives=int(g.hit.sum()) if mu==0 else np.nan))
    pd.DataFrame(records).to_csv(out/"area.csv",index=False)
    # Spatially resolved recovery table for population integration. Do not
    # mix ratios between F356W/F410M. Same-band simulations have ratio ignored.
    t.groupby(["site","kind","band_second","mag","ratio","mu"]).agg(
        n=("hit","size"),recovery=("hit","mean"),calibration=("calibration","first")
    ).reset_index().to_csv(out/"site_recovery.csv.gz",index=False)
    target=t[t.kind=="target"]
    if len(target):
        target.groupby(["site","band_second","mag","ratio","mu"]).agg(
            n=("hit","size"),recovered=("hit","sum"),false_or_recovery=("hit","mean"),
            wrong_associations=("matched",lambda x: int((~x).sum())),
            calibration=("calibration","first")).reset_index().to_csv(out/"target_recovery.csv",index=False)
    say(pd.DataFrame(records).to_string(index=False))

def self_test():
    import tempfile
    rng=np.random.default_rng(123)
    with tempfile.TemporaryDirectory() as d:
        def build(band,mjd):
            p=Path(d)/(band+".npz"); im=rng.normal(0,.002,(301,301)).astype("f4")
            old.atomic_npz(p,im=im,err=np.full_like(im,.002),valid=np.ones_like(im,bool),
                J=np.eye(2)/.06,center=np.array([150.,150.]),sr=(.06/206264.806)**2,
                pix=.06,band=band,mjd=mjd)
            return Frame(old.Patch(p),Profile(band,"ee"))
        a=build("F444W",60000); b=build("F356W",60730.5)
        r=trial(a,b,np.zeros(2),np.zeros((8,2)),np.eye(2)*1e-8,22.,.3,50.,rng,100.,(.02,4.))
        assert r["matched"] and r["detected"] and r["q"]>5,r
        assert 60<np.hypot(r["dx_mas"],r["dy_mas"])<140,r
        # Regression: search cutouts have nonzero origins in all quadrants.
        # The injected source must be found without relying on the crop origin.
        for pos in (np.array([-2.1,1.3]),np.array([2.4,-1.6]),np.array([.02,-.03])):
            injected=a.injected(pos,2.,rng)
            found=a.candidates(pos,.12,injected)
            assert len(found)==1 and np.linalg.norm(found[0][0]-pos)<.03,(pos,found)
        # Isolated stationary source must also be associated correctly.
        sky=np.array([.02,-.03]); early=a.injected(sky,2.,rng); late=b.injected(sky,.6,rng)
        ans,reason=associate(a,b,np.zeros(2),sky,early,late,.3,(.02,4.))
        assert ans is not None,reason
        # Deterministic association unit tests with a stationary unrelated
        # early+late source, and with two plausible second-epoch objects.
        class Mock:
            def __init__(self,band,lists):
                from types import SimpleNamespace
                self.p=SimpleNamespace(band=band,pix=.06)
                self.lists=iter(lists)
            def candidates(self,*args): return next(self.lists)
        ref=(np.array([0.,0.]),20.,1.)
        other=(np.array([.25,0.]),20.,.3)
        true=(np.array([0.,.10]),20.,.3)
        ans,why=associate(Mock("F444W",[[ref],[ref,other]]),Mock("F356W",[[other,true]]),
                         np.zeros(2),np.zeros(2),None,None,.4,(.02,4.))
        assert why=="ACCEPTED" and np.allclose(ans[1][0],true[0])
        ans,why=associate(Mock("F444W",[[ref],[ref]]),Mock("F356W",[[other,true]]),
                         np.zeros(2),np.zeros(2),None,None,.4,(.02,4.))
        assert why=="AMBIGUOUS_SECOND" and ans is None
    say("Synthetic PSF flux, isolated-source association and motion test passed")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    root=old.ROOT
    ap.add_argument("--phase1",type=Path,default=root/"Dave125_PM_revision")
    ap.add_argument("--phase2",type=Path,default=root/"Dave125_PM_stage2")
    ap.add_argument("--out",type=Path,default=root/"Dave125_PM_stage3")
    ap.add_argument("--root",type=Path,default=root)
    ap.add_argument("--mode",choices=["compare","grid","targets"],default="compare")
    ap.add_argument("--psf",choices=["gaussian","ee","fits"],default="ee")
    ap.add_argument("--psfdir",type=Path)
    ap.add_argument("--repeats",type=int,default=3)
    ap.add_argument("--target-repeats",type=int,default=100)
    ap.add_argument("--maxmu",type=float,default=100.)
    ap.add_argument("--target-colors",type=Path,help="CSV candidate_id,ratio_f356w,ratio_f410m; optional measured/model alternatives, with provenance")
    ap.add_argument("--download-targets",action="store_true")
    ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args()
    self_test()
    if a.self_test:return
    if a.psf=="fits" and a.psfdir is None:ap.error("--psfdir required")
    if a.mode=="grid" and a.maxmu<max(MUS):ap.error("grid requires --maxmu >=800")
    if min(a.repeats,a.target_repeats)<1:ap.error("positive repeats required")
    info,sites,work=load_stage2(a.phase2,a.phase1)
    profiles={b:Profile(b,a.psf,a.psfdir) for b in EE}
    # Broad color prior, independently specified, no truth-specific cut.
    wide_prior=(.02,4.)
    colors=pd.read_csv(a.target_colors) if a.target_colors else None
    if colors is not None and not {"candidate_id","ratio_f356w","ratio_f410m"}.issubset(colors):
        raise ValueError("Target color CSV schema invalid")
    sig=hashlib.sha256(Path(__file__).read_bytes()+str(vars(a)).encode()+
            (a.target_colors.read_bytes() if a.target_colors else b"")+
            (b"".join((a.psfdir/(b+".fits")).read_bytes() for b in sorted(EE)) if a.psf=="fits" else b"")
            ).hexdigest()[:12]
    out=a.out/(a.mode+"_"+a.psf+"_"+sig);out.mkdir(parents=True,exist_ok=True)
    cache=out/"sites";cache.mkdir(exist_ok=True)
    frames=[]; audit=[]
    selected=sites[sites.status=="TESTED"]
    if a.mode=="targets":selected=selected[selected.candidate_id.isin(KNOWN)]
    if a.mode=="grid":selected=selected[selected.kind.isin(["area_train","area_test"])]
    for row in selected.itertuples(index=False):
        q=int(row.site); f=cache/(str(q)+".csv"); meta=cache/(str(q)+".json")
        try:
            if f.exists() and meta.exists():
                t=pd.read_csv(f);rec=json.loads(meta.read_text())
            else:
                if a.mode=="targets":
                    (p,b),names=targeted_pair(int(row.candidate_id),q,a.phase1,work,a.root,
                                             a.download_targets,out)
                    mag,mu,band=KNOWN[int(row.candidate_id)]
                    rr=[.03,.1,.3,1.]
                    if colors is not None:
                        val=colors[colors.candidate_id==row.candidate_id]["ratio_"+band.lower()].dropna()
                        rr=sorted(set(rr+[float(v) for v in val if .02<=v<=4]))
                    scenarios=[(mag,r) for r in rr]; mus=[0.,mu];reps=a.target_repeats;kind="target"
                else:
                    p,b=patches_for_site(row,work);names=[row.ref_file,row.second_file]
                    scenarios=old.SCENARIOS if a.mode=="compare" else [(m,r) for m in MAGS for r in RATIOS]
                    mus=old.MOTIONS if a.mode=="compare" else MUS
                    reps=a.repeats;kind=row.kind
                shift,resid,C=old.registration(p,b)
                A,B=Frame(p,profiles[p.band]),Frame(b,profiles[b.band])
                rg=np.random.default_rng(np.random.SeedSequence([20261206,q]))
                records=[]
                for mag,ratio in scenarios:
                    for mu in mus:
                        for k in range(reps):
                            result=trial(A,B,shift,resid,C,mag,ratio,mu,rg,a.maxmu,wide_prior,paired=(a.mode=="compare"))
                            records.append(dict(site=q,kind=kind,candidate_id=row.candidate_id,
                                band_second=b.band,mag=mag,ratio=ratio,mu=mu,repeat=k,**result))
                t=pd.DataFrame(records)
                tmp=f.with_suffix(".tmp");t.to_csv(tmp,index=False);tmp.replace(f)
                rec=dict(site=q,status="TESTED",reason="",ref_file=names[0],
                         second_file=names[1],n_controls=len(resid),baseline_year=float((b.mjd-p.mjd)/365.25),
                         mjd_ref=float(p.mjd),mjd_second=float(b.mjd))
                meta.write_text(json.dumps(rec))
            frames.append(t)
        except Exception as exc:
            rec=dict(site=q,status="UNKNOWN",reason=str(exc))
        audit.append(rec);pd.DataFrame(audit).to_csv(out/"audit.csv",index=False)
        say("SITE %d %s %s"%(q,rec["status"],rec["reason"]))
    if not frames:raise RuntimeError("No completed trials")
    t=pd.concat(frames,ignore_index=True)
    if a.mode=="targets":
        # No tuning on targets. q>=5, report conditional nominal recovery,
        # do not label calibrated significance. A field-derived scale may
        # subsequently be applied to these trials independently.
        t["hit_nominal"]=t.detected&(t.q>=5)&((t.mu==0)|(t.matched&(t.q_error<=3)))
        t.to_csv(out/"target_trials.csv.gz",index=False)
        t.groupby(["candidate_id","band_second","mag","ratio","mu"]).agg(
            n=("hit_nominal","size"),hits=("hit_nominal","sum"),
            fraction=("hit_nominal","mean"),n_detected=("detected","sum"),n_matched=("matched","sum")
        ).reset_index().to_csv(out/"target_recovery.csv",index=False)
    else:
        summarize(t,sites,info,out)
    (out/"summary.json").write_text(json.dumps(dict(mode=a.mode,psf=a.psf,
        psf_note="EE-constrained radial proxy, not empirical PSF" if a.psf=="ee" else a.psf,
        n_trials=len(t),completed_sites=len(frames),attempted_sites=len(selected),
        maxmu=a.maxmu,cache=str(work),target_color_file=str(a.target_colors),
        notes=["No fit uses injected late position or injected ratio as association prior.",
               "Rejected ambiguity is counted as failure. UNKNOWN sites retained in area bounds.",
               "Independent site-level calibration; nominal Mahalanobis threshold.",
               "Target mode only tests a selected i2d pair in the reported second band.",
               "Population integration requires original Dave photometric quadrature weights."]),indent=2))
    say("STAGE3 COMPLETE "+str(out))

if __name__=="__main__":
    main()
