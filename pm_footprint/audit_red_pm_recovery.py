"""Stage 4 controlled PSF/noise ablation on the existing real-image patches.

Three variants at identical sites, sky positions, fluxes, motion vectors and
random PSF width perturbations:
  Gaussian + stage-3 estimator;
  EE wings + stage-3 estimator (same as stage 3);
  EE wings + consistent linear-filter/weighted-fit noise.
No new FITS downloads. The old science modules and cache are unchanged.
The calibrated variant is a candidate method, not automatically a validated
survey completeness. Training nulls and held-out area sites remain separate.
"""
from __future__ import annotations
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import correlate, maximum_filter
from scipy.optimize import least_squares
from scipy.stats import chi2
from . import refine_pm_recovery as s3
from . import empirical_pm_recovery as s2

VARIANTS=("gaussian_old","ee_old","ee_consistent")
SCENARIOS=[(26.2,.1),(26.2,.3),(26.2,1.),(25.2,.3)]
MOTIONS=[0.,20.,23.,50.,57.6,100.]
# Extended search is a distinct policy from the 100 mas/yr ablation.
# Its stationary nulls are measured anew; never mix the two search radii.
GRID_MAGS=[22.2,24.2,25.2,26.2,27.2]
GRID_RATIOS=[.01,.03,.1,.3,1.,3.]
GRID_MUS=[0.,10.,20.,23.,35.,50.,57.6,75.,100.,200.,400.,800.]
ROOT=s2.ROOT

def say(x):print(x,flush=True)

def filter_kernel(profile,pix,rad):
    yy,xx=np.mgrid[-rad:rad+1,-rad:rad+1]
    P=profile.pixels(xx,yy,0.,0.,pix)
    p=P-P.mean(); norm=float(np.sum(p*p))
    if not np.isfinite(norm) or norm<=0:raise ValueError("Degenerate PSF kernel")
    return p/norm

def weighted_variance(P,error):
    w=1/np.square(error)
    den=np.sum(w*P*P)-np.sum(w*P)**2/np.sum(w)
    return 1/den if den>0 and np.isfinite(den) else np.inf

class ConsistentFrame(s3.Frame):
    """Match filter and fit in total-flux units, including fitted background."""
    def __init__(self,p,profile):
        super().__init__(p,profile)
        self.K=filter_kernel(profile,p.pix,self.rad)
        self.response=self.response_of(p.clean)
        # Local empirical noise in the same total-flux estimator, rather
        # than an ad hoc conversion of the Gaussian filter's noise.
        core=correlate(p.valid.astype(float),np.ones_like(self.K),mode="constant",cval=0)==self.K.size
        formal=np.sqrt(np.maximum(0,correlate(np.where(p.valid,p.err**2,0).astype(float),
                                            self.K**2,mode="constant",cval=0)))
        v=self.response[core]; f=formal[core]
        v=v[np.isfinite(v)];f=f[np.isfinite(f)&(f>0)]
        if len(v)<100 or len(f)<100:raise ValueError("Too few fully valid PSF stamps")
        self.empirical=float(s2.mad(v))
        self.formal=float(np.median(f))
        if not np.isfinite(self.empirical) or self.empirical<=0:raise ValueError("Invalid empirical amplitude noise")
        self.inflation=max(1.,self.empirical/self.formal)
        self.noise=max(self.empirical,self.formal)
    def response_of(self,im):
        return correlate(im,self.K,mode="reflect")
    def candidates(self,sky,radius,inj=None,threshold=3.):
        p=self.p;x,y=p.xy(sky);search=radius/p.pix
        pad=int(np.ceil(search+2*self.rad+5))
        x0,x1=max(0,int(x)-pad),min(p.clean.shape[1],int(x)+pad+1)
        y0,y1=max(0,int(y)-pad),min(p.clean.shape[0],int(y)+pad+1)
        if x1-x0<7 or y1-y0<7:return []
        im=p.clean[y0:y1,x0:x1].copy()
        if inj is not None:
            a,b,c,d,m=inj;aa,bb=max(a,x0),min(b,x1);cc,dd=max(c,y0),min(d,y1)
            if bb>aa and dd>cc:im[cc-y0:dd-y0,aa-x0:bb-x0]+=m[cc-c:dd-c,aa-a:bb-a]
        valid=p.valid[y0:y1,x0:x1];er=p.err[y0:y1,x0:x1]
        yy,xx=np.indices(im.shape);resp=self.response_of(im)
        nms=max(1,int(round(p.s)))
        keep=(resp==maximum_filter(resp,size=2*nms+1))&valid
        keep&=((xx+x0-x)**2+(yy+y0-y)**2<=search**2)&(resp>threshold*self.noise)
        ys,xs=np.nonzero(keep);order=np.argsort(resp[ys,xs])[::-1]
        found=[]
        for k in order[:30]:
            py,px=int(ys[k]),int(xs[k]);rad=self.rad
            u0,u1=max(0,px-rad),min(im.shape[1],px+rad+1)
            v0,v1=max(0,py-rad),min(im.shape[0],py+rad+1)
            good=valid[v0:v1,u0:u1]
            if good.size<(2*rad+1)**2*.8 or good.mean()<.9:continue
            U,V=np.meshgrid(np.arange(u0,u1),np.arange(v0,v1));U,V=U[good],V[good]
            data=im[v0:v1,u0:u1][good];error=er[v0:v1,u0:u1][good]
            bg=float(np.median(data));flux0=max(float(resp[py,px]),1e-9)
            def res(t):
                f,cx,cy,bg=t
                return (f*self.profile.pixels(U,V,cx,cy,p.pix)+bg-data)/error
            try:
                opt=least_squares(res,[flux0,px,py,bg],
                    bounds=([0,px-1.5,py-1.5,-np.inf],[np.inf,px+1.5,py+1.5,np.inf]),
                    max_nfev=60,x_scale="jac")
                if not opt.success:continue
                f,cx,cy,bg=opt.x
                if max(abs(cx-px),abs(cy-py))>1.48:continue
                P=self.profile.pixels(U,V,cx,cy,p.pix)
                sigma=max(self.noise,np.sqrt(weighted_variance(P,error))*self.inflation)
                if not np.isfinite(sigma):continue
                pos=p.sky([cx+x0,cy+y0]);snr=f/sigma
                if snr<5 or np.linalg.norm(pos-sky)>radius:continue
                if any(np.linalg.norm(pos-q[0])<.5*self.profile.fwhm for q in found):continue
                found.append((pos,float(snr),float(f*p.sr*1e12)))
            except (ValueError,np.linalg.LinAlgError):continue
        return found

def self_test():
    import tempfile
    s3.self_test()
    rng=np.random.default_rng(97041)
    with tempfile.TemporaryDirectory() as d:
        def build(band,mjd):
            p=Path(d)/(band+".npz");im=rng.normal(0,.002,(301,301)).astype("f4")
            s2.atomic_npz(p,im=im,err=np.full_like(im,.002),valid=np.ones_like(im,bool),
                J=np.eye(2)/.06,center=np.array([150.,150.]),sr=(.06/206264.806)**2,
                pix=.06,band=band,mjd=mjd)
            return ConsistentFrame(s2.Patch(p),s3.Profile(band,"ee"))
        a=build("F444W",60000);b=build("F356W",60730.5)
        for frame in (a,b):
            K=frame.K;assert abs(K.sum())<1e-9
            yy,xx=np.mgrid[-frame.rad:frame.rad+1,-frame.rad:frame.rad+1]
            P=frame.profile.pixels(xx,yy,0,0,frame.p.pix)
            assert abs((K*P).sum()-1)<1e-9
            assert np.isclose(weighted_variance(P,np.full_like(P,.002)),.002**2*np.sum(K*K))
            assert .7<frame.empirical/frame.formal<1.3
            for xy in (np.array([2.2,-1.4]),np.array([-2.1,1.8]),np.array([.03,.04])):
                inj=frame.injected(xy,2.,rng);found=frame.candidates(xy,.12,inj)
                assert len(found)==1 and np.linalg.norm(found[0][0]-xy)<.03,(xy,found)
                assert .8<found[0][2]/2.<1.2,found
        for mu in (0.,50.):
            r=s3.trial(a,b,np.zeros(2),np.zeros((8,2)),np.eye(2)*1e-8,
                       22.,.3,mu,rng,100.,(.005,4.))
            assert r["matched"] and r["detected"],r
            assert abs(np.hypot(r["dx_mas"],r["dy_mas"])-2*mu)<20.,r
    say("Consistent PSF filter, background rejection, noise, flux, offset and motion tests passed")

def get_frame(p,variant,profiles):
    mode="gaussian" if variant=="gaussian_old" else "ee"
    profile=profiles[(p.band,mode)]
    return ConsistentFrame(p,profile) if variant=="ee_consistent" else s3.Frame(p,profile)

def calibrate(t,by_band=False):
    keys=["variant","mag","ratio"]+(["band_second"] if by_band else [])
    factors={}
    train=t[(t.kind=="area_train")&(t.mu==0)&t.detected&t.matched]
    for k,g in train.groupby(keys):
        if len(g)>=30 and g.site.nunique()>=10:
            factors[k]=(max(1.,float(np.quantile(g.q,.9)/np.sqrt(chi2.ppf(.9,2)))),"CALIBRATED")
    t=t.copy()
    f=[factors.get(k,(1.,"INSUFFICIENT_NULLS")) for k in t[keys].itertuples(index=False,name=None)]
    t["scale"]=[a for a,b in f];t["calibration"]=[b for a,b in f]
    t["hit"]=t.detected&(t.q>=5*t.scale)&((t.mu==0)|(t.matched&(t.q_error<=3*t.scale)))
    return t

def summarize(t,sites,info,out,mode):
    t=calibrate(t,by_band=(mode=="grid"));t.to_csv(out/"trials.csv.gz",index=False)
    t["wrong"]=t.detected&~t.matched
    test=t[t.kind=="area_test"]
    summary=test.groupby(["variant","mag","ratio","mu"],as_index=False).agg(
        n=("hit","size"),detected=("detected","sum"),matched=("matched","sum"),hits=("hit","sum"),
        wrong=("wrong","sum"),snr1_median=("snr1","median"),snr2_median=("snr2","median"),
        scale=("scale","median"),calibration=("calibration",lambda a:"CALIBRATED" if (a=="CALIBRATED").all() else "PARTIAL_OR_INSUFFICIENT"))
    summary.to_csv(out/"ablation.csv",index=False)
    test.groupby(["variant","mag","ratio","mu","reason"]).size().rename("n").reset_index().to_csv(out/"reasons.csv",index=False)
    # Keep the all-area denominator and missing-site bounds exactly explicit.
    frac=info["geometric_area_deg2"]/info["reference_wht_area_deg2"]
    base=sites[sites.kind=="area_test"];rows=[];rng=np.random.default_rng(334)
    for (v,m,r,mu),g in test.groupby(["variant","mag","ratio","mu"]):
        values=base.site.map(g.groupby("site").hit.mean()).to_numpy(dtype=float,copy=True)
        values[base.status.eq("NO_PAIR").to_numpy()]=0
        miss=~np.isfinite(values);lo=np.nan_to_num(values,nan=0.);hi=np.where(miss,1.,values)
        bs=lo[rng.integers(len(lo),size=(1000,len(lo)))].mean(1)*frac
        rows.append(dict(variant=v,mag=m,ratio=r,mu=mu,area_fraction_lower=lo.mean()*frac,
                         area_fraction_upper=hi.mean()*frac,bootstrap_lo=np.quantile(bs,.025),
                         bootstrap_hi=np.quantile(bs,.975),unknown_sites=int(miss.sum()),
                         scale=float(g.scale.median()),calibration="CALIBRATED" if (g.calibration=="CALIBRATED").all() else "PARTIAL_OR_INSUFFICIENT"))
    pd.DataFrame(rows).to_csv(out/"area.csv",index=False)
    # The population reader expects a single variant and a complete grid;
    # no acceptance of ablation mode as a folding input.
    if mode=="grid":
        t.groupby(["site","kind","band_second","mag","ratio","mu"]).agg(
            n=("hit","size"),recovery=("hit","mean"),calibration=("calibration","first")
        ).reset_index().to_csv(out/"site_recovery.csv.gz",index=False)
    say(summary.to_string(index=False))
    # A prospective QA criterion, not a Gaussian false-alarm calibration.
    # Do not select a method by which one happens to recover the known movers.
    if mode=="ablation":
        report={}
        for v,g in test.groupby("variant"):
            stationary=g[g.mu==0];moving=g[g.mu>0]
            wrong=int(stationary.hit.sum())
            report[v]=dict(null_trials=len(stationary),false_motion=wrong,
                 null_wrong_matches=int(stationary.wrong.sum()),correct_moving_hits=int(moving.hit.sum()),
                 moving_trials=len(moving),all_calibrated=bool((g.calibration=="CALIBRATED").all()))
        (out/"ablation_qa.json").write_text(json.dumps(report,indent=2))
        say(json.dumps(report,indent=2))

def run(a):
    info,sites,work=s3.load_stage2(a.phase2,a.phase1)
    variants=VARIANTS if a.mode=="ablation" else ("ee_consistent",)
    sc=SCENARIOS if a.mode=="ablation" else [(m,r) for m in GRID_MAGS for r in GRID_RATIOS]
    mus=MOTIONS if a.mode=="ablation" else [mu for mu in GRID_MUS if mu<=a.search_max]
    out=a.out/a.mode;out.mkdir(parents=True,exist_ok=True)
    sig=hashlib.sha256(Path(__file__).read_bytes()+Path(s3.__file__).read_bytes()+
                str((a.mode,a.repeats,a.search_max,sc,mus)).encode()+str(work).encode()).hexdigest()
    identity=out/"identity.json"
    if identity.exists() and json.loads(identity.read_text())["signature"]!=sig:
        raise RuntimeError("Existing run has different code/arguments; use new output directory")
    identity.write_text(json.dumps(dict(signature=sig,repeats=a.repeats,source_cache=str(work))))
    cache=out/"sites";cache.mkdir(exist_ok=True)
    profiles={(b,m):s3.Profile(b,m) for b in s3.EE for m in ("gaussian","ee")}
    selected=sites[(sites.status=="TESTED")&sites.kind.isin(["area_train","area_test"])]
    audit=[];frames=[]
    for row in selected.itertuples(index=False):
        q=int(row.site);f=cache/(str(q)+".csv");meta=cache/(str(q)+".json")
        rec=dict(site=q,status="UNKNOWN",reason="")
        try:
            if f.exists() and meta.exists():
                t=pd.read_csv(f);rec=json.loads(meta.read_text())
                if len(t)!=len(variants)*len(sc)*len(mus)*a.repeats:raise RuntimeError("Incomplete cached site")
            else:
                p,b=s3.patches_for_site(row,work);shift,residual,C=s2.registration(p,b)
                data=[]
                for variant in variants:
                    A=get_frame(p,variant,profiles);B=get_frame(b,variant,profiles)
                    # Exactly same RNG stream for each variant; never use truth
                    # inside association. Re-seed per scenario for reproducibility.
                    for i,(mag,ratio) in enumerate(sc):
                        for j,mu in enumerate(mus):
                            for k in range(a.repeats):
                                rg=np.random.default_rng(np.random.SeedSequence([20261207,q,i,j,k]))
                                z=s3.trial(A,B,shift,residual,C,mag,ratio,mu,rg,a.search_max,(.005,4.))
                                data.append(dict(site=q,kind=row.kind,band_second=b.band,variant=variant,
                                    mag=mag,ratio=ratio,mu=mu,repeat=k,
                                    noise1=A.noise,noise2=B.noise,**z))
                t=pd.DataFrame(data)
                rec.update(status="TESTED",mjd_ref=float(p.mjd),mjd_second=float(b.mjd),
                           ref_file=row.ref_file,second_file=row.second_file,
                           n_controls=len(residual),band_second=b.band)
                tmp=f.with_suffix(".tmp");t.to_csv(tmp,index=False);tmp.replace(f)
                meta.write_text(json.dumps(rec))
            frames.append(t)
        except Exception as exc:rec.update(status="UNKNOWN",reason=repr(exc))
        audit.append(rec);pd.DataFrame(audit).to_csv(out/"audit.csv",index=False)
        say(f"{a.mode} SITE {q} {rec['status']} {rec['reason']}")
    if not frames:raise RuntimeError("No successful sites")
    t=pd.concat(frames,ignore_index=True)
    summarize(t,sites,info,out,a.mode)
    (out/"summary.json").write_text(json.dumps(dict(mode=a.mode,psf="ee",n_trials=len(t),
        attempted_sites=len(selected),completed_sites=len(frames),maxmu=a.search_max,
        status="CONDITIONAL_RECOVERY_NOT_AUTOMATICALLY_VALIDATED",
        notes=["Identical random injection positions across variants.",
               "EE-constrained circular PSF proxy; not empirical field-dependent PSF.",
               "Search cap %g mas/yr; out-of-grid brightness/colors/motions remain unsupported."%a.search_max,
               "SNR uses empirical local background with conservative weighted variance.",
               "Unknown sites bracketed; calibration on separate area sites.",
               "Ablation does not certify a 5-sigma tail or justify tuning to known movers."]),indent=2))
    say("STAGE4 COMPLETE "+str(out))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--out",type=Path,default=ROOT/"Dave125_PM_stage4")
    p.add_argument("--mode",choices=["ablation","grid"],default="ablation")
    p.add_argument("--repeats",type=int,default=3)
    p.add_argument("--search-max",type=float,default=100.)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if not a.self_test:
        if a.repeats<3:p.error("Require >=3 repeats")
        if a.mode=="ablation" and a.search_max!=100.:p.error("Ablation must preserve 100 mas/yr search")
        if a.mode=="grid" and a.search_max not in (100.,800.):p.error("Grid search cap must be 100 or 800")
        run(a)
