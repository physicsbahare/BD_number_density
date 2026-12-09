#!/usr/bin/env python3
"""Dave phase08A: validate native matched-mosaic PSF with independent stars
and audit exact Zhen-Kai catalog replay inputs. No source cuts changed.
No remote queries, no notebook execution, no whole-mosaic read, no injection.
Run in the existing phd environment; write only a fresh output directory.
"""
import argparse, ast, hashlib, importlib, json, traceback, zipfile
from pathlib import Path
from contextlib import ExitStack
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.ndimage import map_coordinates
from scipy.spatial import cKDTree
from pm_footprint import local_pm_sensitivity as p1
from bd_completeness import completeness01c_native_depth as n1
# The original 05CD and 06 helpers import other scripts by basename.
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from completeness05cd_psf_native_detection import FilePSF, weights
from completeness06_matched_three_filters import star_stamp, propagated
from pm_footprint import refine_pm_recovery as s3
BANDS=("F115W","F150W","F277W","F444W")
RADS=(.10,.15,.16,.24,.25,.35,.45,.50)
SEED=20261209
NOTE_SHA="1047f875cd5476804ab9c71e639468eb4abe3d067ffc87ad9cd75cd3b0a97733"
PSF_SHA="15295b441c7fb8b6ac63667cad816c2c6117e771d6401b928fa3f3cb4be9f7a9"
EE_SHA="9f7138d0e362920f84314a0c67598b50b78583d02438b5085eef2b7ae0d7a81d"
GAIA_SHA="f934f9b8720f0564a878cc7b4cc05669b20ea7ed8e685c3b743e7eb633ff7ee7"
GAIA_COLS=["source_id","ra","dec","pmra","pmdec","phot_g_mean_mag","ruwe","parallax_over_error","astrometric_params_solved"]
def need(x,msg):
    if not x:raise RuntimeError(msg)
def say(x):print(x,flush=True)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def js(p,x):p.write_text(json.dumps(x,indent=2,default=str)+"\n")
def locate(paths,name,expected,explicit=None):
    candidates=[explicit] if explicit is not None else []
    if explicit is None:
        for p in paths:
            if p.is_dir():
                candidates.extend(p.glob(name))
                # Restrict search depth. No recursive scan over /mnt or HOME.
                candidates.extend(p.glob("*/"+name));candidates.extend(p.glob("*/*/"+name))
    found=[]
    for p in sorted(set(candidates),key=str):
        if p.is_file():
            h=sha(p);found.append(dict(path=str(p),sha256=h,match=h==expected))
    matches=[Path(x["path"]) for x in found if x["match"]]
    return (matches[0] if matches else None),found
def module_audit():
    result={}
    for m in ("sep_pjw","sep","dustmaps.csfd","dust_extinction.parameter_averages","photutils.psf","stpsf","webbpsf","jwst","astropy","numpy","pandas"):
        try:
            x=importlib.import_module(m);result[m]=dict(status="IMPORT_OK",path=str(getattr(x,"__file__",None)),version=str(getattr(x,"__version__","not_exposed")))
        except Exception as e:result[m]=dict(status="UNAVAILABLE",reason=repr(e))
    return result
def replay_audit(a,base):
    roots=[base,base/"F444W_catalog_update",a.bd,a.bd/"data",Path.home(),Path.home()/"Downloads"]
    notebook,na=locate(roots,"JWST_photometry_v13_F444W_detection_NTHU.ipynb",NOTE_SHA,a.notebook)
    ee,ea=locate(roots,"Encircled_Energy_LW_ETCv2.txt",EE_SHA,a.ee)
    psf,pa=locate([base,base/"F444W_catalog_update",a.bd/"psf"],"psf_F444W_003.fits",PSF_SHA,a.psf)
    mods=module_audit()
    need(psf is not None,"Cannot find original notebook PSF with exact SHA256")
    notebook_info={}
    if notebook:
        n=json.loads(notebook.read_text())
        cells=n["cells"]
        names=[]
        for i in (0,2):
            tree=ast.parse("".join(cells[i]["source"]))
            names.extend(x.name for x in tree.body if isinstance(x,ast.FunctionDef))
        notebook_info=dict(n_cells=len(cells),defined_functions=names,
            detect_cell="".join(cells[20]["source"]),
            correction_cell="".join(cells[50]["source"]),
            aperture_choice_function="make_super_catalog",
            error_correction_cell="".join(cells[63]["source"]))
    state="INPUTS_PRESENT_BASELINE_REPLAY_REQUIRED" if notebook and ee and all(mods[m]["status"]=="IMPORT_OK" for m in ("sep_pjw","dustmaps.csfd","dust_extinction.parameter_averages")) else "EXACT_REPLAY_INPUT_OR_MODULE_MISSING"
    js(a.out/"catalog_replay_preflight.json",dict(status=state,notebook=str(notebook) if notebook else None,
        ee_table=str(ee) if ee else None,psf_file=str(psf),notebook_candidates=na,ee_candidates=ea,psf_candidates=pa,
        modules=mods,notebook_info=notebook_info,verified_selection="new_e_*; use_phot==1; signed blue S/N<2; positive F277W flux otherwise 2*new_e_F277W; F444W/F277W>30; mag_F444W<26.2",
        previously_reproduced_stage_counts=[2997,335,125],
        notes=["Notebook reviewed by exact SHA. Original extraction uses sep_pjw, not silently replaced by standard sep.",
          "0.03 arcsec/pixel explicitly specified in notebook cell50; PSF growth normalized to EE at 1 arcsec for aperture corrections.",
          "Dust-map data, actual helper execution and numerical baseline catalog replay still need checking; import success is not pipeline validation.",
          "STPSF import is only a dependency audit; native/coadd and dated i2d PSFs must not be treated as interchangeable."]))
    say("CATALOG_REPLAY "+state)
    return psf
def skyxy(ra,dec):
    return np.c_[np.asarray(ra,float)*np.cos(np.deg2rad(2.2))*3600,np.asarray(dec,float)*3600]
def controls(a,cat):
    gaia=a.gaia
    need(gaia.is_file() and sha(gaia)==GAIA_SHA,"Gaia cached table differs from reviewed 06 run")
    d=pd.read_csv(gaia,dtype={"source_id":str},usecols=GAIA_COLS)
    for k in GAIA_COLS[1:]:d[k]=pd.to_numeric(d[k],errors="coerce")
    d=d.dropna(subset=["ra","dec"]).drop_duplicates("source_id")
    q=d[d.astrometric_params_solved.isin([31,95])&d.ruwe.between(0,1.4)&(d.parallax_over_error>=5)&d.phot_g_mean_mag.between(18,21)&np.isfinite(d.pmra)&np.isfinite(d.pmdec)&(np.hypot(d.pmra,d.pmdec)<80)].copy()
    need(len(q)==259,"Unexpected Gaia quality count")
    # Native CWeb coadd is not an individual epoch. Use J2023 approximate
    # search positions only; unique catalog crossmatch gives actual coadd center.
    rr,dd=propagated(q,59945.5);ar,ad=propagated(d,59945.5)
    nearest=cKDTree(skyxy(ar,ad)).query(skyxy(rr,dd),k=2)[0][:,1]
    t=pd.DataFrame(dict(source_id="Gaia_"+q.source_id.astype(str),ra_search=rr,dec_search=dd,
                        provenance="GAIA_DR3_PARALLAX",external_isolation=nearest))
    # Optional independent spectroscopic controls from existing local 02G
    # output. Revalidate spectroscopic class + match and isolation; no cuts
    # based on historical PSF residual. Gaia and DEIMOS duplicates removed.
    paths=[a.deimos] if a.deimos else list((a.bd/"results").glob("step02g*/step02g_stellar_controls_NO_CUT.csv"))+list(Path.home().glob("bd_step02g*/step02g_stellar_controls_NO_CUT.csv"))
    de_audit=[]
    for p in sorted(set(paths),key=str):
        try:
            v=pd.read_csv(p)
            need({"remarks","qf","zspec","id","ra","dec","match_arcsec","second_match_arcsec","f444w_id"}.issubset(v.columns),"Unexpected DEIMOS columns")
            # The supplied 02G table has already selected explicit stellar
            # remarks; require word star, quality and near-zero redshift again.
            mask=v.remarks.astype(str).str.contains(r"\bstar\b",case=False,regex=True)&pd.to_numeric(v.qf,errors="coerce").isin([3,4])&(pd.to_numeric(v.zspec,errors="coerce").abs()<=.001)&(v.match_arcsec<=.3)&(v.second_match_arcsec>.3)
            v=v[mask].drop_duplicates("id")
            u=pd.DataFrame(dict(source_id="DEIMOS_"+v.id.astype(str),ra_search=v.ra,dec_search=v.dec,provenance="DEIMOS_SPECTROSCOPIC_STAR",external_isolation=np.inf))
            t=pd.concat([t,u],ignore_index=True);de_audit.append(dict(path=str(p),sha256=sha(p),n=len(u)))
        except Exception as e:de_audit.append(dict(path=str(p),reason=repr(e)))
    t=t.drop_duplicates("source_id");t=t[np.isfinite(t.ra_search)&np.isfinite(t.dec_search)&(t.external_isolation>1.2)].copy()
    js(a.out/"stellar_source_provenance.json",dict(gaia=str(gaia),gaia_sha256=sha(gaia),gaia_raw=len(d),gaia_quality=len(q),deimos=de_audit,n_search=len(t)))
    # Read only coordinate arrays of the exact catalog. No DataFrame of 285 columns.
    with fits.open(cat,memmap=True,lazy_load_hdus=True) as h:
        c=h[1].data;need(len(c)==3280023,"Wrong native catalog")
        ra=np.array(c["RA"],float);de=np.array(c["Dec"],float)
        good=np.isfinite(ra)&np.isfinite(de);idx=np.flatnonzero(good)
        pos=skyxy(ra[good],de[good]);tree=cKDTree(pos)
        dist,ii=tree.query(skyxy(t.ra_search,t.dec_search),k=2)
        rows=idx[ii[:,0]]
        other=tree.query(pos[ii[:,0]],k=2)[0][:,1]
        t["catalog_id"]=np.asarray(c["ID"][rows],np.int64)
        t["ra_deg"]=ra[rows];t["dec_deg"]=de[rows]
        t["match_arcsec"]=dist[:,0];t["second_match_arcsec"]=dist[:,1]
        t["nearest_catalog_arcsec"]=other
        t["m444"]=np.asarray(c["mag_F444W"][rows],float)
        t["use_phot"]=np.asarray(c["use_phot"][rows],int)
    # No selection based on FWHM or PSF fit. Moderate brightness protects
    # against saturation; actual saturation is not certified by i2d masks.
    t["eligible"]=(t.match_arcsec<=.30)&(t.second_match_arcsec>.30)&(t.nearest_catalog_arcsec>=.9)&t.m444.between(18,25)&(t.use_phot==1)
    t.loc[t.catalog_id.duplicated(keep=False)&~t.eligible,"eligible"]=False
    eligible=t[t.eligible].sort_values(["provenance","match_arcsec"]).drop_duplicates("catalog_id")
    # Freeze training/validation at source level before seeing image residuals.
    rng=np.random.default_rng(SEED)
    z=eligible.sort_values("catalog_id").copy();p=rng.permutation(len(z))
    z["split"]="train";z.iloc[p[:max(1,len(z)//3)],z.columns.get_loc("split")]="holdout"
    t.to_csv(a.out/"stellar_crossmatch_audit.csv",index=False)
    z.to_csv(a.out/"stellar_control_roster.csv",index=False)
    say(f"Independent stars matched and isolated: {len(z)} of {len(t)}")
    return z

class SignedFile:
    # Keep the signed original PSF for validation (not silently clipped);
    # positive physical injection version compared separately.
    def __init__(self,p):
        self.data=np.array(fits.getdata(p),float);self.fwhm=.145
        need(self.data.shape==(201,201) and np.isfinite(self.data).all(),"Unexpected original PSF")
        self.sum=float(self.data.sum());need(.99<self.sum<1.01,"Bad PSF normalization")
        self.center=((self.data.shape[1]-1)/2,(self.data.shape[0]-1)/2)
    def pixels(self,x,y,cx,cy,pix):
        d=pix/.03
        return map_coordinates(self.data,[self.center[1]+(y-cy)*d,self.center[0]+(x-cx)*d],
            order=1,mode="constant",cval=0,prefilter=False)*d*d/self.sum

def rel(st,profile):
    Z=st["data"];cx,cy=st["center"];pix=st["pix"];Y,X=np.indices(Z.shape)
    den=weights(X,Y,cx,cy,pix,.6)
    mod=profile.pixels(X,Y,cx,cy,pix)
    f=float((Z*den).sum());g=float((mod*den).sum())
    need(f>0 and g>0,"Invalid relative growth")
    obs=np.array([(Z*weights(X,Y,cx,cy,pix,r)).sum()/f for r in RADS])
    pred=np.array([(mod*weights(X,Y,cx,cy,pix,r)).sum()/g for r in RADS])
    return obs,pred
def stamps_for(a,sc,er,wh,w,roster,band):
    x,y=w.all_world2pix(roster.ra_deg.to_numpy(),roster.dec_deg.to_numpy(),0,quiet=True)
    pix=.03;N=40;ny,nx=sc.shape;result=[];audit=[]
    for k in np.argsort(y):
        r=roster.iloc[k];rec=dict(filter=band,source_id=r.source_id,catalog_id=int(r.catalog_id),split=r.split,provenance=r.provenance,status="UNKNOWN")
        try:
            need(np.isfinite(x[k]+y[k]),"Nonfinite coordinate")
            ix,iy=int(round(x[k])),int(round(y[k]))
            need(ix>=N and iy>=N and ix+N<nx and iy+N<ny,"Outside image")
            sl=np.s_[iy-N:iy+N+1,ix-N:ix+N+1]
            im=np.asarray(sc.data[sl],float)
            v=np.isfinite(im)&(im!=0)&(np.asarray(wh.data[sl])>0)
            if er is not None:
                e=np.asarray(er.data[sl],float);v&=np.isfinite(e)&(e>0)
            # Empirical annular noise in science image units. No need to
            # assume F444W ERR unit for this PSF-shape-only test.
            Y,X=np.indices(im.shape);rad=np.hypot(X-(x[k]-ix+N),Y-(y[k]-iy+N))*pix
            vals=im[v&(rad>.75)&(rad<1.)];need(len(vals)>=30,"No background annulus")
            noise=1.4826*np.median(np.abs(vals-np.median(vals)));need(np.isfinite(noise) and noise>0,"Bad local noise")
            st=star_stamp(im,np.full_like(im,noise),v,x[k]-ix+N,y[k]-iy+N,pix)
            need(st is not None,"Stamp fails isolation/SNR/coverage/peak QC")
            st.update(source_id=r.source_id,catalog_id=int(r.catalog_id),split=r.split,provenance=r.provenance,band=band)
            result.append(st);rec.update(status="ACCEPTED",snr=st["snr"])
        except Exception as e:rec["reason"]=str(e)
        audit.append(rec)
    return result,audit

def fit_empirical(train):
    from photutils.psf import EPSFBuilder, EPSFStar, EPSFStars
    es=EPSFStars([EPSFStar(z["data"],cutout_center=z["center"]) for z in train])
    mod,_=EPSFBuilder(oversampling=4,maxiters=5,progress_bar=False)(es)
    class Core:
        def __init__(self,m):
            self.data=np.asarray(m.data,float)
            self.os=np.asarray(m.oversampling,float).ravel()
            self.origin=np.asarray(getattr(m,"origin",None) if getattr(m,"origin",None) is not None else ((self.data.shape[1]-1)/2,(self.data.shape[0]-1)/2),float)
            need(self.data.ndim==2 and np.isfinite(self.data).all(),"Bad empirical PSF")
            self.fwhm=.145
        def pixels(self,x,y,cx,cy,pix):
            d=pix/.03
            return map_coordinates(self.data,[self.origin[1]+(y-cy)*d*self.os[0],self.origin[0]+(x-cx)*d*self.os[-1]],
                order=1,mode="constant",cval=0,prefilter=False)*d*d
    return Core(mod)
def main(a):
    base=a.jwst/"Zhenkai";cat=base/"F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits"
    psf=replay_audit(a,base)
    file=SignedFile(psf);physical=FilePSF(psf,.03);proxy=s3.Profile("F444W","ee")
    roster=controls(a,cat)
    records=n1.load_wcs_audit(a.wcs)
    all_growth=[];audit=[];summ=[];fitinfo=[]
    with ExitStack() as stack:
        def op(p,kind):
            h=stack.enter_context(fits.open(p,memmap=True,lazy_load_hdus=True))
            z=p1.hdu(h,[kind,0,1]);need(n1.payload_info(p,z)["status"]!="TRUNCATED_PAYLOAD","Incomplete "+str(p))
            return h,z
        refpath=base/"F444W_psf_matched_F444W_SCI_v13.fits"
        rh,sc=op(refpath,"SCI");w=p1.celestial(rh,sc);n1.verify_science_wcs(refpath,sc,w,records["F444W"])
        wp=base/"F444W_psf_matched_F444W_WHT_v13.fits";whh,wh=op(wp,"WHT")
        need(wh.shape==sc.shape,"WHT dimensions mismatch")
        n1.verify_wht_from_reference(sc,wh,w,a.reference_grid)
        for band in (*BANDS,"F444W_DETECTION"):
            b="F444W" if band=="F444W_DETECTION" else band
            try:
                if band=="F444W_DETECTION":
                    p=base/"F444W_psf_matched_F444W_SCI_v13_bkgsub.fits"
                    sh,z=op(p,"SCI");nw=p1.celestial(sh,z)
                    # Original notebook uses the same native pixel indices
                    # for detection and photometry; verify subpixel alignment.
                    need(z.shape==sc.shape,"Detection mosaic shape mismatch")
                    rr,dd=w.all_pix2world([1000,50000,100000],[1000,50000,100000],0)
                    xx,yy=nw.all_world2pix(rr,dd,0)
                    need(np.max(np.hypot(xx-np.array([1000,50000,100000]),yy-np.array([1000,50000,100000])))<.2,"Detection SCI WCS mismatch")
                    ww=nw;err=None
                else:
                    p=base/(b+"_psf_matched_F444W_SCI_v13.fits");sh,z=op(p,"SCI")
                    native=p1.celestial(sh,z);n1.verify_science_wcs(p,z,native,records[b])
                    ww=n1.corrected_wcs(native,w,z.shape,b)
                    err=None
                    if b!="F444W":
                        eh,err=op(base/(b+"_psf_matched_F444W_ERR_v13.fits"),"ERR")
                        need(err.shape==z.shape,"ERR shape mismatch")
                        n1.inspect_pair(z,err,native,p1.celestial(eh,err),False,b)
                need(z.shape==wh.shape,"SCI/WHT mismatch")
                stars,aa=stamps_for(a,z,err,wh,ww,roster,band);audit.extend(aa)
                train=[v for v in stars if v["split"]=="train"]
                held=[v for v in stars if v["split"]=="holdout"]
                models={"original_signed":file,"original_nonnegative":physical,"old_EE_proxy":proxy}
                rec=dict(filter=band,n_controls=len(stars),n_train=len(train),n_holdout=len(held))
                try:
                    need(len(train)>=12 and len(held)>=5,"Insufficient training or holdout stars")
                    ep=fit_empirical(train);models["new_ePSF"]=ep
                    # Save ePSF core on server only, not as total-flux injection
                    # PSF. Wings/absolute normalization require a later check.
                    np.savez_compressed(a.out/(band+"_epsf_core.npz"),data=ep.data,oversampling=ep.os,origin=ep.origin,pix=.03)
                    rec["epsf_status"]="CORE_BUILT"
                except Exception as e:rec.update(epsf_status="NOT_BUILT",epsf_reason=repr(e))
                for model,pf in models.items():
                    delta=[]
                    for st in held:
                        try:
                            obs,pred=rel(st,pf);delta.append(obs-pred)
                            for r,o,m in zip(RADS,obs,pred):
                                all_growth.append(dict(filter=band,model=model,source_id=st["source_id"],catalog_id=st["catalog_id"],radius_arcsec=r,observed=float(o),predicted=float(m),delta=float(o-m)))
                        except Exception as e:fitinfo.append(dict(filter=band,model=model,source_id=st["source_id"],reason=repr(e)))
                    if delta:
                        v=np.array(delta);md=np.median(v,axis=0)
                        rec[model+"_max_abs_median_delta"]=float(np.max(np.abs(md)))
                        rec[model+"_n_holdout"]=len(v)
                        rec[model+"_median_abs_star_delta"]=float(np.median(np.abs(v)))
                        # 0.08 absolute relative-EE tolerance inherited from
                        # prior 05CD/06 checks; report sample sizes and metrics.
                        rec[model+"_gate"]="PASS_RELATIVE_GROWTH" if len(v)>=5 and np.max(np.abs(md))<=.08 else "NOT_VALIDATED"
                    else:rec[model+"_gate"]="NOT_VALIDATED"
                summ.append(rec);say(rec)
            except Exception as e:summ.append(dict(filter=band,status="BLOCKED",reason=repr(e)));say(summ[-1])
            pd.DataFrame(summ).to_csv(a.out/"PSF_validation_by_band.csv",index=False)
            pd.DataFrame(audit).to_csv(a.out/"star_stamp_audit.csv",index=False)
            pd.DataFrame(all_growth,columns=["filter","model","source_id","catalog_id","radius_arcsec","observed","predicted","delta"]).to_csv(a.out/"heldout_growth.csv",index=False)
    pd.DataFrame(fitinfo).to_csv(a.out/"growth_failure_audit.csv",index=False)
    d=pd.DataFrame(all_growth)
    if len(d):
        tab=d.groupby(["filter","model","radius_arcsec"]).agg(n=("delta","size"),observed=("observed","median"),predicted=("predicted","median"),median_delta=("delta","median"),p16_delta=("delta",lambda v:v.quantile(.16)),p84_delta=("delta",lambda v:v.quantile(.84))).reset_index()
        tab.to_csv(a.out/"PSF_growth_summary.csv",index=False)
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig,axs=plt.subplots(2,2,figsize=(7.2,5.5),layout="constrained",sharex=True,sharey=True)
        for b,ax in zip(BANDS,axs.ravel()):
            q=tab[tab["filter"]==b]
            for model,style in (("original_signed","-"),("old_EE_proxy","--"),("new_ePSF",":")):
                v=q[q.model==model].sort_values("radius_arcsec")
                if len(v):ax.plot(v.radius_arcsec,v.median_delta,ls=style,marker="o",ms=3,label=model)
            ax.axhline(0,color=".5",lw=.8);ax.axhspan(-.08,.08,color=".8",alpha=.2);ax.set_title(b)
        axs[0,0].legend(frameon=False,fontsize=7);fig.supxlabel("Aperture radius (arcsec)");fig.supylabel("Observed − model relative encircled energy")
        fig.savefig(a.out/"native_PSF_validation.png",dpi=250);fig.savefig(a.out/"native_PSF_validation.pdf");plt.close(fig)
    js(a.out/"summary.json",dict(status="NATIVE_PSF_VALIDATION_REVIEW",n_independent_roster=len(roster),
       n_stamp_measurements=sum(r.get("n_controls",0) for r in summ),PSF_sha256=sha(psf),PSF_pixel_scale_arcsec=.03,
       PSF_scale_source="Original notebook cell50",results=summ,
       notes=["Relative growth normalized at 0.6 arcsec; not independent absolute EE or wings validation.",
       "External Gaia/DEIMOS star classification is independent of morphology; original PSF training roster unknown.",
       "New ePSF fit and holdout split are disjoint at source level. Do not inject ePSF core as total flux without wing/normalization validation.",
       "All four science mosaics already PSF matched to F444W. Bkgsub detection mosaic checked separately.",
       "Dated i2d/CAL PSFs not validated by native coadd test; no STPSF simulation or four-band injection yet.",
       "Exact SEP pipeline baseline replay still required before quoting catalog selection completeness."]))
    say((a.out/"summary.json").read_text())
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    root=Path("/mnt/E_202/JWST");bd=Path("/mnt/bahareh/projects/Brown_Dwarf_Search")
    p.add_argument("--out",required=True,type=Path);p.add_argument("--wcs",required=True,type=Path)
    p.add_argument("--jwst",default=root,type=Path);p.add_argument("--bd",default=bd,type=Path)
    p.add_argument("--gaia",type=Path,default=bd/"results/step02e_gaia_wget/gaia_dr3_reference_cached.csv")
    p.add_argument("--reference-grid",type=Path,default=root/"Dave125_PM_revision/reference_grid.csv.gz")
    for k in ("notebook","ee","psf","deimos"):p.add_argument("--"+k,type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False);rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        with zipfile.ZipFile(a.out/"review_Dave_native_PSF.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in (".csv",".json",".txt",".png",".pdf"):z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        say("REVIEW_ZIP="+str(a.out/"review_Dave_native_PSF.zip"))
    raise SystemExit(rc)
