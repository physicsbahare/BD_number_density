#!/usr/bin/env python3
"""Real calibrated-exposure panels for the three published motion candidates.

Uses ONLY locally cached CAL files and saved registered centroid tables.
No network, new centroiding, registration fitting, or injections.
Detector stamps are NOT aligned difference images. The third panel presents
the independently measured registered displacement and marginal errors.
Run with the pinned stage-4 CAL Python environment.
"""
import argparse
import io
import json
import os
import subprocess
import sys
import traceback
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from matplotlib.patches import Circle
from matplotlib.colors import AsinhNorm
from dave_paper_figures import (ROOT,HOME,PM,MOVERS,BLUE,RED,fixture,need,save,axis,plt)

PIN="86914cddb088cd0172d43eaeb9c527cf7ed7cef4"
REQUIRED={"candidate_id","filename","filter","epoch_label","mjd","dataURI",
          "x_full","y_full","x_2dg","y_2dg","east_2dg_mas","north_2dg_mas",
          "east_2dg_arcsec_raw_wcs","north_2dg_arcsec_raw_wcs"}

def discover(a):
    roots=[HOME/"Dave125_final_evidence",HOME/"proper_motion_86",HOME,a.root,*a.search,*a.cal_dir]
    tables=[]; cal={}
    ignored={"Zhenkai","Brown_Dwarf_Models","cal_env","exact_repo",".git","__pycache__",
             "miniconda3","anaconda3","miniforge3","node_modules","trial_chunks","trials","site_trials"}
    visited=set()
    for root in roots:
        root=root.expanduser().resolve()
        if not root.is_dir():continue
        for d,dirs,files in os.walk(root,followlinks=False):
            p=Path(d)
            if p in visited:
                dirs[:]=[];continue
            visited.add(p)
            depth=len(p.relative_to(root).parts)
            dirs[:]=[x for x in dirs if x not in ignored and not x.startswith(".") and depth<6]
            for f in files:
                lf=f.lower()
                if lf.endswith("_cal.fits"):cal.setdefault(f,[]).append(p/f)
                elif lf.endswith(".csv") and ("registered" in lf and "unregistered" not in lf):
                    tables.append((p/f,None))
                elif lf.endswith(".zip") and any(x in lf for x in ("dave","423357","387132","1651050","priyanka","astrom","proper_motion","galaxy_control","pm_")):
                    try:
                        with zipfile.ZipFile(p/f) as z:
                            for n in z.namelist():
                                b=Path(n).name.lower()
                                if b.endswith(".csv") and "registered" in b and "unregistered" not in b:
                                    tables.append((p/f,n))
                    except (OSError,zipfile.BadZipFile):pass
    return tables,cal

def table(p,member):
    if member:
        with zipfile.ZipFile(p) as z:return pd.read_csv(io.BytesIO(z.read(member)))
    return pd.read_csv(p)

def read_explicit(value):
    # ID=/path/file.csv or ID=/path/report.zip::member/path.csv
    cid,v=value.split("=",1);p,sep,n=v.partition("::")
    return int(cid),(Path(p).expanduser(),n if sep else None)

def validate(d,cid,astrometry):
    if not REQUIRED.issubset(d.columns):return None
    d=d[pd.to_numeric(d.candidate_id,errors="coerce")==cid].copy()
    e,n,se,sn,dt,b=PM[cid]
    d=d[d["filter"].isin(["F444W",b])].reset_index(drop=True)
    if d.empty or d.filename.duplicated().any() or set(d.epoch_label)!={"early","late"}:return None
    if set(d.loc[d.epoch_label=="early","filter"])!={"F444W"} or set(d.loc[d.epoch_label=="late","filter"])!={b}:return None
    try:
        sx,sy=astrometry._position_errors(d)
        fit,_=astrometry._fit_method(d,"east_2dg_mas","north_2dg_mas",sx,sy)
        if fit is None:return None
        got=np.array([fit["mu_alpha_cosdec_masyr"],fit["mu_delta_masyr"],
                      fit["sigma_mu_alpha_cosdec_masyr"],fit["sigma_mu_delta_masyr"]])
        # Match the adopted solution, allowing only small rounding differences.
        if np.max(abs(got-np.array([e,n,se,sn])))>.35 or abs(fit["baseline_year"]-dt)>.003:return None
        return d
    except Exception:return None

def panel(a,cid,d,loc,archive,measurement,cal):
    cat=fixture();ra,dec=cat.loc[cid,["ra_deg","dec_deg"]]
    chosen=[]
    for epoch in ("early","late"):
        pool=d[d.epoch_label==epoch].copy()
        snr=pd.to_numeric(pool.get("astrometric_snr",pool.get("clean_snr_err",pd.Series(0,index=pool.index))),errors="coerce")
        pool=pool.assign(_snr=snr).sort_values(["_snr","filename"],ascending=[False,True])
        for _,r in pool.iterrows():
            available=cal.get(r.filename,[])
            if not available:continue
            for p in available:
                try:
                    # Never allow original remote loader to execute.
                    archive._open_remote_cal=lambda uri:fits.open(p,mode="readonly",memmap=True,lazy_load_hdus=True)
                    ex,au=archive.load_covering_cutouts(cid,float(ra),float(dec),epoch,r["filter"],
                           pd.DataFrame([{"productFilename":r.filename,"dataURI":r.dataURI}]))
                    need(len(ex)==1,"CAL loader could not read stamp")
                    x=ex[0]
                    need(abs(x.mjd-r.mjd)<1e-5 and x.filter_name==r["filter"],"Metadata mismatch")
                    need(abs(x.x_full-r.x_full)<.05 and abs(x.y_full-r.y_full)<.05,"Saved seed mismatch")
                    cx,cy=float(r.x_2dg),float(r.y_2dg)
                    need(np.isfinite(cx+cy),"Missing saved Gaussian centroid")
                    rr,dd=x.gwcs(cx+x.x0,cy+x.y0)
                    re,rn=measurement.sky_to_tangent(float(rr),float(dd),float(ra),float(dec))
                    need(np.hypot(re-r.east_2dg_arcsec_raw_wcs,rn-r.north_2dg_arcsec_raw_wcs)<.003,
                         "Saved centroid does not correspond to this detector stamp")
                    chosen.append((r,x,p));break
                except Exception as err:print("SKIP",p,err,flush=True)
            if len(chosen)>(0 if epoch=="early" else 1):break
        need(len(chosen)==(1 if epoch=="early" else 2),"No locally cached, receipt-matching "+epoch+" CAL for "+str(cid))
    fig,axs=plt.subplots(1,3,figsize=(7.0,2.55),layout="constrained",gridspec_kw={"width_ratios":[1,1,1.16]})
    for ax,(r,x,p) in zip(axs[:2],chosen):
        tx=x.x_full-x.x0;ty=x.y_full-x.y0;cx,cy=float(r.x_2dg),float(r.y_2dg)
        scale=float(r.get("pixel_scale_mas",63.))/1000
        if not np.isfinite(scale) or scale<=0:scale=.063
        half=int(np.ceil(.85/scale))
        ix,iy=int(round(tx)),int(round(ty))
        xa,xb=ix-half,ix+half+1;ya,yb=iy-half,iy+half+1
        need(xa>=0 and ya>=0 and xb<=x.sci.shape[1] and yb<=x.sci.shape[0],"Incomplete CAL stamp")
        z=np.array(x.sci[ya:yb,xa:xb],float)
        dq=x.dq[ya:yb,xa:xb]
        z[(dq&1)!=0]=np.nan
        yy,xx=np.indices(z.shape);rad=np.hypot(xx-(tx-xa),yy-(ty-ya))
        bg=z[(rad>half*.5)&(rad<half*.9)&np.isfinite(z)]
        need(len(bg)>30,"Insufficient local background")
        med=np.median(bg);sig=1.4826*np.median(abs(bg-med));need(sig>0,"Invalid CAL noise")
        peak=np.nanmax(z[rad<4]-med)
        ax.imshow(z-med,origin="lower",cmap="gray",norm=AsinhNorm(linear_width=2*sig,vmin=-3*sig,vmax=max(8*sig,peak)),
                  interpolation="nearest")
        ax.add_patch(Circle((cx-xa,cy-ya),.14/scale,fill=False,ec="#f5cf68",lw=.95))
        # Small cross marks catalogue seed; circle marks saved centroid.
        ax.plot(tx-xa,ty-ya,marker="+",c="#70ced1",ms=5,mew=.8)
        length=.5/scale;right=z.shape[1]-3
        ax.plot([right-length,right],[2,2],c="white",lw=1.1)
        ax.text(right-length/2,3,'0.5"',ha="center",va="bottom",c="white",fontsize=7)
        date=Time(float(r.mjd),format="mjd").isot[:10]
        ax.set_title(str(r["filter"])+" · "+date,fontsize=8)
        ax.set(xticks=[],yticks=[])
    ax=axs[2];e,n,se,sn,dt,b=PM[cid];dx,dy=e*dt,n*dt
    ax.axhline(0,c=".82",lw=.65);ax.axvline(0,c=".82",lw=.65)
    ax.scatter(0,0,s=28,facecolors="white",edgecolors=BLUE,lw=.9,zorder=3)
    ax.annotate("",xy=(dx,dy),xytext=(0,0),arrowprops={"arrowstyle":"->","color":RED,"lw":1.1})
    ax.errorbar(dx,dy,xerr=se*dt,yerr=sn*dt,fmt="o",ms=4,c=RED,capsize=2,lw=.85)
    ax.set(xlabel="East (mas)",ylabel="North (mas)",aspect="equal",xlim=(-110,110),ylim=(-110,110))
    axis(ax);ax.set_title("Registered displacement",fontsize=8)
    save(fig,a,"CAL_PM_"+str(cid))
    return {"registered_source":loc,"exposures":[{"path":str(p),"filename":r.filename,"mjd":float(r.mjd)} for r,x,p in chosen],
            "note":"Native detector stamps, not independently aligned image pair. Cross: catalog seed; circle: saved Gaussian centroid. Right: registered two-epoch displacement."}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--out",type=Path,default=ROOT/"Dave_PASP_figures")
    p.add_argument("--repo",type=Path,default=ROOT/"Dave125_PM_stage4/exact_repo")
    p.add_argument("--search",type=Path,action="append",default=[])
    p.add_argument("--cal-dir",type=Path,action="append",default=[])
    p.add_argument("--registered",action="append",default=[],help="ID=/path/registered.csv or ID=/path/report.zip::member.csv")
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    need(subprocess.check_output(["git","-C",str(a.repo),"rev-parse","HEAD"],text=True).strip()==PIN,"Wrong pinned CAL repository")
    sys.path[:0]=[str(a.repo/"src"),str(a.repo),str(a.repo/"first26"),str(a.repo/"scripts")]
    from pm86 import archive,measurement,astrometry
    tabs,cal=discover(a)
    print("Registered tables found:",len(tabs),"Local CAL names:",len(cal),flush=True)
    explicit=dict(read_explicit(v) for v in a.registered)
    status={}
    for cid in MOVERS:
        try:
            candidates=[explicit[cid]] if cid in explicit else tabs
            found=[]
            for f,m in candidates:
                try:
                    d=validate(table(f,m),cid,astrometry)
                    if d is not None:found.append((f,m,d))
                except Exception:continue
            need(found,"No saved registered solution matching adopted numbers for "+str(cid)+"; use --registered ID=path")
            # Prefer the matching solution with most cached exposures; choose deterministically.
            found.sort(key=lambda x:(-sum(str(n) in cal for n in x[2].filename),str(x[0]),str(x[1])))
            f,m,d=found[0];print(cid,"REGISTERED:",f,m or "",flush=True)
            status[str(cid)]={"status":"OK",**panel(a,cid,d,str(f)+("::"+m if m else ""),archive,measurement,cal)}
        except Exception as e:
            status[str(cid)]={"status":"FAILED","error":str(e)};traceback.print_exc()
    (a.out/"cal_panel_receipt.json").write_text(json.dumps(status,indent=2)+"\n")
    print(json.dumps(status,indent=2),flush=True)
    raise SystemExit(0 if all(v["status"]=="OK" for v in status.values()) else 1)

if __name__=="__main__":main()
