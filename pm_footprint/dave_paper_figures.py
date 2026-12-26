#!/usr/bin/env python3
"""PASP-102747: regenerate publication figures from frozen results only.
Run from repository root: python pm_footprint/dave_paper_figures.py
No injections, catalogue re-selection, remote queries, or FITS writes.
"""
import argparse
import hashlib
import json
import os
import traceback
import zipfile
from contextlib import ExitStack
from io import BytesIO
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Patch
from matplotlib.colors import ListedColormap, BoundaryNorm, AsinhNorm

REPO = Path(__file__).resolve().parents[1]
HOME = Path.home()
ROOT = Path("/mnt/E_202/JWST")
IDS = [387132, 1651050, 423357, 1038406, 920430, 711005, 268944]
C2025 = [333719, 726310, 245240, 50745, 50699, 85480, 157320]
BANDS = ["F115W","F150W","F277W","F444W"]
MOVERS = IDS[:3]
# Frozen adopted marginal component errors and baselines from README 2026-12-11.
PM = {387132:(-22.90,2.40,4.10,5.80,1.992,"F410M"),
      1651050:(-55.20,16.40,11.50,10.00,1.362,"F356W"),
      423357:(22.79,-18.77,3.85,5.10,2.047782,"F356W")}
MU = 0.16607161045074453
FLOOR = 0.00693577857417356
A = 0.0010111293155836579
BLUE = "#28556b"
RED = "#a34b36"
GRAY = "#a5a5a5"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,
    "axes.labelsize":9,"axes.titlesize":9,"axes.linewidth":0.7,
    "xtick.direction":"in","ytick.direction":"in","xtick.major.size":3,
    "ytick.major.size":3,"legend.fontsize":8,"pdf.fonttype":42,
    "ps.fonttype":42,"savefig.dpi":400})

def need(ok,msg):
    if not ok: raise ValueError(msg)

def numeric(d,names):
    lookup={str(k).lower():k for k in d.columns}
    for n in names:
        if n.lower() in lookup:
            return pd.to_numeric(d[lookup[n.lower()]],errors="coerce")
    raise ValueError("Missing column "+str(names)+"; found "+str(list(d.columns)))

def boolcol(x):
    if pd.api.types.is_bool_dtype(x): return x.to_numpy(bool)
    a=x.astype(str).str.lower().str.strip()
    need(a.isin(["true","false","1","0"]).all(),"Unexpected boolean values")
    return a.isin(["true","1"]).to_numpy()

def fingerprint(p):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
    return h.hexdigest()

class Sources:
    def __init__(self,a):
        self.a=a; self.index={};self.used={};self.scanned=False
    def scan(self):
        if self.scanned:return
        self.scanned=True
        # Only small output trees; skip survey imaging, caches and model trees.
        roots=[HOME,self.a.root,*self.a.search]
        ignore={"Zhenkai","COSMOS-Web","COSMOS-3D","COSMOS2025","Brown_Dwarf_Models",
                "cal_env","exact_repo","miniconda3","anaconda3","node_modules",
                "Downloads","data","raw","cache","cal","fits","__pycache__",
                "exposures","products","trial_chunks","trials","site_trials"}
        for root in dict.fromkeys(Path(p).expanduser().resolve() for p in roots):
            if not root.is_dir():continue
            for d,dirs,files in os.walk(root,followlinks=False):
                depth=len(Path(d).relative_to(root).parts)
                dirs[:]=[x for x in dirs if not x.startswith(".") and x not in ignore
                         and not x.lower().endswith(".fits") and depth<4]
                for f in files:
                    if f.endswith((".csv",".csv.gz",".zip")):
                        self.index.setdefault(f,set()).add(Path(d)/f)
    def read(self,name,explicit=None,archives=()):
        if explicit:
            p=Path(explicit).expanduser()
            if p.is_dir():p=p/name
            need(p.is_file(),"Missing "+str(p))
            paths=[p]
        else:
            self.scan()
            paths=sorted(self.index.get(name,[]))
            # Prefer exact known report ZIP when loose file absent.
            if not paths:
                paths=sorted({p for z in archives for p in self.index.get(z,[])})
        need(paths,"Cannot locate "+name+"; supply its path with the appropriate option")
        choices=[]
        for p in paths:
            if p.suffix==".zip":
                with zipfile.ZipFile(p) as z:
                    names=[n for n in z.namelist() if Path(n).name==name]
                    if len(names)!=1:continue
                    b=z.read(names[0])
                choices.append((p,hashlib.sha256(b).hexdigest(),b))
            else:
                choices.append((p,fingerprint(p),None))
        need(choices,"No "+name+" in supplied paths")
        need(len({q[1] for q in choices})==1,
             "Conflicting copies of "+name+": "+", ".join(str(q[0]) for q in choices))
        p,sha,b=choices[0];self.used[name]={"path":str(p),"sha256":sha}
        return pd.read_csv(BytesIO(b) if b is not None else p,
                           compression="gzip" if name.endswith(".gz") else None)

def save(fig,a,name):
    p=a.out/(name+".pdf")
    fig.savefig(p,bbox_inches="tight",pad_inches=.025)
    plt.close(fig)
    print("WROTE",p,flush=True)

def axis(ax):
    ax.tick_params(top=True,right=True)
    ax.spines[["top","right"]].set_visible(True)

def fixture():
    d=pd.read_csv(REPO/"pm_footprint/results/v13_epoch_candidate_photometry_fixture_20261031.csv")
    need(len(d)==125 and d.candidate_id.nunique()==125,"Wrong photometric roster")
    return d.set_index("candidate_id")

def cutouts(a,s, candidate_ids=None, output_name="01_three_candidate_cutouts"):
    candidate_ids = MOVERS if candidate_ids is None else list(candidate_ids)
    need(bool(candidate_ids) and len(set(candidate_ids))==len(candidate_ids) and set(candidate_ids).issubset(IDS),"Invalid cutout roster")
    c2025 = dict(zip(IDS,C2025))
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.wcs.utils import proj_plane_pixel_scales
    # Reuse the reviewed exact CRPIX correction, never trust blue native sky WCS.
    import sys
    sys.path[:0]=[str(REPO),str(REPO/"bd_completeness")]
    from completeness01c_native_depth import corrected_wcs
    cat=fixture()
    base=a.root/"Zhenkai"
    with ExitStack() as stack:
        images={};ws={};paths={}
        for b in BANDS:
            p=base/(b+"_psf_matched_F444W_SCI_v13.fits")
            need(p.is_file(),"Missing "+str(p))
            hd=stack.enter_context(fits.open(p,memmap=True,lazy_load_hdus=True))
            h=next((h for h in hd if h.header.get("NAXIS")==2 and h.header.get("NAXIS1",0)>1000),None)
            need(h is not None,"No mosaic image "+str(p))
            images[b]=h;ws[b]=WCS(h.header,relax=True).celestial;paths[b]=str(p)
        shape=images["F444W"].shape; ref=ws["F444W"]
        scale=np.asarray(proj_plane_pixel_scales(ref))*3600
        need(np.allclose(scale,.03,atol=.001,rtol=0),"Unexpected reference pixel scale")
        for b in BANDS:
            need(images[b].shape==shape,"Mosaic shapes differ")
            ws[b]=corrected_wcs(ws[b],ref,shape,b)
        s.used["cutout_mosaics"]=paths
        fig,axs=plt.subplots(len(candidate_ids),4,figsize=(7.0,1.75*len(candidate_ids)),squeeze=False,gridspec_kw={"wspace":.06,"hspace":.08})
        fig.subplots_adjust(left=.085,right=.985,top=.95,bottom=.025)
        # Pixel-exact cutouts; no reprojection of the already aligned mosaics.
        n=int(round(2/scale.mean())); n+=1-n%2
        half=n//2
        for j,cid in enumerate(candidate_ids):
            ra,dec=cat.loc[cid,["ra_deg","dec_deg"]]
            x,y=ref.world_to_pixel_values(float(ra),float(dec));ix,iy=int(round(float(x))),int(round(float(y)))
            sl=np.s_[iy-half:iy+half+1,ix-half:ix+half+1]
            stamps=[]
            for b in BANDS:
                z=np.asarray(images[b].section[sl],dtype=float)
                need(z.shape==(n,n) and np.isfinite(z).mean()>.9,"Bad stamp "+str(cid)+" "+b)
                yy,xx=np.indices(z.shape);r=np.hypot(xx-half,yy-half)
                bg=z[(r>n*.32)&(r<n*.47)&np.isfinite(z)]
                need(len(bg)>100,"Missing background")
                stamps.append(z-np.median(bg))
            bg=stamps[-1][(r>n*.32)&(r<n*.47)&np.isfinite(stamps[-1])]
            noise=1.4826*np.median(np.abs(bg-np.median(bg)))
            need(noise>0,"Invalid display noise")
            center=stamps[-1][r<5]; vmax=max(8*noise,float(np.nanmax(center)))
            norm=AsinhNorm(linear_width=2*noise,vmin=-3*noise,vmax=vmax)
            for k,(b,z) in enumerate(zip(BANDS,stamps)):
                ax=axs[j,k];ax.imshow(z,origin="lower",cmap="magma",norm=norm,interpolation="nearest")
                ax.add_patch(Circle((half+x-ix,half+y-iy),.18/scale.mean(),fill=False,ec="white",lw=.75))
                ax.set(xticks=[],yticks=[]);ax.set_xlim(-.5,n-.5);ax.set_ylim(-.5,n-.5)
                if j==0:ax.set_title(b,pad=4,fontweight="bold")
                if k==0:
                    ax.set_ylabel(f"{cid}\nCOSMOS2025: {c2025[cid]}",
                                  rotation=90, ha="center", va="center", labelpad=13,
                                  fontsize=8, fontweight="bold", linespacing=1.2)
                if k==3:
                    length=.5/scale[0];xx=n-5;yy=5
                    ax.plot([xx-length,xx],[yy,yy],c="white",lw=1.2,solid_capstyle="butt")
                    ax.text(xx-length/2,yy+2,'0.5"',ha="center",va="bottom",c="white",fontsize=7)
        save(fig,a,output_name)

def appendix_cutouts(a,s):
    # Same rendering, WCS validation, and intensity normalization as Figure 3.
    cutouts(a,s,[cid for cid in IDS if cid not in MOVERS],"A2_four_remaining_candidate_cutouts")

# Byte hash of the actual input recorded by the 2026-11-30 monotonic fit,
# NOT the older, mismatching hash in freeze_manifest.json.
LOCUS_CONTROL_SHA = "bba0072b013c01b8d1fed6ad124b911f6708a2529de40d9d75c77ad9fa5cdc78"

def stellar_references(a,s,candidate_ids):
    name="controls_primary.csv"
    if a.controls:
        p=a.controls.expanduser()
        paths=[p/name if p.is_dir() else p]
    else:
        s.scan()
        paths=list(s.index.get(name,[]))
        roots=[HOME/"stellar_locus",HOME/"projects",HOME/"Brown_Dwarf_Search",
               HOME/"Desktop/Projects",a.root/"Brown_Dwarf_Search",
               a.root/"brown_dwarf_search",a.root/"stellar_locus",*a.search]
        for root in roots:
            if not root.is_dir():continue
            for d,dirs,files in os.walk(root,followlinks=False):
                depth=len(Path(d).relative_to(root).parts)
                dirs[:]=[x for x in dirs if not x.startswith(".") and x not in
                         {"cal_env","exact_repo","__pycache__","cache","raw","fits",
                          "number_density_dependencies","node_modules","exposures"}
                         and depth<7]
                if name in files:paths.append(Path(d)/name)
        paths=sorted(set(paths))
    matches=[]
    for p in paths:
        if not p.is_file():continue
        if p.suffix.lower()==".zip":
            with zipfile.ZipFile(p) as z:
                for member in z.namelist():
                    if Path(member).name!=name:continue
                    b=z.read(member)
                    if hashlib.sha256(b).hexdigest()==LOCUS_CONTROL_SHA:
                        matches.append((str(p)+"::"+member,b))
        elif fingerprint(p)==LOCUS_CONTROL_SHA:
            matches.append((str(p),p.read_bytes()))
    need(matches,"Exact original controls_primary.csv not found (SHA256 "+LOCUS_CONTROL_SHA+
         "). Use --controls /path/to/controls_primary.csv or ZIP containing it. "
         "No substitute control sample is used. Checked: "+str([str(p) for p in paths]))
    loc,b=matches[0]
    d=pd.read_csv(BytesIO(b),dtype={"v13_id":str,"sky_tile":str})
    required={"fit_primary","v13_id","sky_tile","mag_auto","fwhm_arcsec",
              "y","evaluation_set","candidate_distance_arcsec"}
    need(required.issubset(d.columns),"Original control schema incomplete")
    flags=d.fit_primary.astype(str).str.lower()
    need(flags.isin(["true","false","1","0","1.0","0.0"]).all(),"Unknown control fit flag")
    t=d[flags.isin(["true","1","1.0"])].copy()
    need(t.v13_id.notna().all() and not t.v13_id.duplicated().any(),"Invalid reference IDs")
    need(t.y.eq(0).all() and t.evaluation_set.eq("not_test").all() and
         t.candidate_distance_arcsec.ge(5).all(),"Reference eligibility mismatch")
    need(not (set(t.sky_tile)&set(d.loc[d.evaluation_set.ne("not_test"),"sky_tile"])),
         "Reference/evaluation spatial overlap")
    m=pd.to_numeric(t.mag_auto,errors="coerce")
    w=pd.to_numeric(t.fwhm_arcsec,errors="coerce")
    g=t.sky_tile.fillna("").astype(str)
    ok=np.isfinite(m)&np.isfinite(w)&(w>0)&g.ne("")
    t=t[ok];m=m[ok];w=w[ok];g=g[ok]
    need(len(t)==656 and g.nunique()==146,"Frozen 656-source / 146-group roster mismatch")
    need(abs(float(np.median(w))-MU)<1e-12,"Frozen reference median mismatch")
    need(not set(pd.to_numeric(t.v13_id,errors="raise").astype(int))&set(candidate_ids),
         "Reference sample overlaps Dave photometric candidates; inspect before claiming independence")
    s.used[name]={"path":loc,"sha256":LOCUS_CONTROL_SHA,"n_reference":656,
                  "n_spatial_groups":146,"median_fwhm_arcsec":float(np.median(w)),
                  "note":"Actual input SHA recorded by original fit; older freeze manifest differs."}
    print("Verified original 656 stellar reference sources in 146 groups:",loc,flush=True)
    return m.to_numpy(float),w.to_numpy(float)

def morphology(a,s):
    if a.morph:
        d=s.read("Dave125_morphology_final.csv",a.morph)
    else:
        final=HOME/"Dave125_morphology_final.csv"
        previous=HOME/"Dave125_morphology_audit_v2/dave125_combined_review_NO_CUT.csv"
        if final.is_file():
            d=s.read(final.name,final)
        elif previous.is_file():
            print("Using archived morphology measurements; verifying frozen 125/20/7 selection",flush=True)
            d=s.read(previous.name,previous)
        else:
            d=s.read("Dave125_morphology_final.csv",None)
    ids=numeric(d,["candidate_id","v13_id","id","Taiwan ID"]).astype(int)
    need(len(d)==125 and ids.nunique()==125 and set(ids)==set(fixture().index),"Wrong morphology sample")
    # Use the SExtractor MAG_AUTO coordinate on which the stellar locus was fitted.
    m=numeric(d,["MAG_AUTO_sex","sex_mag_auto","mag_auto_sex","MAG_AUTO"])
    w=numeric(d,["FWHM_arcsec_sex","fwhm_arcsec_sex","FWHM_arcsec"])
    r=numeric(d,["rms_residual_over_local_mad","R_PSF","psf_residual","psf_resid","psf_residual_over_local_mad"])
    sigma=lambda x:np.sqrt(FLOOR**2+A**2*10**(.8*(x-25)))
    valid=m.notna()&w.notna()&(w>0)
    statuscols=[c for c in d.columns if "locus" in c.lower() and
        set(d[c].astype(str).str.upper().unique()) & {"WITHIN","BELOW","ABOVE"}]
    if statuscols:
        status=d[statuscols[0]].astype(str).str.upper()
        within=status.eq("WITHIN"); below=status.eq("BELOW");above=status.eq("ABOVE")
        valid=within|below|above
    else:
        below=valid&(w<MU-3*sigma(m));above=valid&(w>MU+3*sigma(m))
        within=valid&~below&~above
    need((int(below.sum()),int(within.sum()),int(above.sum()))==(76,20,26),
         "Frozen locus counts do not match 76/20/26; inspect saved MAG_AUTO/flags")
    # Verify boundaries against saved classifications. Do not create a new cut.
    need(((w[within]>=MU-3*sigma(m[within])-1e-6)&
          (w[within]<=MU+3*sigma(m[within])+1e-6)).all() and
         (w[below]<MU-3*sigma(m[below])+1e-6).all() and
         (w[above]>MU+3*sigma(m[above])-1e-6).all(),"Saved locus differs from frozen formula")
    retained=within&(r<1.5)
    need(set(ids[retained])==set(IDS),"Seven-object roster mismatch")
    cm,cw=stellar_references(a,s,ids)
    # Render the large-font version at the intended single-column scale.
    fig,ax=plt.subplots(figsize=(3.45,3.8) if a.large_fonts else (6.0,4.05),layout="constrained")
    grid=np.linspace(min(float(m[valid].min()),float(cm.min()))-.1,
                     max(float(m[valid].max()),float(cm.max()))+.1,500)
    ax.fill_between(grid,MU-3*sigma(grid),MU+3*sigma(grid),
                    color="#65a9d5",alpha=.23,label="Stellar locus",zorder=1)
    ax.scatter(cm,cw,s=8,c="#797979",alpha=.38,linewidths=0,
               rasterized=True,label="Stellar reference sources (656)",zorder=2)
    ax.plot(grid,np.full_like(grid,MU),color=BLUE,ls="--",lw=.8)
    other=valid&~retained
    ax.scatter(m[other],w[other],s=17,facecolors="none",edgecolors="#555b66",lw=.75,label="Other F444W dropouts",zorder=3)
    q=retained&~ids.isin(MOVERS);ax.scatter(m[q],w[q],s=36,facecolors="none",edgecolors="#0076ad",lw=1.25,marker="o",label="Other UCD candidates",zorder=4)
    q=retained&ids.isin(MOVERS);ax.scatter(m[q],w[q],s=76,c="#d62828",marker="*",edgecolor="white",lw=.5,label="Significant motion",zorder=5)
    ax.set(xlabel="F444W MAG_AUTO (AB)",ylabel="FWHM (arcsec)")
    # All 656 references and 122 matched candidates are shown; no clipping.
    if a.large_fonts:
        ax.legend(frameon=False,loc="upper right",fontsize=7.0,ncol=1,handlelength=1.5,handletextpad=.5,borderaxespad=.4,labelspacing=.35)
    else:
        ax.legend(frameon=False,loc="best",fontsize=7.5)
    axis(ax)
    save(fig,a,"02_stellar_locus")
    # Compact second view of the adopted residual cut, useful in appendix.
    fig,ax=plt.subplots(figsize=(4.3,2.7),layout="constrained")
    q=within&r.notna();ax.scatter(m[q&~retained],r[q&~retained],s=18,facecolors="none",edgecolors=GRAY)
    ax.scatter(m[retained&~ids.isin(MOVERS)],r[retained&~ids.isin(MOVERS)],s=25,c=BLUE)
    ax.scatter(m[retained&ids.isin(MOVERS)],r[retained&ids.isin(MOVERS)],s=65,c=RED,marker="*")
    ax.axhline(1.5,c=".3",ls="--",lw=.8);ax.set(xlabel="F444W MAG_AUTO (AB)",ylabel=r"$R_{\rm PSF}$")
    ax.set_yscale("symlog",linthresh=1);ax.set_ylim(bottom=0)
    axis(ax);save(fig,a,"A1_psf_residual_optional")

def coverage(a,s):
    d=s.read("coverage_grid.csv.gz",a.geometry)
    need(len(d)==48022,"Incorrect WHT grid length")
    a4=boolcol(d.i2d_F444W);a3=boolcol(d.i2d_F356W);a1=boolcol(d.i2d_F410M)
    any3=a4|a3|a1
    need(np.array_equal(any3,boolcol(d.i2d_ANY_3)) and abs(any3.mean()*100-58.292)<.002,"Unexpected operational footprint")
    code=a4.astype(int)+2*a3.astype(int)+4*a1.astype(int)
    colors=["#e5e7eb","#f4a340","#79c7e9","#8b71d1","#f1d95c","#f08a85","#35b78f","#b73f85"]
    motion_color="#d62828"
    names=["No eligible pair","F444W","F356W","F444W + F356W","F410M","F444W + F410M","F356W + F410M","All three"]
    fig,ax=plt.subplots(figsize=(6.2,5.35),layout="constrained")
    ax.scatter(d.ra_deg,d.dec_deg,c=code,s=2.4,marker="s",linewidths=0,
               cmap=ListedColormap(colors),norm=BoundaryNorm(np.arange(-.5,8.5,1),8),rasterized=True)
    cat=fixture().loc[IDS];ax.scatter(cat.ra_deg,cat.dec_deg,s=24,facecolors="none",edgecolors="#151515",lw=.7)
    cat=fixture().loc[MOVERS];ax.scatter(cat.ra_deg,cat.dec_deg,s=65,marker="*",c=motion_color,edgecolors="white",lw=.5)
    ax.set(xlabel="RA (deg)",ylabel="Dec (deg)");ax.invert_xaxis()
    ax.set_aspect(1/np.cos(np.deg2rad(np.median(d.dec_deg))))
    from matplotlib.lines import Line2D
    handles=[Patch(facecolor=colors[i],label=names[i]) for i in sorted(set(code))]
    handles += [Line2D([],[],marker="o",ls="none",mfc="none",mec="#151515",ms=5,label="Other UCD candidates"),
                Line2D([],[],marker="*",ls="none",mfc=motion_color,mec="white",ms=8,label="Significant motion")]
    ax.legend(handles=handles,
              loc="upper center",bbox_to_anchor=(.5,-.15 if a.large_fonts else -.12),ncol=2 if a.large_fonts else 3,frameon=False,fontsize=11 if a.large_fonts else 7)
    axis(ax);save(fig,a,"03_multi_epoch_coverage")

def completeness(a,s):
    d=s.read("F444W_detection_completeness.csv",a.detection,["review_completeness05cd.zip"]).sort_values("mag")
    r=s.read("meeting_recovery_summary.csv",a.recovery,["review_Dave_matched_recovered.zip"])
    c=s.read("conditional_measured_site_recovery.csv",a.conditional or (a.recovery if a.recovery and (Path(a.recovery).is_dir() or Path(a.recovery).suffix==".zip") else None),["review_Dave_matched_recovered.zip"])
    r=r[(r.estimand=="heldout178_validated")&(r.band_second=="F356W")].sort_values("mu")
    c=c[(c.band_second=="F356W")&boolcol(c.QA_pass)&(c.mu>0)]
    need(len(r)>0 and (r.n_scenarios==25).all() and (r.n_sites==178).all(),"Wrong F356W recovery table")
    need((c.groupby("mu").scenario.nunique()==25).all(),"Wrong conditional scenario count")
    y=c.groupby("mu").validated_PM.median().reindex(r.mu).to_numpy(float)
    need(np.isfinite(y).all(),"Missing conditional recovery")
    p=d[np.isclose(d.mag,26.2)]
    need(len(p)==1 and abs(p.conditional_measured_recovery.iloc[0]-.978864)<.0001,"Wrong detection run")
    q=r[np.isclose(r.mu,23)]
    need(len(q)==1 and abs(q.median_lower.iloc[0]-.2772)<.001,"Wrong validated motion run")
    fig,axs=plt.subplots(1,2,figsize=(7.0,3.5 if a.large_fonts else 3.0),layout="constrained")
    x=d.mag.to_numpy(float);ax=axs[0]
    ax.fill_between(x,100*d.recovery_full_field_lower.to_numpy(float),100*d.recovery_full_field_upper.to_numpy(float),color=BLUE,alpha=.19,label="Unknown-site bounds")
    ax.plot(x,100*d.conditional_measured_recovery.to_numpy(float),"o-",c=BLUE,lw=1.2,ms=3.5,label="Measured sites")
    ax.axvline(26.2,c=".35",ls="--",lw=.8);ax.set(xlabel="F444W (AB mag)",ylabel="Detection recovery (%)",ylim=(0,103))
    ax.legend(frameon=False,loc="lower left");ax.text(.03,.88,"(a)",transform=ax.transAxes,va="top",fontweight="bold" if a.bold_labels else "normal")
    ax=axs[1];x=r.mu.to_numpy(float)
    ax.fill_between(x,100*r.median_lower.to_numpy(float),100*r.median_upper.to_numpy(float),color=RED,alpha=.19,label="Held-out roster bounds")
    ax.plot(x,100*y,"o-",c=RED,lw=1.2,ms=3.5,label="Measured sites")
    ax.set(xlabel=r"Injected motion (mas yr$^{-1}$)",ylabel="F356W motion recovery (%)",ylim=(0,103))
    ax.legend(frameon=False,loc="lower right");ax.text(.03,.96,"(b)",transform=ax.transAxes,va="top",fontweight="bold" if a.bold_labels else "normal")
    for ax in axs:axis(ax)
    save(fig,a,"04_detection_and_motion_recovery")

def motion(a,s):
    # A data-based replacement for distance-dependent difference-image figures.
    # Plot the measured displacement and marginal component errors; origin is
    # the reference epoch by definition, not an invented centroid.
    fig,axs=plt.subplots(1,3,figsize=(7.0,3.2 if a.large_fonts else 2.65),layout="constrained",sharex=True,sharey=True)
    for ax,cid in zip(axs,MOVERS):
        e,n,se,sn,dt,b=PM[cid]
        dx,dy=e*dt,n*dt;ex,ey=se*dt,sn*dt
        ax.axhline(0,c=".82",lw=.65);ax.axvline(0,c=".82",lw=.65)
        ax.scatter(0,0,facecolors="white",edgecolors=BLUE,s=32,lw=1,zorder=4,label="F444W")
        ax.annotate("",xy=(dx,dy),xytext=(0,0),arrowprops=dict(arrowstyle="->",color=RED,lw=1.1,shrinkA=4,shrinkB=4))
        ax.errorbar(dx,dy,xerr=ex,yerr=ey,fmt="o",c=RED,ms=4,capsize=2,lw=.9,zorder=5,label=b)
        ax.set_title(str(cid),pad=4);ax.set_xlabel("East offset (mas)")
        ax.set_aspect("equal");ax.set_xlim(-115,115);ax.set_ylim(-115,115)
        ax.legend(frameon=False,loc="lower left",fontsize=10 if a.large_fonts else 7);axis(ax)
    axs[0].set_ylabel("North offset (mas)")
    save(fig,a,"05_three_candidate_astrometric_displacements")
    # Also export one figure per source for a layout retaining the original
    # separate proper-motion figures. These are displacement plots, not images.
    for cid in MOVERS:
        e,n,se,sn,dt,b=PM[cid];dx,dy=e*dt,n*dt
        fig,ax=plt.subplots(figsize=(3.05,2.85),layout="constrained")
        ax.axhline(0,c=".82",lw=.65);ax.axvline(0,c=".82",lw=.65)
        ax.scatter(0,0,facecolors="white",edgecolors=BLUE,s=45,lw=1,label="F444W",zorder=4)
        ax.annotate("",xy=(dx,dy),xytext=(0,0),arrowprops=dict(arrowstyle="->",color=RED,lw=1.2))
        ax.errorbar(dx,dy,xerr=se*dt,yerr=sn*dt,fmt="o",c=RED,ms=4,capsize=2,lw=1,label=b,zorder=5)
        ax.set(xlabel="East offset (mas)",ylabel="North offset (mas)",aspect="equal",
               xlim=(-115,115),ylim=(-115,115));ax.legend(frameon=False,loc="best");axis(ax)
        save(fig,a,"PM_"+str(cid))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--out",type=Path,default=ROOT/"Dave_PASP_figures")
    p.add_argument("--search",type=Path,action="append",default=[],help="Additional small result directory, may repeat")
    for k in ["morph","geometry","detection","recovery","conditional","controls"]:
        p.add_argument("--"+k,type=Path,help="Explicit CSV path or report directory; --controls also accepts a ZIP containing the original controls_primary.csv")
    p.add_argument("--only",nargs="+",choices=["cutouts","appendix_cutouts","morphology","coverage","completeness","motion"])
    p.add_argument("--large-fonts",action="store_true",help="Larger publication text and spacing for morphology, coverage, motion and completeness; scientific inputs unchanged.")
    p.add_argument("--bold-labels",action="store_true",help="Bold axis labels, panel titles and panel letters; keep ticks, legends and cutouts unchanged.")
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    s=Sources(a);status={}
    for name,fn in [("cutouts",cutouts),("appendix_cutouts",appendix_cutouts),("morphology",morphology),("coverage",coverage),("completeness",completeness),("motion",motion)]:
        if a.only and name not in a.only:continue
        try:
            # Keep the original cutout styling; scope all typography changes to plots.
            style = {"font.size":11,"axes.labelsize":12,"axes.titlesize":12,
                     "xtick.labelsize":11,"ytick.labelsize":11,"legend.fontsize":10.5} if a.large_fonts and name not in ("cutouts","appendix_cutouts") else {}
            if a.bold_labels and name not in ("cutouts","appendix_cutouts"):
                style.update({"axes.labelweight":"bold","axes.titleweight":"bold"})
            with plt.rc_context(style):
                fn(a,s)
            status[name]="OK"
        except Exception as e:
            status[name]="FAILED: "+str(e);traceback.print_exc()
    (a.out/"figure_receipt.json").write_text(json.dumps({"status":status,"sources":s.used,
      "motion_values_source":"README 2026-12-11; apparent displacements, no distance correction",
      "large_fonts":a.large_fonts,"bold_labels":a.bold_labels,
      "note":"No new injection or astrometric fitting. Optional individual displacement plots duplicate the combined plot."},indent=2)+"\n")
    print(json.dumps(status,indent=2),flush=True)
    # Archive only PDF files written by successful tasks and receipt; no FITS.
    groups={"cutouts":["01_three_candidate_cutouts"],"appendix_cutouts":["A2_four_remaining_candidate_cutouts"],"morphology":["02_stellar_locus","A1_psf_residual_optional"],
            "coverage":["03_multi_epoch_coverage"],"completeness":["04_detection_and_motion_recovery"],
            "motion":["05_three_candidate_astrometric_displacements",*["PM_"+str(i) for i in MOVERS]]}
    with zipfile.ZipFile(a.out/"Dave_PASP_figures.zip","w",zipfile.ZIP_DEFLATED) as z:
        for k,v in status.items():
            if v=="OK":
                for n in groups[k]:z.write(a.out/(n+".pdf"),n+".pdf")
        z.write(a.out/"figure_receipt.json","figure_receipt.json")
    print("ZIP:",a.out/"Dave_PASP_figures.zip",flush=True)
    raise SystemExit(0 if all(v=="OK" for v in status.values()) else 1)

if __name__=="__main__":main()
