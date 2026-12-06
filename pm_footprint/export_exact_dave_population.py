"""Reproduce the exact Dave 26.2 notebook and export sky-matched PM weights.

Input notebook and 573-zone CSV are the original user-supplied, checksum-
verified files. Recover the 12-arcsec spatial cells from the v13 catalog
using the notebook's original stride/aperture/count/rounding recipe.
Do not proceed unless the complete zone histogram and both original
photometric counts reproduce. The old notebook itself is not modified.
"""
from __future__ import annotations
import argparse,gzip,hashlib,json,time,urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binned_statistic_2d
from scipy.special import ndtr
from numpy.polynomial.legendre import leggauss
from astropy.io import fits,ascii
from astropy.coordinates import SkyCoord
import astropy.units as u
from .population_pm_fold import KEY,model_draw_summary,trapweights

ROOT=Path("/mnt/E_202/JWST")
NB_SHA="0b6af1d124853a8fd040ce4ce41008373f9ee7c3a2b18c3c13217068af6d5631"
Z_SHA="b4ac66d6c64a511508460caf3ba625a04f7e011514a130332a354b21c2401b2b"
BANDS=("F115W","F150W","F277W","F444W")
COLS=["m5_"+b for b in BANDS]
RA0,DEC0=150.1163213,2.200973097
COSDEC=np.cos(np.deg2rad(DEC0))
CELL=12.; AREA=(CELL/3600.)**2
SEED=260927+265
BINS=[.69083,1.06039,.22028,.02845,.00269,.00012,.00002,0.,0.,0.,0.,0.,0.]
def say(x):print(x,flush=True)
def sha(p):
    h=hashlib.sha256()
    with open(p,"rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):h.update(block)
    return h.hexdigest()

def xy(ra,dec):
    return (np.asarray(ra)-RA0)*COSDEC*3600.,(np.asarray(dec)-DEC0)*3600.

def zone_counts(z):
    keys=np.rint(z[COLS].to_numpy(float)/.2).astype(int)
    n=np.rint(z.area_deg2.to_numpy(float)/AREA).astype(int)
    if not np.allclose(n*AREA,z.area_deg2,rtol=1e-9,atol=1e-13):
        raise ValueError("Unexpected depth-zone areas")
    t=pd.DataFrame(keys,columns=COLS);t["n"]=n
    return t.groupby(COLS).n.sum().sort_index()

def spatial(a,zones):
    """Exact cell geometry, retaining grid indices and world coordinates."""
    cache=a.out/"spatial_depth_cells.csv.gz"
    meta=a.out/"spatial_depth_manifest.json"
    # Hash full catalog to identify the actual data version; read only once.
    catalog_hash=sha(a.catalog)
    ident=dict(catalog_sha256=catalog_hash,zones_sha256=Z_SHA,
               code_sha256=sha(Path(__file__)),stride=2,cell_arcsec=CELL)
    if cache.exists() and meta.exists() and json.loads(meta.read_text()).get("identity")==ident:
        cells=pd.read_csv(cache)
    else:
        with fits.open(a.catalog,memmap=True,lazy_load_hdus=True) as h:
            tab=h[1].data;sl=slice(None,None,2)
            needed={"RA","Dec","use_aper",*["new_e_"+b for b in BANDS]}
            if not needed.issubset(h[1].columns.names):raise ValueError("Wrong v13 catalog columns")
            ra=np.asarray(tab["RA"][sl],float);de=np.asarray(tab["Dec"][sl],float)
            ap=np.asarray(tab["use_aper"][sl],float)
            mask=(np.isfinite(ra)&np.isfinite(de)&(ra>149.4)&(ra<150.8)&
                  (de>1.5)&(de<2.9)&np.isclose(ap,.32,atol=.005))
            x,y=xy(ra[mask],de[mask])
            if not len(x):raise ValueError("No 0.32 arcsec aperture entries")
            ex=np.arange(np.floor(x.min()/CELL)*CELL,np.ceil(x.max()/CELL)*CELL+CELL*1.01,CELL)
            ey=np.arange(np.floor(y.min()/CELL)*CELL,np.ceil(y.max()/CELL)*CELL+CELL*1.01,CELL)
            med={};valid=np.ones((len(ex)-1,len(ey)-1),bool)
            for b in BANDS:
                e=np.asarray(tab["new_e_"+b][sl],float)[mask]
                good=np.isfinite(e)&(e>0)
                med[b]=binned_statistic_2d(x[good],y[good],e[good],statistic="median",bins=[ex,ey]).statistic
                n=binned_statistic_2d(x[good],y[good],e[good],statistic="count",bins=[ex,ey]).statistic
                valid&=np.isfinite(med[b])&(med[b]>0)&(n>=8)
        i,j=np.nonzero(valid);xc=ex[i]+CELL/2;yc=ey[j]+CELL/2
        cells=pd.DataFrame(dict(ix=np.rint(ex[i]/CELL).astype(int),
             iy=np.rint(ey[j]/CELL).astype(int),ra_deg=RA0+xc/(3600*COSDEC),
             dec_deg=DEC0+yc/3600,area_deg2=AREA))
        for b in BANDS:
            cells["m5_"+b]=np.round((31.4-2.5*np.log10(5*med[b][valid]))/.2)*.2
        cells.to_csv(cache,index=False)
    if cells.duplicated(["ix","iy"]).any():raise ValueError("Duplicate spatial cells")
    original=zone_counts(zones); rebuilt=zone_counts(cells)
    comp=pd.concat([original.rename("original"),rebuilt.rename("reconstructed")],axis=1).fillna(0)
    comp["difference"]=comp.reconstructed-comp.original
    comp.to_csv(a.out/"depth_histogram_check.csv")
    exact=bool((comp.difference==0).all())
    (meta).write_text(json.dumps(dict(identity=ident,exact_histogram=exact,
          original_cells=int(original.sum()),reconstructed_cells=int(rebuilt.sum()),
          original_zones=len(original),reconstructed_zones=len(rebuilt),
          total_absolute_cell_difference=int(comp.difference.abs().sum())),indent=2))
    if not exact:raise RuntimeError("Spatial reconstruction does not match original histogram; inspect depth_histogram_check.csv")
    say(f"Exact depth histogram reproduced: {len(cells)} cells, {len(original)} zones")
    return cells

def load_model(a):
    # Only the two reviewed science-definition cells of the exact
    # checksum-verified notebook are executed. No path/setup/output cells.
    nb=json.loads(a.notebook.read_text())
    src=lambda i:"".join(nb["cells"][i]["source"])
    ns=dict(np=np,pd=pd,ndtr=ndtr,leggauss=leggauss,SkyCoord=SkyCoord,u=u,
            N_DISTANCE=240,N_GAUSS=32,MAX_MODELS_PER_BIN_COMPONENT=12,FILTERS=BANDS)
    exec(compile(src(7).split("source_atmos_files={}")[0],"verified_notebook_cell7","exec"),ns)
    exec(compile(src(9).split("# Basic analytic checks")[0],"verified_notebook_cell9","exec"),ns)
    a.atmos_dir.mkdir(parents=True,exist_ok=True)
    frames=[];hashes={}
    for mh in sorted(set(ns["METALLICITIES"].values())):
        name=f"flux_zp25_JWST_m{mh:+.1f}.dat";p=a.atmos_dir/name
        if not p.is_file():
            url=ns["FCENZO_RAW"]+"/"+name
            for attempt in range(3):
                try:
                    tmp=p.with_suffix(".tmp")
                    with urllib.request.urlopen(url,timeout=120) as r:tmp.write_bytes(r.read())
                    if tmp.stat().st_size<1000:raise IOError("Atmosphere response too small")
                    tmp.replace(p);break
                except Exception:
                    if attempt==2:raise
                    time.sleep(3*(attempt+1))
        hashes[name]=sha(p)
        f=ascii.read(p).to_pandas()
        req=["Teff","logg","Radius_pc"]+["f_"+b for b in BANDS]
        for c in req:f[c]=pd.to_numeric(f[c],errors="coerce")
        f["mh_file"]=mh
        good=np.isfinite(f.Teff)&np.isfinite(f.Radius_pc)&(f.Radius_pc>0)
        for b in BANDS:good&=np.isfinite(f["f_"+b])&(f["f_"+b]>0)
        frames.append(f.loc[good].copy())
    grid=pd.concat(frames,ignore_index=True)
    if len(grid)!=21620:raise ValueError(f"Atmosphere grid row count changed: {len(grid)} vs 21620")
    for b in ("F356W","F410M"):
        if "f_"+b not in grid:raise ValueError("Missing original atmosphere color "+b)
        grid["f_"+b]=pd.to_numeric(grid["f_"+b],errors="coerce")
    return ns,grid,hashes

def probabilities(ns,flux,z,lim):
    noise={b:ns["ab_to_ujy"](z["m5_"+b].to_numpy(float))/5 for b in BANDS}
    return ns["selection_probability"](flux,noise,lim)

def run(a):
    a.out.mkdir(parents=True,exist_ok=True)
    if sha(a.notebook)!=NB_SHA or sha(a.zones)!=Z_SHA:raise ValueError("Original notebook or zone CSV checksum mismatch")
    zones=pd.read_csv(a.zones)
    if len(zones)!=573 or abs(zones.area_deg2.sum()-.5304)>1e-10:raise ValueError("Original zone table changed")
    cells=spatial(a,zones)
    sites=pd.read_csv(a.phase2/"site_audit.csv").query("kind=='area_test'").copy()
    if len(sites)!=200 or not sites.site.is_unique:raise ValueError("Expected original independent 200 sites")
    info=json.loads((a.phase1/"summary.json").read_text())
    if info["status"]!="CONDITIONAL_PROXY_COMPLETE_INPUTS":raise ValueError("Wrong stage1 summary")
    x,y=xy(sites.ra_deg,sites.dec_deg)
    sites["ix"]=np.floor(x/CELL).astype(int);sites["iy"]=np.floor(y/CELL).astype(int)
    local=sites.merge(cells,on=["ix","iy"],how="left",validate="many_to_one",suffixes=("","_cell"))
    local["joint_valid"]=local.area_deg2.notna()
    local.to_csv(a.out/"photometric_site_match.csv",index=False)
    local=local[local.joint_valid].copy()
    if not len(local):raise ValueError("No spatial overlap")
    site_sr=info["geometric_area_deg2"]/len(sites)*(np.pi/180.)**2
    ns,grid,hashes=load_model(a);d=ns["DISTANCES"];dw=trapweights(d)
    all_models=[];base=[]
    # Reproduce both original magnitude limits with the original 32-node
    # quadrature, atmospheric ordering, distance grid, component densities.
    for t in ns["TEFF_DENSITY"].itertuples(index=False):
        rho=ns["component_density"](t.rho_pc3);h=ns["H_THIN"].get(ns["teff_to_spt"](t.teff_mid),187.)
        for comp in ("thin","thick","halo"):
            models=ns["choose_models"](grid,t.teff_lo,t.teff_hi,ns["METALLICITIES"][comp])
            for k,(_,m) in enumerate(models.iterrows()):
                key=dict(teff_lo=t.teff_lo,teff_hi=t.teff_hi,component=comp,model_id=k)
                flux=ns["total_flux_from_model"](m,d)
                ker=ns["galactic_kernel"](d,comp,h)*rho[comp]*dw
                val=np.zeros(2)
                for i in range(0,len(zones),48):
                    zz=zones.iloc[i:i+48];ar=zz.area_deg2.to_numpy()*(np.pi/180.)**2
                    for j,lim in enumerate((26.2,26.5)):
                        val[j]+=np.dot(ar,probabilities(ns,flux,zz,lim)@ker)
                base.append(dict(**key,N_phot=val[0],N_265=val[1]))
                all_models.append((key,m,flux,ker))
        say(f"Reproduced temperature bin {t.teff_lo}-{t.teff_hi} K")
    base=pd.DataFrame(base);base.to_csv(a.out/"photometric_models.csv",index=False)
    chk=model_draw_summary(base,["N_phot","N_265"],SEED)
    chk["reference_26p2_rounded"]=BINS
    chk["delta_26p2"]=chk.N_phot_p50-chk.reference_26p2_rounded
    chk.to_csv(a.out/"baseline_reproduction.csv",index=False)
    n=float(chk.N_phot_p50.sum());n265=float(chk.N_265_p50.sum())
    if abs(n-2.0028)>.0001 or abs(n265-2.676507)>.0001 or chk.delta_26p2.abs().max()>6e-6:
        raise RuntimeError(f"Original photometric baseline not reproduced: {n}, {n265}")
    say(f"Original photometric baseline verified: {n:.8f}, regression={n265:.8f}")
    # Independent quadrature diagnostic on actual model/zone grid, recording
    # a count-weighted discrepancy without altering the original baseline.
    from src.dave_joint_selection import joint_selection
    audits=[]
    for i in np.linspace(0,len(all_models)-1,20).round().astype(int):
        key,m,flux,ker=all_models[i]
        old_n=new_n=0.
        for j in range(0,len(zones),48):
            zz=zones.iloc[j:j+48];ar=zz.area_deg2.to_numpy()*(np.pi/180.)**2
            oldp=probabilities(ns,flux,zz,26.2)
            ss={b:ns["ab_to_ujy"](zz["m5_"+b].to_numpy())[:,None]/5 for b in BANDS}
            ff={b:flux[b][None,:] for b in BANDS}
            exact=joint_selection(ff,ss)
            old_n+=np.dot(ar,oldp@ker);new_n+=np.dot(ar,exact@ker)
        audits.append(dict(**key,original=old_n,independent=new_n,abs_delta=abs(new_n-old_n)))
    aud=pd.DataFrame(audits);aud.to_csv(a.out/"independent_selection_audit.csv",index=False)
    if aud.abs_delta.max()>.002:raise RuntimeError("Original integration accuracy needs review; see independent_selection_audit.csv")
    # Export representative distance nodes at each matched held-out sky site,
    # preserving the per-model/per-site integrated weight exactly.
    groups=list(local.groupby(COLS,sort=False));nrows=0;omitted=0.
    tmp=a.out/"population_nodes.tmp.gz";dest=a.out/"population_nodes.csv.gz"
    with gzip.open(tmp,"wt") as stream:
        first=True
        for j,(key,m,flux,ker) in enumerate(all_models):
            ratios=[float(m["f_"+b])/float(m["f_F444W"]) for b in ("F356W","F410M")]
            if not np.isfinite(ratios).all() or min(ratios)<=0:raise ValueError("Invalid atmosphere colors")
            mag=23.9-2.5*np.log10(flux["F444W"])
            for depths,g in groups:
                zz=pd.DataFrame([depths],columns=COLS)
                w=probabilities(ns,flux,zz,26.2)[0]*ker*site_sr
                total=float(w.sum())
                if total<1e-15:omitted+=total*len(g);continue
                cdf=np.cumsum(w)/total
                q=(np.arange(a.ndistance)+.5)/a.ndistance
                ix=np.searchsorted(cdf,q).clip(0,len(d)-1)
                f=pd.DataFrame(dict(**key,site=np.repeat(g.site.to_numpy(),a.ndistance),
                     distance_pc=np.tile(d[ix],len(g)),m444=np.tile(mag[ix],len(g)),
                     ratio_f356w=ratios[0],ratio_f410m=ratios[1],
                     weight=np.full(len(g)*a.ndistance,total/a.ndistance)))
                f.to_csv(stream,index=False,header=first);first=False;nrows+=len(f)
            if j%50==0:say(f"Exported {j}/{len(all_models)} atmosphere scenarios; {nrows} nodes")
    if nrows==0:raise ValueError("No population weights")
    tmp.replace(dest)
    (a.out/"population_manifest.json").write_text(json.dumps(dict(
        status="BASELINE_REPRODUCED",source_type="EXACT_DAVE26P2_NOTEBOOK",
        notebook_sha256=NB_SHA,zones_sha256=Z_SHA,spatial_histogram_exact=True,
        atmosphere_hashes=hashes,photometric_area_deg2=.5304,photometric_count=n,
        paper_table_count=2.0028,regression_26p5=n265,seed=SEED,ndistance=a.ndistance,
        nodes=nrows,matched_spatial_sites=len(local),geom_area_deg2=info["geometric_area_deg2"],
        omitted_weight_sum_all_models=omitted,
        photometric_models_sha256=sha(a.out/"photometric_models.csv"),
        selection_audit=dict(criterion="independent per-model full-field count difference",
               max_abs_count_difference=float(aud.abs_delta.max()),tested_models=len(aud)),
        notes=["Original independent-Gaussian measured selection and 32-node quadrature retained.",
               "Spatial map rebuilt with same catalog recipe and exact original depth histogram.",
               "PM area sampled independently; conditional independence of photometric selection and astrometric recovery at fixed latent source properties assumed.",
               "Atmosphere ratios are total-flux ratios; no additional aperture correction.",
               "Depth-zone counts are deterministic; PM spatial sampling uncertainty remains."]),indent=2))
    say("EXACT DAVE POPULATION EXPORT COMPLETE")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--notebook",type=Path,required=True);p.add_argument("--zones",type=Path,required=True)
    p.add_argument("--catalog",type=Path,default=ROOT/"Zhenkai/F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits")
    p.add_argument("--phase1",type=Path,default=ROOT/"Dave125_PM_revision")
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--out",type=Path,required=True);p.add_argument("--atmos-dir",type=Path,required=True)
    p.add_argument("--ndistance",type=int,default=32)
    a=p.parse_args()
    if a.ndistance<16:p.error("Require >=16 distance nodes")
    run(a)
