#!/usr/bin/env python3
"""Completeness02B: family-specific readers; local spectrum/throughput format validation and signed photometry.
Read-only except a fresh output directory. No downloads, SED fitting, model
selection, injection or changes to previous files. Synthetic photometry is
calculated ONLY for samples with explicit recognizable wavelength/flux units.
Ambiguous model formats are reported, never guessed.
"""
import argparse, hashlib, json, os, re, sys, traceback, zipfile
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy import units as u

CORE=("F115W","F150W","F277W","F356W","F410M","F444W")
SEED=20261208
MODELS=Path("/mnt/E_202/Brown_Dwarf_Models")
CAT=Path("/mnt/E_202/JWST/Zhenkai/F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits")
def say(x):print(x,flush=True)
def need(v,msg):
    if not v:raise ValueError(msg)
def js(p,x):p.write_text(json.dumps(x,indent=2,default=str)+"\n")
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def trap(y,x):
    return float(np.trapezoid(y,x) if hasattr(np,"trapezoid") else np.trapz(y,x))
def unit_text(v):
    if isinstance(v,bytes):return v.decode(errors="replace")
    return str(v or "")
def parse_unit(s):
    s=unit_text(s).strip().replace("microns","um").replace("micron","um").replace("Angstroms","Angstrom")
    need(bool(s),"Missing unit")
    aliases={"ANGSTROMS":"Angstrom","AA":"Angstrom","FLAM":"erg / (s cm2 Angstrom)",
             "ERG/S/CM2/AA":"erg / (s cm2 Angstrom)","erg/cm**2/s/cm":"erg / (s cm3)",
             "W/m2/m":"W / m3","W/m2/um":"W / (m2 um)"}
    return u.Unit(aliases.get(s,s))
def filter_curve(p,b,variant):
    with p.open("rt",errors="replace") as f:head="".join(f.readline() for _ in range(3))
    need("micron" in head.lower() or re.search(r"\bum\b",head.lower()),"Wavelength unit not explicit")
    a=np.loadtxt(p);need(a.ndim==2 and a.shape[1]==2 and len(a)>20,"Unexpected filter columns")
    w,r=a.T;need(np.isfinite(a).all() and np.all(w>0) and np.all(np.diff(w)>0),"Invalid wavelength grid")
    need(np.min(r)>=0 and 0<np.max(r)<=1.01,"Invalid throughput")
    den=trap(r/w,w);need(den>0,"Zero integrated throughput")
    pivot=np.sqrt(trap(r*w,w)/den)
    nominal=int(b[1:-1])/100
    need(.75*nominal<pivot<1.25*nominal,"Pivot inconsistent with filename")
    cumulative=np.r_[0,np.cumsum((r[1:]/w[1:]+r[:-1]/w[:-1])*np.diff(w)/2)]/den
    lo,hi=np.interp([.0005,.9995],cumulative,w)
    return (w,r),dict(filter=b,variant=variant,path=str(p),sha256=sha(p),points=len(w),pivot_um=pivot,wave_min_um=w.min(),wave_max_um=w.max(),support_999_um_low=lo,support_999_um_high=hi,peak_response=r.max(),status="NUMERIC_QC_PASS_RELEASE_UNVERIFIED")
def synthetic(w,f,fw,fr):
    # Photon-counting AB-equivalent Fnu = integral(Fnu T dlnlambda) /
    # integral(T dlnlambda). No flux outside the spectrum is invented.
    need(np.isfinite(w).all() and np.isfinite(f).all() and len(w)>10 and np.all(w>0) and np.all(np.diff(w)>0),"Invalid spectrum grid")
    need(np.all(f>=0) and np.any(f>0),"Negative or empty model spectrum")
    # Union of the two wavelength grids avoids losing narrow spectral features.
    grid=np.unique(np.r_[fw,w[(w>fw[0])&(w<fw[-1])], [x for x in (w[0],w[-1]) if fw[0]<x<fw[-1]]])
    tr=np.interp(grid,fw,fr);den=trap(tr/grid,grid)
    inside=(grid>=w[0])&(grid<=w[-1])
    # Integrate over overlap with explicit boundaries; no extrapolation.
    z=grid[inside]
    need(len(z)>1,"No bandpass overlap")
    rr=tr[inside];overlap=trap(rr/z,z)/den
    need(overlap>=.999,"Insufficient throughput coverage")
    ff=np.interp(z,w,f)
    val=trap(ff*rr/z,z)/trap(rr/z,z)
    need(np.isfinite(val) and val>=0,"Invalid synthetic flux")
    return val,overlap
def as_fnu(w,f,wu,fu):
    wav=(np.asarray(w,dtype=float)*parse_unit(wu)).to(u.um)
    # Relative surface spectra may be flux densities or radiances. The
    # steradian is a constant normalization and cancels in colors.
    q=np.asarray(f,dtype=float)*parse_unit(fu)
    try:v=q.to_value(u.Jy,equivalencies=u.spectral_density(wav))
    except u.UnitConversionError:
        v=(q*u.sr).to_value(u.Jy,equivalencies=u.spectral_density(wav))
    ix=np.argsort(wav.value);return wav.value[ix],np.asarray(v)[ix]
def inspect_spectrum(p,family):
    """Return metadata and, only for explicit 1-D wavelength/flux pairs, arrays."""
    meta=dict(path=str(p),bytes=p.stat().st_size,format=p.suffix.lower())
    arrays=None
    if p.suffix.lower() in {".nc",".nc4",".h5",".hdf5"}:
        import h5py
        with h5py.File(p,"r") as h:
            ds={}
            def visit(n,o):
                if isinstance(o,h5py.Dataset):
                    ds[n]={"shape":list(o.shape),"dtype":str(o.dtype),"units":unit_text(o.attrs.get("units",o.attrs.get("unit",""))),"long_name":unit_text(o.attrs.get("long_name",""))}
            h.visititems(visit);meta["datasets"]=ds
            meta["attributes"]={k:str(v)[:600] for k,v in h.attrs.items()}
            waves=[n for n,v in ds.items() if len(v["shape"])==1 and v["shape"][0]>100 and re.search(r"^(wavelengths?|wave|lambda|wl|wno|wavenumber)$",n.rsplit("/",1)[-1],re.I)]
            fluxes=[n for n,v in ds.items() if len(v["shape"])==1 and v["shape"][0]>100 and re.search(r"^(flux|fluxes|spectrum|spectra|fnu|flambda|surface_flux|flux_density|flux_emission)$",n.rsplit("/",1)[-1],re.I)]
            pairs=[(w,f) for w in waves for f in fluxes if ds[w]["shape"]==ds[f]["shape"] and ds[w]["units"] and ds[f]["units"]]
            if len(pairs)==1:
                w,f=pairs[0];meta["selected_columns"]=[w,f]
                arrays=(np.asarray(h[w]),np.asarray(h[f]),ds[w]["units"],ds[f]["units"])
    elif p.suffix.lower() in {".fits",".fit"}:
        with fits.open(p,memmap=True,lazy_load_hdus=True) as h:
            meta["hdus"]=[];pairs=[]
            for i,q in enumerate(h):
                v={"hdu":i,"name":q.name,"header":{k:str(q.header[k]) for k in q.header if re.match(r"^(BUNIT|TUNIT|TTYPE|NAXIS|CTYPE|CUNIT|CRVAL|CDELT|CRPIX|TEFF|LOGG|METAL)",k)}}
                if isinstance(q,(fits.BinTableHDU,fits.TableHDU)):
                    v["columns"]=[{"name":c.name,"unit":str(c.unit or ""),"format":str(c.format)} for c in q.columns]
                    waves=[c for c in q.columns if re.fullmatch(r"wavelengths?|wave|lambda|wl",c.name,re.I) and c.unit]
                    fluxes=[c for c in q.columns if re.fullmatch(r"flux|fluxes|spectrum|spectra|fnu|flambda|surface_flux|flux_density|flux density",c.name,re.I) and c.unit]
                    for w in waves:
                        for f in fluxes:
                            x=np.asarray(q.data[w.name]).squeeze();y=np.asarray(q.data[f.name]).squeeze()
                            if x.ndim==y.ndim==1 and x.shape==y.shape and len(x)>100:pairs.append((i,w.name,f.name,x.copy(),y.copy(),w.unit,f.unit))
                meta["hdus"].append(v)
            if len(pairs)==1:
                i,w,f,x,y,wu,fu=pairs[0];meta["selected_columns"]=[i,w,f];arrays=(x,y,wu,fu)
    else:
        # Text model formats need a documented column/units contract; do
        # not guess whether second column is F_lambda or F_nu.
        with p.open("rb") as f:meta["preview"]=f.read(4096).decode("utf-8","replace").splitlines()[:14]
        head=" ".join(x for x in meta["preview"] if x.lstrip().startswith("#"))
        if family=="LOWZ" and "Wavelength [um]" in head and "Fp [W/m2/m]" in head:
            wu,fu="um","W/m2/m"
        elif family in {"ATMO2020_CEQ","ATMO2020_NEQ_weak","ATMO2020_NEQ_strong"} and "Wavelength [microns]" in head and "Flux [W/m2/micron]" in head:
            wu,fu="um","W/m2/um"
        elif family=="ATMO2020pp" and "Wavelength [um]" in head and "Spectral Flux [W/m2/um]" in head:
            wu,fu="um","W/m2/um"
        else:return meta,None
        a=np.loadtxt(p,comments="#")
        need(a.ndim==2 and a.shape[1]==2,"Unexpected text spectrum columns")
        arrays=(a[:,0],a[:,1],wu,fu)
        meta["selected_columns"]=[0,1];meta["header_units"]=[wu,fu]
    return meta,arrays
def model_pool(root):
    # Use real spectral filenames/directories, not chemical profiles,
    # evolution tracks or index CSVs. Bobcat archives are not extracted here.
    rules=[
      ("LOWZ",root/"LOWZ/models","*_spec.txt"),
      ("Elf_Owl",root/"Sonora_ElfOwl_v2_Y","spectra_*.nc"),
      ("Flame_Skimmer",root/"Sonora_Flame_Skimmer/spectra","spectra_*.nc"),
      ("SAND_recommended",root/"sand_models/SAND and SANDee/SAND/recommended","SAND_*.fits"),
      ("SAND_rest",root/"sand_models/SAND and SANDee/SAND/rest","SAND_*.fits"),
      ("ATMO2020_FITS",root/"ATMO_models/ATMO2020_STScI_original","spec_*.fits"),
      ("ATMO2020_CEQ",root/"phillips2020/atmosphere_models/CEQ_spectra","spec_*.txt"),
      ("ATMO2020_NEQ_weak",root/"phillips2020/atmosphere_models/NEQ_weak_spectra","spec_*.txt"),
      ("ATMO2020_NEQ_strong",root/"phillips2020/atmosphere_models/NEQ_strong_spectra","spec_*.txt"),
      ("ATMO2020pp",root/"ATMO_models/ATMO2020pp_ERC","spec_*"),
    ]
    for family,folder,pattern in rules:
        paths=sorted(p for p in folder.rglob(pattern) if p.is_file() and p.stat().st_size>0 and p.suffix.lower() in {".fits",".fit",".nc",".nc4",".h5",".dat",".txt",".spec"}) if folder.is_dir() else []
        yield family,folder,paths
def candidate_photometry(inventory,cat,out):
    d=pd.read_csv(inventory/"dave7_input_PRIVATE.csv",dtype={"candidate_id":str})
    b=pd.read_csv(inventory/"bd212_input_PRIVATE.csv",dtype={"candidate_id":str})
    need(len(d)==d.candidate_id.nunique()==7 and len(b)==b.candidate_id.nunique()==212,"Wrong input roster")
    q=pd.concat([d[["candidate_id","ra_deg","dec_deg"]].assign(project="Dave"),b[["candidate_id","ra_deg","dec_deg"]].assign(project="BD212")],ignore_index=True)
    need(q.candidate_id.str.fullmatch(r"[0-9]+").all(),"Invalid ID")
    q["candidate_id"]=q.candidate_id.astype(np.int64)
    with fits.open(cat,memmap=True) as h:
        c=h[1];need(c.header["NAXIS2"]==3280023 and len(c.columns)==285,"Wrong parent")
        ids=np.asarray(c.data["ID"]);need(ids.dtype.kind in "iu","Non-integer parent IDs")
        k=np.flatnonzero(np.isin(ids,q.candidate_id.unique()));need(len(k)==q.candidate_id.nunique(),"Parent ID multiplicity mismatch")
        f=pd.DataFrame({"candidate_id":np.asarray(ids[k],np.int64),"ra_catalog":np.asarray(c.data["RA"][k],float),"dec_catalog":np.asarray(c.data["Dec"][k],float)})
        units={}
        for band in ("F115W","F150W","F277W","F444W"):
            for col in ("f_"+band,"new_e_"+band):
                units[col]=str(c.columns[col].unit or "")
                if col.startswith("f_"):need(units[col]=="nJy","Unexpected flux unit")
                f[col]=np.asarray(c.data[col][k],float)
    q=q.merge(f,on="candidate_id",validate="many_to_one")
    need(np.allclose(q.ra_deg,q.ra_catalog,rtol=0,atol=1e-6) and np.allclose(q.dec_deg,q.dec_catalog,rtol=0,atol=1e-6),"Catalog coordinate mismatch")
    q.to_csv(out/"candidate_signed_photometry_PRIVATE.csv",index=False)
    qc=[]
    for project,g in q.groupby("project"):
        for band in ("F115W","F150W","F277W","F444W"):
            f=g["f_"+band];e=g["new_e_"+band];valid=np.isfinite(f)&np.isfinite(e)&(e>0)
            qc.append(dict(project=project,filter=band,n=len(g),finite_positive_error=int(valid.sum()),negative_flux=int((f<0).sum()),error_unit=units["new_e_"+band] or "UNSPECIFIED"))
    pd.DataFrame(qc).to_csv(out/"candidate_photometry_qc.csv",index=False)
    return units
def error_unit_audit(cat,phot,out):
    rows=[]
    d=pd.read_csv(phot)
    with fits.open(cat,memmap=True) as h:
        c=h[1];ids=np.asarray(c.data["ID"])
        k=np.flatnonzero(np.isin(ids,d.candidate_id.unique()))
        need(len(k)==d.candidate_id.nunique(),"Error audit ID mismatch")
        f=pd.DataFrame({"candidate_id":ids[k].astype(np.int64)})
        for b in ("F115W","F150W","F277W","F444W"):
            for col in ("e_"+b,"new_e_"+b,"snr_"+b,"SNR_"+b):
                if col in c.columns.names:f[col]=np.asarray(c.data[col][k],float)
        q=d.merge(f,on="candidate_id",validate="many_to_one",suffixes=("","_check"))
        for b in ("F115W","F150W","F277W","F444W"):
            ne=q["new_e_"+b].to_numpy(float)
            need(np.allclose(ne,q["new_e_"+b+"_check"].to_numpy(float),rtol=1e-13,atol=0,equal_nan=True),"Corrected error values changed")
            row={"filter":b,"new_error_unit":str(c.columns["new_e_"+b].unit or ""),"new_error_median":float(np.nanmedian(ne))}
            orig="e_"+b
            if orig in q:
                e=q[orig].to_numpy(float);ok=np.isfinite(e)&(e>0)&np.isfinite(ne)&(ne>0)
                row.update(original_error_unit=str(c.columns[orig].unit or ""),n_comparable=int(ok.sum()),median_new_to_original=float(np.median(ne[ok]/e[ok])) if ok.any() else None)
            for col in ("snr_"+b,"SNR_"+b):
                if col in q:
                    sn=q[col].to_numpy(float);calc=q["f_"+b].to_numpy(float)/ne;ok=np.isfinite(sn)&np.isfinite(calc)
                    row["snr_column"]=col;row["n_snr_comparable"]=int(ok.sum());row["n_snr_matches_corrected"]=int(np.isclose(sn[ok],calc[ok],rtol=1e-5,atol=1e-6).sum())
            rows.append(row)
        js(out/"catalog_error_header.json",{k:str(c.header[k]) for k in c.header if k.startswith(("HISTORY","COMMENT")) or k in ("EXTNAME","ORIGIN","DATE")})
    pd.DataFrame(rows).to_csv(out/"corrected_error_unit_audit.csv",index=False)
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    depth=json.loads((a.depth/"summary.json").read_text())
    need(depth["measured_site_filter_pairs"]==188 and depth["expected_site_filter_pairs"]==192 and depth["wcs_audit_sha256"]=="60f7ebf396cc4786ceb5331714c8f2ff1d0a7575236e6f19e351157ddf9c8380","Not reviewed corrected depth run")
    p=pd.read_csv(a.plan/"filter_geometry.csv")
    bands=sorted(set(p["filter"])|set(CORE))
    need(all(re.fullmatch(r"F\d{3,4}[WMN]",b) for b in bands),"Invalid filter names")
    curve={};fr=[];comparison=[]
    base=a.models/"phillips2020/filters/JWST_photometry"
    for b in bands:
        for v in ("modA","modB","modAB_mean"):
            p=base/("NIRCAM_"+v)/("NIRCAM-"+b+".txt")
            try:
                values,rec=filter_curve(p,b,v);curve[b,v]=values;fr.append(rec)
            except Exception as e:fr.append(dict(filter=b,variant=v,path=str(p),status="BLOCKED",reason=repr(e)))
        if all((b,v) in curve for v in ("modA","modB","modAB_mean")):
            w,r=curve[b,"modAB_mean"];x,y=curve[b,"modA"];q,s=curve[b,"modB"]
            avg=(np.interp(w,x,y,left=0,right=0)+np.interp(w,q,s,left=0,right=0))/2
            comparison.append(dict(filter=b,relative_integrated_abs_mean_difference=trap(abs(r-avg)/w,w)/trap(r/w,w)))
    pd.DataFrame(fr).to_csv(a.out/"throughput_validation.csv",index=False)
    pd.DataFrame(comparison).to_csv(a.out/"module_mean_check.csv",index=False)
    models=[];metadata=[];phot=[];pool=[]
    for family,folder,paths in model_pool(a.models):
        say(f"{family}: {len(paths)} spectral filename candidates")
        pool.append(dict(family=family,root=str(folder),spectral_candidates=len(paths)))
        if not paths:continue
        # Deterministic, spread across sorted files, not scientific population
        # weights; only a small schema/synthetic photometry pilot.
        picks=np.unique(np.linspace(0,len(paths)-1,min(a.samples,len(paths)),dtype=int))
        for k in picks:
            p=paths[k];rec=dict(family=family,path=str(p))
            try:
                meta,arr=inspect_spectrum(p,family);metadata.append(dict(family=family,**meta))
                if arr is None:rec["status"]="SCHEMA_REVIEW_REQUIRED"
                else:
                    w,f=as_fnu(*arr);rec.update(status="EXPLICIT_UNITS_READ",wave_min_um=float(w.min()),wave_max_um=float(w.max()),points=len(w),wavelength_unit=str(arr[2]),flux_unit=str(arr[3]))
                    vals={}
                    for b in bands:
                        for v in ("modA","modB","modAB_mean"):
                            if (b,v) not in curve:continue
                            try:vals[b,v]=synthetic(w,f,*curve[b,v])
                            except Exception as e:phot.append(dict(family=family,path=str(p),filter=b,variant=v,status="BLOCKED",reason=repr(e)))
                    for (b,v),(value,coverage) in vals.items():
                        ref=vals.get(("F444W",v),(np.nan,np.nan))[0]
                        phot.append(dict(family=family,path=str(p),filter=b,variant=v,status="PILOT_SYNTHETIC",relative_fnu_to_f444w=value/ref if ref>0 else np.nan,throughput_coverage=coverage))
            except Exception as e:rec.update(status="BLOCKED",reason=repr(e))
            models.append(rec)
    pd.DataFrame(pool).to_csv(a.out/"spectral_pool_counts.csv",index=False)
    pd.DataFrame(models).to_csv(a.out/"spectral_sample_audit.csv",index=False)
    js(a.out/"spectral_sample_metadata.json",metadata)
    pd.DataFrame(phot,columns=["family","path","filter","variant","status","reason","relative_fnu_to_f444w","throughput_coverage"]).to_csv(a.out/"synthetic_photometry_PILOT.csv",index=False)
    units=candidate_photometry(a.inventory,a.catalog,a.out)
    error_unit_audit(a.catalog,a.out/"candidate_signed_photometry_PRIVATE.csv",a.out)
    summary=dict(status="FORMAT_PILOT_COMPLETE",gate="HOLD_FOR_PHYSICAL_TEMPLATE_REVIEW",model_samples=len(models),sample_status=pd.Series([x["status"] for x in models]).value_counts().to_dict(),filter_curves_valid=len(curve),expected_filter_curves=3*len(bands),synthetic_rows=sum(x["status"]=="PILOT_SYNTHETIC" for x in phot),catalog_units=units,
       notes=["Local throughput numerical QC only; exact release/system convention requires documentation before production.","No spectrum unit assumptions, no extrapolated model wavelengths. Pilot sampled models are not population weights or best fits.","Signed measured fluxes preserved; corrected errors with unspecified units require catalog provenance before likelihood.","Bobcat archive and empirical confirmed spectra not extracted or downloaded. Model adapters and physical library coverage remain pending.","Depth pilot retained; full survey/epoch depth database remains pending, distinct from coadds. No morphology completeness, galaxy injections, model fitting or downloads."])
    js(a.out/"summary.json",summary);say(json.dumps(summary,indent=2))
def self_test():
    w=np.linspace(1,5,1001);f=np.full_like(w,2.)
    x=np.linspace(2,4,101);r=np.sin(np.pi*(x-2)/2)**2
    v,c=synthetic(w,f,x,r);need(abs(v-2)<1e-10 and c>.999,"Flat Fnu test")
    z,ff=as_fnu(w,f,"um","Jy");need(np.allclose(ff,f),"Jy conversion")
    try:synthetic(w[w<3],f[w<3],x,r)
    except ValueError:pass
    else:raise ValueError("Truncated spectrum accepted")
    # Unit equivalence including per-meter versus per-micron and FLAM.
    expected=np.full_like(w,2.)
    for wu,fu in [("um","W/m2/m"),("um","W/m2/um"),("ANGSTROMS","FLAM"),("AA","ERG/S/CM2/AA"),("um","erg/cm**2/s/cm")]:
        wave=(w*u.um).to_value(parse_unit(wu))
        fl=(expected*u.Jy).to_value(parse_unit(fu),equivalencies=u.spectral_density(w*u.um))
        ww,ff=as_fnu(wave,fl,wu,fu)
        need(np.allclose(ww,w) and np.allclose(ff,expected,rtol=1e-12),"Unit roundtrip "+fu)
    say("02B synthetic photometry and unit self-tests passed")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inventory",type=Path);p.add_argument("--plan",type=Path);p.add_argument("--depth",type=Path);p.add_argument("--out",type=Path)
    p.add_argument("--models",type=Path,default=MODELS);p.add_argument("--catalog",type=Path,default=CAT);p.add_argument("--samples",type=int,default=6);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    else:
        if not all((a.inventory,a.plan,a.depth,a.out)) or a.out.exists() or not 1<=a.samples<=12:p.error("Need inputs/new output and 1-12 samples per group")
        rc=0
        try:self_test();main(a)
        except Exception:
            rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
        finally:
            sys.stdout.flush();sys.stderr.flush()
            with zipfile.ZipFile(a.out/"review_completeness02b.zip","w",zipfile.ZIP_DEFLATED) as z:
                for f in sorted(a.out.iterdir()):
                    if f.is_file() and f.suffix in {".csv",".json",".txt",".png"}:z.write(f,f.name)
                log=Path(str(a.out)+".log")
                if log.is_file():z.write(log,"run.log")
            say("REVIEW_ZIP="+str(a.out/"review_completeness02b.zip"))
        raise SystemExit(rc)
