"""Fold spatially resolved recovery through the Dave photometric population.

Only use the FINAL Dave selection model; never multiply N=2 by an arbitrary
area percentage. Inputs are per-model full-field counts and weighted distance
nodes at the 200 held-out geometry sites. Export helper uses the existing
notebook's functions and validates the photometric baseline before writing.
Velocity model: Bensby et al. 2003/2005 stellar ellipsoids and Schonrich et al.
2010 solar peculiar motion. Treat as a kinematic scenario, not a measured UCD
velocity distribution. Earth ephemeris is a proxy for JWST (L2 offset omitted).
Unknown geometry/registration/calibration and out-of-grid parameters are
reported as bounds rather than extrapolated.
"""
from __future__ import annotations
import argparse,gzip,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord, get_body_barycentric, solar_system_ephemeris
from astropy.time import Time
import astropy.units as u
from src.dave_joint_selection import audit_notebook, self_test as selection_self_test

KEY=["teff_lo","teff_hi","component","model_id"]
BANDS=["F115W","F150W","F277W","F444W"]
KIN={"thin":([35.,20.,16.],-15.),"thick":([67.,38.,35.],-46.),
     "halo":([160.,90.,90.],-220.)}
SOLAR=np.array([11.1,12.24,7.25])
ROOT=Path("/mnt/E_202/JWST")
def say(s):print(s,flush=True)

def model_draw_summary(models,columns,seed=260927,n=1200):
    rows=[]
    for (lo,hi),g in models.groupby(["teff_lo","teff_hi"],sort=True):
        rng=np.random.default_rng(seed+int((lo+hi)/2))
        vals=np.zeros((n,len(columns)))
        # Original notebook draws each Galactic component independently.
        groups=[g[g.component==c].sort_values("model_id") for c in KIN]
        if any(len(x)==0 for x in groups):raise ValueError("Missing component")
        for k in range(n):
            for x in groups:
                vals[k]+=x[columns].to_numpy(float)[rng.integers(0,len(x))]
        row={"teff_lo":lo,"teff_hi":hi}
        for j,c in enumerate(columns):
            for q,l in [(16,"p16"),(50,"p50"),(84,"p84")]:
                row[c+"_"+l]=float(np.percentile(vals[:,j],q))
        rows.append(row)
    return pd.DataFrame(rows)

def trapweights(d):
    d=np.asarray(d,float)
    if len(d)<2 or not np.all(np.diff(d)>0):raise ValueError("distance grid")
    h=np.diff(d);return np.r_[h[0]/2,(h[:-1]+h[1:])/2,h[-1]/2]

def export_from_notebook(ns,phase2,out,phase1=None,ndistance=32):
    """Call from the final, executed Dave notebook, NOT an older model.

    ns=globals(); phase2 points to existing stage2 directory. The adapter is
    intentionally strict: it expects the reviewed notebook API, joint depth
    cells with sky coordinates, and the exact final Dave baseline table.
    If the final notebook has a different API, adapt explicitly; do not
    substitute a different catalog or renormalize the counts.
    """
    required=["depth_cells","zones_joint","dave","TEFF_DENSITY","DISTANCE_GRID",
              "choose_atmos_models","hthin_for_teff","local_component_densities",
              "galactic_kernel","model_fluxes_ujy","p_dave_selection",
              "sigmas_from_zone","count_one_model_component","COMPONENT_METALLICITY",
              "MAX_ATMOS_MODELS_PER_BIN_COMPONENT","FIDUCIAL_THICK_TO_THIN",
              "FIDUCIAL_HALO_TO_THIN","DEPTH_BIN_MAG","USABLE_AREA_FACTOR","RNG_SEED"]
    missing=[x for x in required if x not in ns]
    if missing:raise ValueError("Final notebook API differs; missing "+str(missing))
    # An older mosaic notebook has the hybrid cut but omits measured m444<26.2.
    # Audit semantics, not just an accidental agreement with the scalar count.
    selection_audit=audit_notebook(ns)
    phase2=Path(phase2);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    phase1=Path(phase1) if phase1 else phase2.parent/"Dave125_PM_revision"
    info=json.loads((phase1/"summary.json").read_text())
    sites=pd.read_csv(phase2/"site_audit.csv").query("kind=='area_test'").copy()
    if len(sites)!=200 or not sites.site.is_unique:raise ValueError("Wrong held-out sample")
    dep=ns["depth_cells"]; zones=ns["zones_joint"]; dave=ns["dave"]
    if not {"ra","dec","joint_valid","area_deg2",*["m5_"+b for b in BANDS]}.issubset(dep):
        raise ValueError("Need spatial final depth cells, not marginal depth histograms")
    ref_area=float(zones.area_deg2.sum())
    if abs(ref_area-.5304)>.0006 or abs(float(dave.N.sum())-2.)>.03:
        raise ValueError("Notebook is not the final Dave baseline (area/count mismatch)")
    # Rounded manuscript bin values, rather than fitting the total alone.
    for lo,hi,n in [(300,450,.69),(450,600,1.06),(600,750,.22)]:
        x=dave.loc[(dave.teff_lo==lo)&(dave.teff_hi==hi),"N"]
        if len(x)!=1 or abs(float(x.iloc[0])-n)>.015:
            raise ValueError(f"Final Dave bin mismatch: {lo}-{hi} K, expected approximately {n}")
    if not np.isfinite(dave.N).all() or dave.duplicated(["teff_lo","teff_hi"]).any():
        raise ValueError("Invalid reference Dave table")
    if not bool((dep.area_deg2>0).all()):raise ValueError("Invalid depth-cell areas")
    cosdec=np.cos(np.deg2rad(2.2))
    coords=lambda ra,dec:np.c_[np.asarray(ra)*cosdec,np.asarray(dec)]*3600
    dist,ix=cKDTree(coords(dep.ra,dep.dec)).query(coords(sites.ra_deg,sites.dec_deg))
    spacing=np.sqrt(float(np.median(dep.area_deg2)))*3600
    if np.any(dist>2*spacing):
        raise ValueError("Depth cells do not spatially match held-out sites; inspect WCS")
    # The nearest-cell lookup is meaningful for a regular spatial depth map,
    # NOT a magnitude-only histogram or a catalog of selected source positions.
    if not np.allclose(dep.area_deg2, np.median(dep.area_deg2), rtol=.02, atol=0):
        raise ValueError("Need regular equal-area depth cells with spatial registration")
    local=dep.iloc[ix].reset_index(drop=True).copy()
    local["site"]=sites.site.to_numpy()
    local["match_sep_arcsec"]=dist
    local["status"]=sites.status.to_numpy()
    local.to_csv(out/"photometric_site_match.csv",index=False)
    local=local[local.joint_valid.astype(bool)].copy()
    if local.empty:raise ValueError("No joint depth cells")
    dc=["m5_"+b for b in BANDS]
    local[dc]=np.round(local[dc]/ns["DEPTH_BIN_MAG"])*ns["DEPTH_BIN_MAG"]
    site_area=info["geometric_area_deg2"]/len(sites)*ns["USABLE_AREA_FACTOR"]
    d=np.asarray(ns["DISTANCE_GRID"],float); dw=trapweights(d)
    if not np.isfinite(d).all() or np.any(d<=0):raise ValueError("Invalid positive distance grid")
    base=[]; models=[]; nrows=0; omitted=0.
    # Build and validate full-field baseline first; no output nodes from an
    # obsolete notebook. Atmospheric models keep their original IDs/order.
    for _,t in ns["TEFF_DENSITY"].iterrows():
        h=ns["hthin_for_teff"](float(t.teff_mid))
        rho=ns["local_component_densities"](float(t.rho_pc3),
              ns["FIDUCIAL_THICK_TO_THIN"],ns["FIDUCIAL_HALO_TO_THIN"],
              normalization="total_local")
        for comp in KIN:
            atm=ns["choose_atmos_models"](float(t.teff_lo),float(t.teff_hi),
                        ns["COMPONENT_METALLICITY"][comp],ns["MAX_ATMOS_MODELS_PER_BIN_COMPONENT"])
            if atm.empty:raise ValueError("Missing atmospheric model")
            if not {"f_F356W","f_F410M","f_F444W","Radius_pc"}.issubset(atm):
                raise ValueError("Need same Elf Owl grid extended to F356W/F410M")
            for k,(_,m) in enumerate(atm.iterrows()):
                key=dict(teff_lo=float(t.teff_lo),teff_hi=float(t.teff_hi),component=comp,model_id=k)
                # The catalog fixture has m444=31.4-2.5log10(f444_nJy)
                # for all 125 sources. Use matching corrected total model fluxes.
                # Do not silently fold a raw finite-aperture prediction.
                test_d=np.array([10.,100.])
                actual=ns["model_fluxes_ujy"](m,test_d)
                for band in BANDS:
                    expected=10**((23.9-25.)/2.5)*float(m["f_"+band])*(float(m["Radius_pc"])/test_d)**2
                    if not np.allclose(actual[band],expected,rtol=1e-5,atol=0):
                        raise ValueError("Model flux convention is not corrected catalog total uJy: "+band+
                                         ". Audit original notebook aperture treatment before folding.")
                nphot=ns["count_one_model_component"](m,rho[comp],comp,h,zones,"dave")
                if not np.isfinite(nphot) or nphot<0:raise ValueError("Invalid baseline model count")
                base.append(dict(**key,N_phot=float(nphot)))
                models.append((key,m,h,rho[comp]))
    full=pd.DataFrame(base)
    full.to_csv(out/"photometric_models.csv",index=False)
    reproduced=model_draw_summary(full,["N_phot"],int(ns["RNG_SEED"]))
    check=reproduced.merge(dave[["teff_lo","teff_hi","N"]],on=["teff_lo","teff_hi"],validate="one_to_one")
    check["delta"]=check.N_phot_p50-check.N
    check.to_csv(out/"baseline_reproduction.csv",index=False)
    if len(check)!=len(dave) or np.max(np.abs(check.delta))>.02 or abs(check.delta.sum())>.03:
        raise RuntimeError("Original per-bin photometric baseline not reproduced; inspect baseline_reproduction.csv")
    # Weighted quadrature at held-out sites, stratified distance compression.
    # No renormalization to the paper's total. Distance compression retains
    # each local expected count exactly (apart from logged tiny omitted cells).
    file=out/"population_nodes.csv.gz";tmp=out/"population_nodes.tmp.gz"
    with gzip.open(tmp,"wt") as stream:
        first=True
        for j,(key,m,h,rho) in enumerate(models):
            ratios=[float(m["f_"+b])/float(m["f_F444W"]) for b in ("F356W","F410M")]
            if not np.all(np.isfinite(ratios)) or min(ratios)<=0:raise ValueError("Invalid model ratios")
            flux=10**((23.9-25.)/2.5)*float(m["f_F444W"])*(float(m["Radius_pc"])/d)**2
            mag=23.9-2.5*np.log10(flux)
            fsel=ns["model_fluxes_ujy"](m,d)
            kernel=ns["galactic_kernel"](d,key["component"],h)*rho*dw*site_area*(np.pi/180)**2
            for z,group in local.groupby(dc,sort=False):
                zrow=pd.Series(dict(zip(dc,z))); sig=ns["sigmas_from_zone"](zrow)
                p=np.asarray(ns["p_dave_selection"](fsel,sig),float)
                if p.shape!=d.shape or not np.isfinite(p).all() or np.any((p<0)|(p>1)):
                    raise ValueError("Invalid selection probabilities")
                w=kernel*p; total=float(w.sum())
                if total<1e-13:
                    omitted+=max(total,0)*len(group);continue
                cdf=np.cumsum(w)/total
                # Midpoint quantiles, repeat export at higher ndistance to
                # assess integration convergence; no invented photometric prior.
                ind=np.searchsorted(cdf,(np.arange(ndistance)+.5)/ndistance).clip(0,len(d)-1)
                n=len(group)*ndistance
                frame=pd.DataFrame(dict(**key,site=np.repeat(group.site.to_numpy(),ndistance),
                     distance_pc=np.tile(d[ind],len(group)),m444=np.tile(mag[ind],len(group)),
                     ratio_f356w=ratios[0],ratio_f410m=ratios[1],weight=np.full(n,total/ndistance)))
                frame.to_csv(stream,index=False,header=first);first=False;nrows+=len(frame)
            if j%50==0:say("Exported model %d/%d rows=%d"%(j+1,len(models),nrows))
    if nrows==0:raise RuntimeError("No positive weights")
    tmp.replace(file)
    (out/"population_manifest.json").write_text(json.dumps(dict(
         status="BASELINE_REPRODUCED",photometric_area_deg2=ref_area,
         photometric_count=float(check.N_phot_p50.sum()),paper_table_count=float(dave.N.sum()),
         seed=int(ns["RNG_SEED"]),ndistance=ndistance,nodes=nrows,
         selection_audit=selection_audit,
         baseline_bin_checks={"300-450":.69,"450-600":1.06,"600-750":.22},
         source_convention="Zhen-Kai corrected catalog total flux and joint measured magnitude cut",
         photometric_models_sha256=hashlib.sha256((out/"photometric_models.csv").read_bytes()).hexdigest(),
         omitted_weight_sum_all_models=omitted,geom_area_deg2=info["geometric_area_deg2"],
         notes=["Same notebook photometric probabilities, component densities, grid rows and full-field integration.",
                "Spatial depth sampled at held-out geometry sites; no global area-factor shortcut.",
                "Atmosphere models are original nuisance-grid scenarios, not measured prior probabilities.",
                "Population nodes compress distance quadrature by midpoint quantiles."]),indent=2))
    say("POPULATION EXPORT COMPLETE "+str(out))

def basis(l,b):
    return (np.array([-np.sin(l),np.cos(l),0.]),
            np.array([-np.cos(l)*np.sin(b),-np.sin(l)*np.sin(b),np.cos(b)]))

def parallax_rate(ra,dec,mjd1,mjd2):
    sky=SkyCoord(ra*u.deg,dec*u.deg,frame="icrs").galactic
    e,n=basis(sky.l.rad,sky.b.rad)
    dt=(mjd2-mjd1)/365.25
    if abs(dt)<.95:raise ValueError("short epoch baseline")
    with solar_system_ephemeris.set("builtin"):
        r=get_body_barycentric("earth",Time([mjd1,mjd2],format="mjd",scale="utc"))
    # ICRS Cartesian rotation; no translation, coordinates expressed in AU.
    gal=SkyCoord(x=r.x,y=r.y,z=r.z,representation_type="cartesian",frame="icrs").galactic
    delta=(gal.cartesian.xyz[:,1]-gal.cartesian.xyz[:,0]).to_value(u.au)
    return e,n,-np.array([e@delta,n@delta])*1000/dt

def interpolator(g):
    # Same-band colors do not affect the experiment; pool all ratio trials.
    if g.band_second.nunique()!=1:raise ValueError("One selected band per site")
    same=g.band_second.iloc[0]=="F444W"
    g=g.copy()
    if same:
        g["ratio"]=1.
        g=g.groupby(["mag","ratio","mu"],as_index=False).agg(
             recovery=("recovery","mean"),
             calibration=("calibration",lambda x:"CALIBRATED" if (x=="CALIBRATED").all() else "INSUFFICIENT"))
    # The stationary null is a false-positive experiment, not a completeness
    # measurement. True motion recovery at exactly zero is defined as zero.
    g.loc[g.mu==0,"recovery"]=0.
    g.loc[(g.mu>0)&(g.calibration!="CALIBRATED"),"recovery"]=np.nan
    m=np.sort(g.mag.unique());r=np.sort(g.ratio.unique());mu=np.sort(g.mu.unique())
    if len(m)<2 or len(mu)<3 or (not same and len(r)<2):
        raise ValueError("Need full expanded grid run, not compare mode")
    idx=pd.MultiIndex.from_product([m,r,mu],names=["mag","ratio","mu"])
    if g.duplicated(["mag","ratio","mu"]).any():raise ValueError("Duplicate recovery cells")
    z=g.set_index(["mag","ratio","mu"]).recovery.reindex(idx).to_numpy().reshape(len(m),len(r),len(mu))
    return RegularGridInterpolator((m,np.log(r),mu),z,bounds_error=False,fill_value=np.nan),same

def run(pop,gridrun,phase2,out,nvel=32,velocity_scale=1.,seed=20261206):
    pop=Path(pop);gridrun=Path(gridrun);phase2=Path(phase2);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((pop/"population_manifest.json").read_text())
    if manifest["status"]!="BASELINE_REPRODUCED":raise ValueError("Photometric baseline not validated")
    if manifest.get("source_type")=="EXACT_DAVE26P2_NOTEBOOK":
        if (manifest.get("notebook_sha256")!="0b6af1d124853a8fd040ce4ce41008373f9ee7c3a2b18c3c13217068af6d5631"
            or manifest.get("zones_sha256")!="b4ac66d6c64a511508460caf3ba625a04f7e011514a130332a354b21c2401b2b"
            or manifest.get("spatial_histogram_exact") is not True
            or abs(manifest.get("photometric_count",0)-2.0028)>.0001
            or abs(manifest.get("regression_26p5",0)-2.676507)>.0001
            or manifest.get("selection_audit",{}).get("max_abs_count_difference",np.inf)>.002):
            raise ValueError("Exact Dave notebook export did not pass provenance and numerical gates")
    elif "selection_audit" not in manifest or manifest["selection_audit"]["max_abs_probability_difference"]>.005:
        raise ValueError("Re-export after exact joint selection audit; legacy manifests are not accepted")
    if manifest.get("photometric_models_sha256")!=hashlib.sha256((pop/"photometric_models.csv").read_bytes()).hexdigest():
        raise ValueError("Photometric model weights differ from validated export")
    summary=json.loads((gridrun/"summary.json").read_text())
    if summary["mode"]!="grid":raise ValueError("Require extended grid run")
    if manifest.get("source_type")=="EXACT_DAVE26P2_NOTEBOOK" and summary.get("status")!="QA_SCREENED_CONDITIONAL_GRID":
        raise ValueError("Require the held-out QA-screened Stage 4 grid")
    base=pd.read_csv(pop/"photometric_models.csv")
    if base.duplicated(KEY).any() or (base.N_phot<0).any():raise ValueError("Invalid baseline models")
    sites=pd.read_csv(phase2/"site_audit.csv").query("kind=='area_test'").set_index("site")
    audit=pd.read_csv(gridrun/"audit.csv").set_index("site")
    recovery=pd.read_csv(gridrun/"site_recovery.csv.gz").query("kind=='area_test'")
    interp={};pos={}
    for q,g in recovery.groupby("site"):
        if q not in sites.index or q not in audit.index or audit.loc[q,"status"]!="TESTED":raise ValueError("Grid/site audit mismatch")
        interp[q]=interpolator(g)
        s=sites.loc[q];a=audit.loc[q]
        pos[q]=parallax_rate(s.ra_deg,s.dec_deg,a.mjd_ref,a.mjd_second)
    rng=np.random.default_rng(seed)
    # Common velocity draws by component reduce MC noise between model cells.
    vels={}
    for comp,(sig,lag) in KIN.items():
        vels[comp]=rng.normal(0,np.asarray(sig)*velocity_scale,size=(nvel,3))+np.array([0,lag,0])-SOLAR
    records=[];chunks=0;seen=0
    for x in pd.read_csv(pop/"population_nodes.csv.gz",chunksize=50000):
        if not set(KEY+["site","distance_pc","m444","ratio_f356w","ratio_f410m","weight"]).issubset(x):raise ValueError("Population node schema")
        if not np.isfinite(x[["distance_pc","m444","ratio_f356w","ratio_f410m","weight"]]).all().all():raise ValueError("Nonfinite population nodes")
        if (x[["distance_pc","ratio_f356w","ratio_f410m"]]<=0).any().any() or (x.weight<0).any():raise ValueError("Invalid weights/ratios")
        if not x.site.isin(sites.index).all() or not x.component.isin(KIN).all():raise ValueError("Wrong sample or component")
        x["N_geo"]=x.weight;x["N_pm_lower"]=0.;x["N_pm_upper"]=0.;x["N_unsupported"]=0.
        for (q,comp),g in x.groupby(["site","component"]):
            ids=g.index
            if sites.loc[q,"status"]=="NO_PAIR":continue
            if q not in interp:
                x.loc[ids,"N_pm_upper"]=g.weight
                x.loc[ids,"N_unsupported"]=g.weight
                continue
            it,same=interp[q];e,n,px=pos[q]
            v=vels[comp]; tang=np.c_[v@e,v@n]
            # Apparent velocity from physical proper motion + actual pair
            # parallax displacement / baseline; Earth barycentric proxy.
            d=g.distance_pc.to_numpy()[:,None,None]
            mu=np.linalg.norm((1000/4.74047*tang[None,:,:]+px[None,None,:])/d,axis=2)
            band=recovery.loc[recovery.site==q,"band_second"].iloc[0]
            ratio=np.ones(len(g)) if same else g["ratio_"+band.lower()].to_numpy()
            pts=np.stack([np.broadcast_to(g.m444.to_numpy()[:,None],mu.shape),
                          np.broadcast_to(np.log(ratio)[:,None],mu.shape),mu],axis=-1)
            pr=it(pts);bad=~np.isfinite(pr)
            low=np.where(bad,0.,np.clip(pr,0,1)).mean(axis=1)
            high=np.where(bad,1.,np.clip(pr,0,1)).mean(axis=1)
            x.loc[ids,"N_pm_lower"]=g.weight.to_numpy()*low
            x.loc[ids,"N_pm_upper"]=g.weight.to_numpy()*high
            x.loc[ids,"N_unsupported"]=g.weight.to_numpy()*bad.mean(axis=1)
        records.append(x.groupby(KEY,as_index=False)[["N_geo","N_pm_lower","N_pm_upper","N_unsupported"]].sum())
        chunks+=1;seen+=len(x)
        if chunks%20==0:say("Folded %d weighted nodes"%seen)
    if not records:raise ValueError("No population nodes")
    val=pd.concat(records,ignore_index=True).groupby(KEY,as_index=False).sum()
    if len(val.merge(base[KEY],on=KEY,how="left",indicator=True).query("_merge!='both'")):
        raise ValueError("Unrecognized atmospheric model IDs")
    models=base.merge(val,on=KEY,how="left",validate="one_to_one").fillna(0.)
    if (models.N_pm_lower>models.N_pm_upper+1e-12).any() or (models.N_pm_upper>models.N_geo+1e-12).any():
        raise AssertionError("Invalid completeness bounds")
    models.to_csv(out/"population_model_counts.csv",index=False)
    cols=["N_phot","N_geo","N_pm_lower","N_pm_upper","N_unsupported"]
    bybin=model_draw_summary(models,cols,int(manifest["seed"]))
    bybin.to_csv(out/"population_pm_by_teff.csv",index=False)
    report={c:float(bybin[c+"_p50"].sum()) for c in cols}
    if abs(report["N_phot"]-manifest["photometric_count"])>.03:
        raise RuntimeError("Photometric baseline changed during folding")
    report.update(status="CONDITIONAL_KINEMATIC_SCENARIO",n_velocity_draws=nvel,
                  velocity_scale=velocity_scale,n_nodes=seen,
                  geometry_sampling_exceeds_full_count_models=int((models.N_geo>models.N_phot).sum()),
                  references=["Bensby et al. 2005 A&A 433, 185 (Table A.1 velocity model; density fractions NOT used)",
                              "Schonrich, Binney & Dehnen 2010 MNRAS 403, 1829"],
                  notes=["Velocity ellipsoids are local stellar proxies, not a calibrated BD age distribution.",
                         "Parallax uses Earth, not JWST, barycentric positions; directional recovery averaged.",
                         "No extrapolation in magnitude, filter-specific ratio or motion.",
                         "Upper/lower bracket untested support and registration, not statistical confidence intervals.",
                         "Median by Teff bin follows original notebook nuisance-grid sampling; site/velocity/bootstrap convergence still needed.",
                         "The photometric expectation and expected PM detections are distinct quantities."])
    (out/"population_pm_summary.json").write_text(json.dumps(report,indent=2))
    say(json.dumps(report,indent=2))

def self_test():
    selection_self_test()
    d=np.array([1.,2.,4.]);assert np.isclose(trapweights(d).sum(),3)
    e,n=basis(.3,.7);assert abs(e@n)<1e-12 and np.isclose(e@e,1) and np.isclose(n@n,1)
    g=pd.DataFrame([dict(band_second="F356W",mag=m,ratio=r,mu=mu,
       recovery=mu/100,calibration="CALIBRATED") for m in [25.,26.] for r in [.1,1.] for mu in [0.,50.,100.]])
    it,_=interpolator(g)
    assert np.isclose(it([[25.5,np.log(.3),25.]])[0],.25)
    assert np.isnan(it([[24.,np.log(.3),25.]])[0])
    x=pd.DataFrame([dict(teff_lo=300,teff_hi=450,component=c,model_id=0,N_phot=1.) for c in KIN])
    assert model_draw_summary(x,["N_phot"]).N_phot_p50.iloc[0]==3.
    say("Population quadrature, projection, interpolation and baseline-draw checks passed")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--population",type=Path)
    p.add_argument("--grid-run",type=Path)
    p.add_argument("--phase2",type=Path,default=ROOT/"Dave125_PM_stage2")
    p.add_argument("--out",type=Path,default=ROOT/"Dave125_PM_population")
    p.add_argument("--nvel",type=int,default=32)
    p.add_argument("--velocity-scale",type=float,default=1.)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if not a.self_test:
        if not a.population or not a.grid_run:p.error("Require validated --population and --grid-run")
        if a.nvel<8 or a.velocity_scale<=0:p.error("Invalid velocity scenario")
        run(a.population,a.grid_run,a.phase2,a.out,a.nvel,a.velocity_scale)
