#!/usr/bin/env python3
"""03: empirical spectra and candidate-compatible spectral scenarios.
Read-only input DB. Signed native four-band photometry. Profile positive scale.
No population weights, no morphology cuts, no motion classification.
"""
import argparse,hashlib,json,re,sqlite3,sys,traceback,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
import completeness02c_reference_library as lib
import completeness02b_model_readers as m

BANDS=["F115W","F150W","F277W","F444W"]
DAVE={268944,387132,423357,711005,920430,1038406,1651050}
def check(x,msg):lib.need(bool(x),msg)
def empirical(a,curves):
    inv=json.loads((a.library/"empirical_inventory.json").read_text())
    check(inv["doi"]=="10.5281/zenodo.14976898","Unexpected empirical record")
    files=[r for r in inv["files"] if r["filename"].endswith(".mrt") and r["status"]=="DOWNLOADED_CHECKSUM_OK"]
    check(len(files)==23,"Expected 23 checksum-verified spectra")
    rows=[];audit=[]
    for r in files:
        p=a.cache/"beiler2025_erratum"/r["filename"]
        z=dict(family="EMPIRICAL_BEILER2025",path=p.name,status="FAILED")
        try:
            raw=p.read_bytes();alg,want=r["checksum"].split(":")
            check(hashlib.new(alg,raw).hexdigest()==want and len(raw)==r["bytes"],"Checksum or size changed")
            lines=raw.decode("utf-8").splitlines()
            check(any(re.search(r"\bum\s+lambda\s+Wavelength",s) for s in lines) and any(re.search(r"\bJy\s+S\s+Flux Density",s) for s in lines) and any(re.search(r"\bJy\s+e_S\s+Flux Density Error",s) for s in lines),"Unverified MRT units")
            data=[]
            for s in lines:
                if re.match(r"^\s*[+-]?(?:\d|\.\d)",s):
                    v=s.split()
                    if len(v)==4:
                        try:data.append([float(x) for x in v])
                        except ValueError:pass
            arr=np.array(data,float);check(arr.ndim==2 and arr.shape[1]==4 and len(arr)>100,"MRT numeric parse")
            w,f,e,R=arr.T
            check(np.isfinite(arr).all() and np.all(w>0) and np.all(np.diff(w)>0) and np.all(e>=0) and np.all(R>0),"Nonfinite/unsorted spectrum or invalid uncertainty")
            rawflux={};err={};coverage={};gap={}
            for b,(x,y) in curves.items():
                try:
                    # Identify band-weighted gaps exceeding five resolution
                    # elements. Do not silently bridge missing spectral regions.
                    gr=np.diff(w) > 5*np.maximum(w[:-1]/R[:-1],w[1:]/R[1:])
                    bad=0.;den=m.trap(y/x,x)
                    for lo,hi in zip(w[:-1][gr],w[1:][gr]):
                        l=max(lo,x[0]);h=min(hi,x[-1])
                        if h<=l:continue
                        u=np.r_[l,x[(x>l)&(x<h)],h];bad+=m.trap(np.interp(u,x,y)/u,u)
                    gap[b]=float(bad/den)
                    if gap[b]>.001:continue
                    ix,k,cv=lib.quadrature(w,x,y)
                    rawflux[b]=float(k@f[ix]);err[b]=float(np.sqrt(np.sum((k*e[ix])**2)));coverage[b]=float(cv)
                except ValueError:continue
            check(rawflux.get("F444W",0)>0,"No positive F444W")
            z.update(status="PARSED",n_wavelength=len(w),n_negative_samples=int((f<0).sum()),n_covered_bands=len(rawflux),wmin=float(w[0]),wmax=float(w[-1]))
            for b in curves:
                z[b]=rawflux.get(b,np.nan)/rawflux["F444W"]
                z[b+"_flux_jy"]=rawflux.get(b,np.nan)
                z[b+"_err_jy_independent_pixels"]=err.get(b,np.nan)
                z[b+"_coverage"]=coverage.get(b,np.nan)
                z[b+"_gap_fraction"]=gap.get(b,np.nan)
            rows.append(z.copy())
        except Exception as ex:z["reason"]=repr(ex)
        audit.append(z);print(p.name,z["status"],flush=True)
    pd.DataFrame(audit).to_csv(a.out/"empirical_synthetic_photometry.csv",index=False)
    return pd.DataFrame(rows)
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    s=json.loads((a.library/"summary.json").read_text())
    check(s["status"]=="LIBRARY_COMPLETE_WITH_AUDIT" and s["complete"]==157455,"Expected reviewed complete 02C")
    impact=json.loads((a.impact/"summary.json").read_text())
    check(impact["successful_spectra"]==1237 and impact["failed_spectra"]==0,"Expected reviewed throughput impact sample")
    prov=json.loads((a.library/"library_provenance.json").read_text())
    curves={}
    for b in lib.PIVOTS:
        p=a.cache/(b+"_v7.txt")
        check(lib.sha(p)==prov["curve_hashes"][b],"Curve hash differs "+b)
        import io
        lines=[x for x in p.read_text().splitlines() if re.match(r"^\s*[+-]?(?:\d|\.\d)",x)]
        w,t=np.loadtxt(io.StringIO("\n".join(lines)),delimiter="," if "," in lines[0] else None).T
        check(np.isfinite(w).all() and np.isfinite(t).all() and np.all(np.diff(w)>0) and np.all(w>0) and np.all(t>=0),"Invalid curve")
        curves[b]=w,t
    emp=empirical(a,curves)
    db=a.library/"synthetic_library.sqlite"
    con=sqlite3.connect(db.resolve().as_uri()+"?mode=ro",uri=True)
    con.execute("PRAGMA query_only=ON")
    theoretical=pd.read_sql_query('SELECT * FROM models WHERE status="COMPLETE" ORDER BY family,path',con);con.close()
    check(len(theoretical)==s["complete"],"DB row mismatch")
    bands=list(curves)
    cols=["family","path","teff_hint","quality_hint"]+bands
    for col in ("teff_hint","quality_hint"):
        if col not in emp:emp[col]=np.nan
    if emp.empty:emp=pd.DataFrame(columns=cols)
    grid=pd.concat([theoretical[cols],emp[cols]],ignore_index=True)
    # Signed empirical fluxes are retained in output; negative band means
    # cannot serve as physical injection fluxes, and are kept out of fit pool.
    x=grid[BANDS].to_numpy(float)
    use=np.isfinite(x).all(axis=1)&(x>=0).all(axis=1)&np.isclose(x[:,3],1.)
    grid=grid.loc[use].reset_index(drop=True);x=grid[BANDS].to_numpy(float)
    check(len(grid)>=len(theoretical),"Theoretical fit coverage unexpectedly incomplete")
    grid.insert(0,"template_id",np.arange(len(grid)))
    grid.to_csv(a.out/"template_registry.csv.gz",index=False,compression="gzip")
    phot=pd.read_csv(a.photometry/"candidate_signed_photometry_PRIVATE.csv")
    check(len(phot)==219 and phot.groupby("project").size().to_dict()=={"BD212":212,"Dave":7},"Wrong sample counts")
    check(set(phot.loc[phot.project=="Dave","candidate_id"].astype(int))==DAVE,"Wrong Dave IDs")
    check(not phot.duplicated(["project","candidate_id"]).any(),"Duplicate candidate")
    # 02B corrected error columns lack TUNIT; median ratio to original
    # nJy errors supports nJy interpretation. Provisional, not a new calibration.
    audit=pd.read_csv(a.photometry/"corrected_error_unit_audit.csv")
    check(set(audit["filter"])==set(BANDS) and (audit["n_comparable"]==219).all() and (audit["original_error_unit"]=="nJy").all(),"Missing corrected error audit")
    summary=[];familyrows=[];quantiles=[];bestrows=[]
    limit=float(chi2.ppf(.95,3))
    for proj,g in phot.groupby("project"):
        pdir=a.out/proj;pdir.mkdir()
        # Full membership retained in compressed per-project files. Store
        # profile chi-square and positive scale, not just top-ranked models.
        dest=pdir/"compatible_templates.csv.gz"
        import gzip
        with gzip.open(dest,"wt") as stream:
            stream.write("candidate_id,template_id,chi2,scale_njy\n")
            for j,r in enumerate(g.itertuples(index=False),1):
                cid=int(r.candidate_id)
                y=np.array([getattr(r,"f_"+b) for b in BANDS],float)
                e=np.array([getattr(r,"new_e_"+b) for b in BANDS],float)
                check(np.isfinite(y).all() and np.isfinite(e).all() and np.all(e>0) and y[-1]>0,"Invalid signed candidate photometry")
                # One positive amplitude fitted analytically, all signed bands.
                # The selection cutoff is a nominal absolute fit diagnostic,
                # not a confidence region or probability of being a BD.
                A=np.maximum(0.,(x@(y/e**2))/((x*x)@(1/e**2)))
                q=np.sum(((y[None,:]-A[:,None]*x)/e)**2,axis=1)
                good=(q<=limit)&(A>0)
                best=int(np.argmin(q));n=int(good.sum())
                v=grid.loc[good,["template_id"]].copy()
                v.insert(0,"candidate_id",cid);v["chi2"]=q[good];v["scale_njy"]=A[good]
                v.to_csv(stream,index=False,header=False)
                row=dict(project=proj,candidate_id=cid,f444w_njy=y[-1],n_compatible=n,n_families=int(grid.loc[good,"family"].nunique()),best_chi2=float(q[best]),best_family=grid.loc[best,"family"],best_template_id=int(grid.loc[best,"template_id"]),best_scale_njy=float(A[best]),status="COMPATIBLE_NOMINAL" if n else "NO_COMPATIBLE_TEMPLATE_NOMINAL")
                summary.append(row)
                for fam,ix in grid.groupby("family",sort=False).indices.items():
                    ok=ix[good[ix]];bi=ix[np.argmin(q[ix])]
                    familyrows.append(dict(project=proj,candidate_id=cid,family=fam,n_compatible=len(ok),n_available=len(ix),best_chi2=q[bi]))
                    bestrows.append(dict(project=proj,candidate_id=cid,family=fam,template_id=bi,path=grid.loc[bi,"path"],chi2=q[bi],scale_njy=A[bi],**{b:float(grid.loc[bi,b]) for b in bands}))
                    if not len(ok):continue
                    for b in bands:
                        vals=grid.loc[ok,b].to_numpy(float);vals=vals[np.isfinite(vals)&(vals>=0)]
                        if len(vals):quantiles.append(dict(project=proj,candidate_id=cid,family=fam,filter=b,n_valid=len(vals),minimum=vals.min(),p05=np.quantile(vals,.05),median=np.median(vals),p95=np.quantile(vals,.95),maximum=vals.max()))
                if j%10==0 or j==len(g):print(f"{proj} {j}/{len(g)} candidates",flush=True)
        pd.DataFrame([r for r in summary if r["project"]==proj]).to_csv(pdir/"candidate_summary.csv",index=False)
    pd.DataFrame(summary).to_csv(a.out/"candidate_summary.csv",index=False)
    pd.DataFrame(familyrows).to_csv(a.out/"candidate_family_counts.csv",index=False)
    pd.DataFrame(bestrows).to_csv(a.out/"best_per_family.csv",index=False)
    pd.DataFrame(quantiles).to_csv(a.out/"compatible_color_ranges.csv.gz",index=False,compression="gzip")
    ss=pd.DataFrame(summary)
    lib.js(a.out/"summary.json",dict(status="TEMPLATE_COMPATIBILITY_REVIEW",n_theoretical=len(theoretical),n_empirical_parsed=len(emp),n_empirical_in_fit=int(grid.family.eq("EMPIRICAL_BEILER2025").sum()),n_templates=len(grid),nominal_chi2_limit=limit,projects=ss.groupby("project").agg(n_candidates=("candidate_id","size"),n_with_compatible=("n_compatible",lambda x:int((x>0).sum()))).to_dict("index"),notes=["Four native bands only; extra dated F356W/F410M photometry not yet merged. Signed fluxes retained.","Corrected error units provisionally nJy from 02B audit; independent Gaussian errors, no covariance or model-error floor assumed. Cutoff nominal absolute fit diagnostic, not final classification.","Template counts are grid sampling counts, not population weights or posterior probabilities. Dave injection normalization to measured F444W is a later step; best-fit scale is not fixed F444W.","Empirical spectral errors reported assuming independent pixels, not used as exact likelihood covariance. Negative integrated fit-band flux excludes a spectrum from fit pool; signed spectral samples are not clipped.","Full memberships and registry remain on server; review ZIP contains compact diagnostics only."]))
    print((a.out/"summary.json").read_text(),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("library","impact","photometry","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--cache",type=Path,default=m.MODELS/"completeness_reference_v7")
    a=p.parse_args()
    if a.out.exists():p.error("Fresh output required")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        with zipfile.ZipFile(a.out/"review_completeness03.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and (f.suffix in {".csv",".json",".txt"} or f.name=="compatible_color_ranges.csv.gz"):z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        print("REVIEW_ZIP="+str(a.out/"review_completeness03.zip"),flush=True)
    raise SystemExit(rc)
