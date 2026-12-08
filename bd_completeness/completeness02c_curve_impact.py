#!/usr/bin/env python3
"""Test numerical impact of individual JDox table curves on completed 02C library.
Read-only DB; deterministic stratified sample, includes extreme colors. No downloads.
"""
import argparse,hashlib,io,json,re,sqlite3,sys,traceback,zipfile
from collections import OrderedDict
from pathlib import Path
import numpy as np
import pandas as pd
import completeness02c_reference_library as lib
import completeness02b_model_readers as m

def parse(raw,b):
    lines=raw.decode("utf-8-sig").splitlines()
    numeric=[s for s in lines if re.match(r"^\s*[+-]?(?:\d|\.\d)",s)]
    x=np.loadtxt(io.StringIO("\n".join(numeric)),delimiter="," if "," in numeric[0] else None)
    lib.need(x.ndim==2 and x.shape[1]==2 and len(x)>20 and np.isfinite(x).all(),"Bad curve "+b)
    w,t=x.T
    lib.need(np.all(w>0) and np.all(np.diff(w)>0) and np.min(t)>=0 and 0<np.max(t)<=1.01,"Bad throughput "+b)
    pv=np.sqrt(m.trap(w*t,w)/m.trap(t/w,w))
    lib.need(abs(pv-lib.PIVOTS[b])<.002,"Bad pivot "+b)
    return w,t
def hashbytes(x):return hashlib.sha256(x).hexdigest()
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    lib.selftest()
    s=json.loads((a.library/"summary.json").read_text())
    lib.need(s["status"]=="LIBRARY_COMPLETE_WITH_AUDIT" and s["complete"]==157455,"Expected completed reviewed library")
    p=json.loads((a.library/"library_provenance.json").read_text())
    lib.need(lib.sha(Path(m.__file__))==p["reader_sha256"],"Reader changed")
    modelroot=Path(p["models_root"])
    qc=pd.read_csv(a.qc/"curve_comparison.csv").set_index("filter")
    lib.need(set(qc.index)==set(lib.PIVOTS) and qc.index.is_unique,"Missing curve comparisons")
    old={};new={}
    for b in lib.PIVOTS:
        x=(a.cache/(b+"_v7.txt")).read_bytes()
        y=(a.qc/(b+"_table.txt")).read_bytes()
        lib.need(hashbytes(x)==p["curve_hashes"][b]==qc.loc[b,"old_sha256"],"Old curve hash mismatch "+b)
        lib.need(hashbytes(y)==qc.loc[b,"new_sha256"],"Table curve hash mismatch "+b)
        old[b]=parse(x,b);new[b]=parse(y,b)
    db=a.library/"synthetic_library.sqlite"
    con=sqlite3.connect(db.resolve().as_uri()+"?mode=ro",uri=True)
    con.execute("PRAGMA query_only=ON")
    bands=list(lib.PIVOTS)
    d=pd.read_sql_query('SELECT * FROM models WHERE status="COMPLETE" ORDER BY family,path',con);con.close()
    lib.need(len(d)==s["complete"],"DB count mismatch")
    selected=[]
    # Per-family random sample and extrema/quantiles of all colors, including
    # blue dropout extremes. No physical population weights inferred.
    for family,g in d.groupby("family"):
        idx=set(g.sample(n=min(a.per_family,len(g)),random_state=4211).index)
        for b in bands:
            if b=="F444W":continue
            t=g[b].dropna().sort_values(kind="stable")
            for q in (0,.01,.1,.5,.9,.99,1):
                if len(t):idx.add(t.index[int(round(q*(len(t)-1)))])
        selected.extend(sorted(idx))
    sample=d.loc[selected].copy()
    sample[["family","path","teff_hint","quality_hint"]].to_csv(a.out/"sample_plan.csv",index=False)
    print("Selected spectra:",len(sample),flush=True)
    oldcache=OrderedDict();newcache=OrderedDict();rows=[];errors=[]
    for i,(_,r) in enumerate(sample.iterrows(),1):
        try:
            fpath=modelroot/r.path;st=fpath.stat()
            lib.need((st.st_size,st.st_mtime_ns)==(int(r["size"]),int(r.mtime_ns)),"Model changed")
            _,arr=m.inspect_spectrum(fpath,r.family);lib.need(arr is not None,"Unreadable spectrum")
            w,f=m.as_fnu(*arr)
            lib.need(np.isfinite(w).all() and np.isfinite(f).all() and np.all(w>0) and np.all(np.diff(w)>0) and np.all(f>=0),"Invalid arrays")
            def calc(curves,cache):
                q=lib.weights(w,curves,cache);raw={}
                for b in bands:
                    lib.need(q[b] is not None,"Incomplete coverage "+b)
                    j,k,_=q[b];raw[b]=float(k@f[j])
                lib.need(raw["F444W"]>0 and all(np.isfinite(v) and v>=0 for v in raw.values()),"Invalid synthetic flux")
                return raw
            x=calc(old,oldcache);y=calc(new,newcache)
            batch=[]
            for b in bands:
                z=x[b]/x["F444W"];v=y[b]/y["F444W"];stored=float(r[b])
                lib.need(np.isclose(z,stored,rtol=1e-10,atol=1e-30),"DB reproduction failed "+b)
                # Absolute ratio difference useful for near-zero blue flux;
                # magnitude difference only for strictly positive ratios.
                dm=-2.5*np.log10(v/z) if z>0 and v>0 else np.nan
                df=100*(y[b]/x[b]-1) if x[b]>0 else np.nan
                batch.append(dict(family=r.family,path=r.path,filter=b,old_ratio=z,new_ratio=v,delta_ratio=v-z,delta_color_mag=dm,delta_band_flux_percent=df))
            rows.extend(batch)
        except Exception as e:errors.append(dict(family=r.family,path=r.path,reason=repr(e)))
        if i%50==0:print(f"Compared {i}/{len(sample)}; failures {len(errors)}",flush=True)
    t=pd.DataFrame(rows)
    t.to_csv(a.out/"sample_color_differences.csv.gz",index=False,compression="gzip")
    pd.DataFrame(errors,columns=["family","path","reason"]).to_csv(a.out/"sample_errors.csv",index=False)
    stats=[]
    if len(t):
        for (fam,b),g in t.groupby(["family","filter"]):
            z=g.delta_color_mag.abs().dropna();v=g.delta_ratio.abs()
            stats.append(dict(family=fam,filter=b,n=len(g),n_valid_mag=len(z),median_abs_color_mag=z.median(),p95_abs_color_mag=z.quantile(.95),max_abs_color_mag=z.max(),max_abs_ratio_delta=v.max(),max_abs_band_flux_percent=g.delta_band_flux_percent.abs().max()))
        for b,g in t.groupby("filter"):
            z=g.delta_color_mag.abs().dropna();v=g.delta_ratio.abs()
            stats.append(dict(family="ALL_SAMPLED",filter=b,n=len(g),n_valid_mag=len(z),median_abs_color_mag=z.median(),p95_abs_color_mag=z.quantile(.95),max_abs_color_mag=z.max(),max_abs_ratio_delta=v.max(),max_abs_band_flux_percent=g.delta_band_flux_percent.abs().max()))
    pd.DataFrame(stats).to_csv(a.out/"impact_by_family_filter.csv",index=False)
    lib.js(a.out/"summary.json",dict(status="SAMPLE_IMPACT_REVIEW",planned_spectra=len(sample),successful_spectra=len(sample)-len(errors),failed_spectra=len(errors),n_families=int(sample.family.nunique()),n_band_rows=len(t),max_abs_color_mag=float(t.delta_color_mag.abs().max()) if len(t) else None,notes=["Random sample plus color quantiles per family, not exhaustive bounds or population weights.","Old flux ratios must reproduce stored database. New curve hashes must match reviewed QC. No changes to original library.","Magnitude difference is relative to F444W normalization; absolute delta ratio also reported for nearly dark bands. No automatic acceptance threshold."]))
    print((a.out/"summary.json").read_text(),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--library",type=Path,required=True);p.add_argument("--qc",type=Path,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--cache",type=Path,default=m.MODELS/"completeness_reference_v7");p.add_argument("--per-family",type=int,default=50)
    a=p.parse_args()
    if a.out.exists() or a.per_family<1:p.error("New output and positive sample size required")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        with zipfile.ZipFile(a.out/"review_curve_impact.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and (f.suffix in {".csv",".txt",".json"} or f.name.endswith(".csv.gz")):z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        print("REVIEW_ZIP="+str(a.out/"review_curve_impact.zip"),flush=True)
    raise SystemExit(rc)
