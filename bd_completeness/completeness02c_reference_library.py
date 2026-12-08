#!/usr/bin/env python3
"""02C: acquire versioned reference inputs, then build resumable broadband grid.
No image downloads, fitting, source injection or modification of input models.
Official detector-mean NIRCam v7 curves required for production. External
spectra are acquired and inventoried separately, not silently fitted.
"""
import argparse,csv,hashlib,io,json,os,re,sqlite3,sys,time,traceback,zipfile
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urljoin,urlparse
from collections import OrderedDict
import numpy as np
import pandas as pd
import requests
import completeness02b_model_readers as m

DOC="https://jwst-docs.stsci.edu/jwst-near-infrared-camera/nircam-instrumentation/nircam-filters"
ZEN="https://zenodo.org/api/records/14976898"
PIVOTS=dict(F070W=.705,F090W=.902,F115W=1.154,F140M=1.405,F150W=1.501,F182M=1.845,F200W=1.988,F210M=2.096,F212N=2.121,F250M=2.503,F277W=2.776,F300M=2.996,F335M=3.362,F356W=3.565,F360M=3.623,F410M=4.083,F430M=4.281,F444W=4.402,F460M=4.630,F480M=4.817)
VERSION="02C_v2"
LIMIT=250*1024**2
def say(x):print(x,flush=True)
def need(v,msg):
    if not v:raise ValueError(msg)
def js(p,o):p.write_text(json.dumps(o,indent=2,default=str)+"\n")
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for x in iter(lambda:f.read(1024**2),b""):h.update(x)
    return h.hexdigest()
def fetch(url,p,limit=LIMIT,checksum=None):
    if p.is_file():
        if checksum:
            alg,want=checksum.split(":",1)
            h=hashlib.new(alg)
            with p.open("rb") as f:
                for b in iter(lambda:f.read(1024**2),b""):h.update(b)
            need(h.hexdigest()==want,"Existing file checksum mismatch: "+str(p))
        return p
    tmp=p.with_name(p.name+".part")
    h=hashlib.new(checksum.split(":",1)[0]) if checksum else None
    with requests.get(url,stream=True,timeout=(20,90),headers={"User-Agent":"BD-completeness-research/1.0"}) as r:
        r.raise_for_status()
        n=0
        with tmp.open("wb") as f:
            for b in r.iter_content(1024**2):
                n+=len(b);need(n<=limit,"Download exceeds size cap")
                f.write(b)
                if h:h.update(b)
        if checksum:need(h.hexdigest()==checksum.split(":",1)[1],"Download checksum mismatch")
    tmp.replace(p);return p
class Links(HTMLParser):
    def __init__(self):super().__init__();self.links=[];self.current=None;self.recent="";self.skip=0
    def handle_starttag(self,tag,attrs):
        if tag in ("script","style"):self.skip+=1
        if tag=="a" and not self.skip:
            a=dict(attrs)
            self.current=[a.get("href",""),"",self.recent[-600:],a.get("title","")]
    def handle_data(self,d):
        if self.skip:return
        if self.current is not None:self.current[1]+=d
        self.recent=(self.recent+" "+d)[-1000:]
    def handle_endtag(self,tag):
        if tag in ("script","style"):self.skip=max(0,self.skip-1)
        if tag=="a" and self.current is not None:self.links.append(self.current);self.current=None
def discover_zip_links(html,base):
    parser=Links();parser.feed(html)
    candidates=[];audit=[]
    for href,label,context,title in parser.links:
        if not href:continue
        url=urljoin(base,href)
        host=urlparse(url).hostname or ""
        if urlparse(url).scheme!="https" or not (host=="stsci.edu" or host.endswith(".stsci.edu")):continue
        hay=(href+" "+label+" "+title).lower()
        ctx=" ".join(context.lower().split())
        iszip=bool(re.search(r"(?<![a-z])zip(?![a-z])",hay)) and not re.search(r"tar\.gz|\.tgz",hay)
        if not iszip:continue
        named=bool(re.search(r"(?:v(?:er(?:sion)?)?[ _.-]*7(?:[_.-]0)?\b|2025)",hay) and re.search(r"nircam|throughput|filter",hay))
        contextual=bool(re.search(r"download all jwst\s*\+\s*nircam throughput curves.{0,100}version\s*7\.0",ctx))
        audit.append(dict(url=url,label=label,context=context,title=title,accepted=named or contextual))
        if named or contextual:candidates.append(url)
    return list(dict.fromkeys(candidates)),audit
def official_zip(cache,manual):
    if manual:
        need(manual.is_file(),"Supplied STScI archive not found")
        return manual,{"source":DOC,"archive_path":str(manual),"origin":"USER_SUPPLIED_STSCI_V7_ARCHIVE"}
    target=cache/"NIRCam_STScI_v7.zip"
    provenance=cache/"nircam_download.json"
    if target.is_file() and provenance.is_file():
        p=json.loads(provenance.read_text());need(sha(target)==p["sha256"],"Cached archive changed");return target,p
    r=requests.get(DOC,timeout=(20,60));r.raise_for_status()
    candidates,audit=discover_zip_links(r.text,r.url)
    js(cache/"nircam_link_discovery.json",{"page":DOC,"http_url":r.url,"candidate_archive_urls":candidates,"zip_links":audit,"html_bytes":len(r.content)})
    need(len(candidates)==1,"Could not uniquely discover official v7 ZIP; supply --reference-zip from official JDox page")
    url=candidates[0];fetch(url,target)
    need(zipfile.is_zipfile(target),"Retrieved official link is not a ZIP archive")
    p={"source":DOC,"download_url":url,"sha256":sha(target),"origin":"STSCI_JDOX_V7_LINK"}
    js(provenance,p);return target,p
def official_curves(path,cache):
    curves={};rows=[]
    with zipfile.ZipFile(path) as z:
        js(cache/"official_archive_members.json",{"members":[n for n in z.namelist()]})
        for band,pivot in PIVOTS.items():
            names=[]
            for n in z.namelist():
                f=Path(n).name.lower()
                if not f.endswith((".txt",".dat",".ascii",".csv")):continue
                if not re.search(r"(?<![a-z0-9])"+band.lower()+r"(?![a-z0-9])",f):continue
                if not re.search(r"mean|average|avg",n.lower()):continue
                if re.search(r"coron|grism|nrc[ab][1-5]|nrc[ab]long|(?:module|mod)[_-]?[ab](?![a-z])",n.lower()):continue
                names.append(n)
            if len(names)!=1:
                rows.append(dict(filter=band,status="AMBIGUOUS_OR_MISSING",members=json.dumps(names)));continue
            n=names[0]
            try:
                need(z.getinfo(n).file_size<5*1024**2,"Oversize curve")
                raw=z.read(n);t=raw.decode("utf-8-sig")
                # STScI ASCII table: wavelength in microns, dimensionless
                # photon throughput. Verify units from file text and v7 table.
                lines=t.splitlines()
                head=" ".join(x for x in lines[:8] if not re.match(r"^\s*[+-]?(?:\d|\.\d)",x))
                need(re.search(r"micron|micromet|um|µm",head,re.I),"Official curve wavelength unit not explicit")
                numeric=[x for x in lines if re.match(r"^\s*[+-]?(?:\d|\.\d)",x)]
                a=np.loadtxt(io.StringIO("\n".join(numeric)),delimiter="," if "," in numeric[0] else None)
                need(a.ndim==2 and a.shape[1]==2 and len(a)>20,"Unexpected curve table")
                w,r=a.T
                need(np.isfinite(a).all() and np.all(w>0) and np.all(np.diff(w)>0) and np.min(r)>=0 and 0<np.max(r)<=1.01,"Bad curve")
                pv=np.sqrt(m.trap(w*r,w)/m.trap(r/w,w))
                need(abs(pv-pivot)<.002,"Pivot differs from STScI v7 table")
                curves[band]=(w,r);rows.append(dict(filter=band,status="V7_NUMERIC_PASS",member=n,pivot_um=pv,table_pivot_um=pivot,sha256=hashlib.sha256(raw).hexdigest()))
                (cache/(band+"_v7.txt")).write_bytes(raw)
            except Exception as e:rows.append(dict(filter=band,status="BLOCKED",member=n,reason=repr(e)))
    return curves,rows
def empirical(cache):
    # DOI linked by the 2025 published erratum. Inspect publisher metadata;
    # only download named data files under a bounded total size.
    out=cache/"beiler2025_erratum";out.mkdir(exist_ok=True)
    record=requests.get(ZEN,timeout=(20,60));record.raise_for_status();j=record.json()
    need(str(j.get("id"))=="14976898","Zenodo record identity mismatch")
    js(out/"record.json",j)
    files=j.get("files",[]);rows=[];total=0
    for f in files:
        name=f["key"];size=int(f["size"]);ck=f.get("checksum","")
        need(Path(name).name==name and bool(name),"Unsafe filename")
        url=f.get("links",{}).get("self") or f.get("links",{}).get("download")
        if url and urlparse(url).hostname=="zenodo.org" and ck and size>0 and total+size<=LIMIT and name.lower().endswith((".zip",".tar.gz",".tgz",".fits",".ecsv",".csv",".txt",".dat",".mrt")):
            try:
                p=fetch(url,out/name,limit=size,checksum=ck);need(p.stat().st_size==size,"Size mismatch");total+=size
                members=[]
                if zipfile.is_zipfile(p):
                    with zipfile.ZipFile(p) as z:members=z.namelist()
                row=dict(filename=name,bytes=size,checksum=ck,status="DOWNLOADED_CHECKSUM_OK",archive_members=members)
                if name.lower().endswith(".mrt"):
                    row["header_preview"]=p.read_text(errors="replace").splitlines()[:25]
                rows.append(row)
            except Exception as e:rows.append(dict(filename=name,bytes=size,status="FAILED",reason=repr(e)))
        else:rows.append(dict(filename=name,bytes=size,status="NOT_DOWNLOADED"))
    js(cache/"empirical_inventory.json",{"doi":"10.5281/zenodo.14976898","title":j.get("metadata",{}).get("title"),"files":rows,"notes":"Not yet verified as complete usable per-object spectra; no spectra extracted or fitted."})
    return len(rows),total,sum(x["status"]=="DOWNLOADED_CHECKSUM_OK" and x["filename"].lower().endswith(".mrt") for x in rows)
def quadrature(w,fw,fr):
    # Reproduce 02B trapezoid of the union grid as sparse linear weights
    # on original spectrum knots. No interpolation outside coverage.
    grid=np.unique(np.r_[fw,w[(w>fw[0])&(w<fw[-1])],[v for v in (w[0],w[-1]) if fw[0]<v<fw[-1]]])
    tr=np.interp(grid,fw,fr);den=m.trap(tr/grid,grid)
    inside=(grid>=w[0])&(grid<=w[-1]);z=grid[inside];rr=tr[inside]
    need(len(z)>1,"No overlap")
    mass=m.trap(rr/z,z);need(mass/den>=.999,"Throughput coverage below .999")
    q=np.zeros(len(z));d=np.diff(z)/2;q[:-1]+=d;q[1:]+=d;q*=rr/z/mass
    ix=np.clip(np.searchsorted(w,z,side="right")-1,0,len(w)-2)
    a=(z-w[ix])/(w[ix+1]-w[ix])
    v=np.bincount(ix,weights=q*(1-a),minlength=len(w))+np.bincount(ix+1,weights=q*a,minlength=len(w))
    j=np.flatnonzero(v)
    return j,v[j],mass/den
def weights(w,curves,cache):
    key=hashlib.sha256(np.ascontiguousarray(w,dtype=np.float64).tobytes()).hexdigest()
    if key not in cache:
        q={}
        for b,(fw,fr) in curves.items():
            try:q[b]=quadrature(w,fw,fr)
            except ValueError:q[b]=None
        cache[key]=q
        if len(cache)>12:cache.popitem(last=False)
    else:cache.move_to_end(key)
    return cache[key]
def selftest():
    w=np.geomspace(.5,6,10001);f=3+np.sin(w*7)
    x=np.linspace(3,5,201);r=np.sin(np.pi*(x-3)/2)**2
    ix,q,cv=quadrature(w,x,r);expected,cc=m.synthetic(w,f,x,r)
    need(np.isclose(q@f[ix],expected,rtol=1e-13) and np.isclose(cv,cc),"Sparse quadrature differs from 02B")
    need(np.isclose(q.sum(),1.,rtol=1e-13),"Flat Fnu test")
    html='<p>Download all JWST + NIRCam throughput curves (version 7.0: Jan 2025): <a href="/files/123/opaque">tar.gz</a> <a href="/files/456/opaque">zip</a></p>'
    urls,_=discover_zip_links(html,DOC)
    need(urls==["https://jwst-docs.stsci.edu/files/456/opaque"],"Contextual link selection failed")
    say("02C sparse quadrature and contextual link self-tests passed")
def build(a,curves,curve_audit):
    db=a.out/"synthetic_library.sqlite"
    pool=list(m.model_pool(a.models))
    counts={f:len(ps) for f,_,ps in pool}
    need(sum(counts.values())>0,"No local models found")
    provenance={"version":VERSION,"code_sha256":sha(Path(__file__)),"reader_sha256":sha(Path(m.__file__)),"curve_hashes":{x["filter"]:x["sha256"] for x in curve_audit if x["status"]=="V7_NUMERIC_PASS"},"pool_counts":counts,"models_root":str(a.models.resolve())}
    prov=a.out/"library_provenance.json"
    if prov.exists():need(json.loads(prov.read_text())==provenance,"Resume provenance differs")
    else:js(prov,provenance)
    names=sorted(curves)
    sqlcols=",".join('"'+b+'" REAL' for b in names)
    con=sqlite3.connect(db)
    con.execute("CREATE TABLE IF NOT EXISTS models(family TEXT,path TEXT,size INTEGER,mtime_ns INTEGER,status TEXT,reason TEXT,teff_hint REAL,quality_hint TEXT,f444w_jy REAL,"+sqlcols+",PRIMARY KEY(family,path))")
    done={(f,p):(size,mt,status) for f,p,size,mt,status in con.execute("SELECT family,path,size,mtime_ns,status FROM models")}
    qmarks=",".join("?" for _ in range(9+len(names)))
    cache=OrderedDict()
    attempted=0
    for family,folder,paths in pool:
        say(f"{family}: {len(paths)} files")
        for p in paths:
            rel=str(p.relative_to(a.models));st=p.stat();key=(family,rel)
            if key in done:
                need(done[key][:2]==(st.st_size,st.st_mtime_ns),"Previously processed model changed: "+rel)
                continue
            t=re.search(r"(?:teff[_-]?|(?:^|_)t)(\d+(?:\.\d+)?)",p.name,re.I)
            temp=float(t.group(1)) if t else None
            qual=re.search(r"_(gold|silver|bronze|inconclusive)\.",p.name,re.I)
            status="FAILED";reason="";v444=None;vals={b:None for b in names}
            try:
                _,arr=m.inspect_spectrum(p,family);need(arr is not None,"Unrecognized model schema")
                w,f=m.as_fnu(*arr)
                need(len(w)>10 and np.isfinite(w).all() and np.isfinite(f).all() and np.all(w>0) and np.all(np.diff(w)>0) and np.all(f>=0) and np.any(f>0),"Invalid spectral arrays")
                q=weights(w,curves,cache);raw={}
                for b,v in q.items():
                    if v is not None:
                        ix,k,cv=v;val=float(k@f[ix])
                        if np.isfinite(val) and val>=0:raw[b]=val
                v444=raw.get("F444W")
                need(v444 is not None and v444>0,"No positive F444W reference")
                for b,v in raw.items():vals[b]=v/v444
                status="COMPLETE" if len(raw)==len(names) else "PARTIAL_BAND_COVERAGE"
                if status!="COMPLETE":reason=";".join(b for b in names if b not in raw)
            except Exception as e:reason=repr(e)
            con.execute("INSERT INTO models VALUES("+qmarks+")",(family,rel,st.st_size,st.st_mtime_ns,status,reason,temp,qual.group(1).lower() if qual else "",v444,*[vals[b] for b in names]))
            attempted+=1
            if attempted%250==0:
                con.commit();say(f"New models attempted: {attempted}")
            if a.max_new and attempted>=a.max_new:break
        con.commit()
        if a.max_new and attempted>=a.max_new:break
    counts_df=pd.read_sql_query("SELECT family,status,COUNT(*) AS n FROM models GROUP BY family,status",con)
    counts_df.to_csv(a.out/"library_counts.csv",index=False)
    # Full library remains on server. Review only small reproducible samples
    # and quantile summaries; the grid is not a population weighting.
    d=pd.read_sql_query("SELECT * FROM models WHERE status IN ('COMPLETE','PARTIAL_BAND_COVERAGE')",con)
    stats=[]
    for fam,g in d.groupby("family"):
        for b in names:
            x=g[b].dropna()
            if len(x):stats.append(dict(family=fam,filter=b,n=len(x),minimum=x.min(),p05=x.quantile(.05),median=x.median(),p95=x.quantile(.95),maximum=x.max()))
    pd.DataFrame(stats).to_csv(a.out/"library_color_quantiles.csv",index=False)
    if len(d):
        d.groupby("family",group_keys=False).head(12).to_csv(a.out/"library_sample.csv",index=False)
    pd.read_sql_query("SELECT family,path,status,reason FROM models WHERE status!='COMPLETE' LIMIT 1000",con).to_csv(a.out/"library_failure_examples.csv",index=False)
    n=int(con.execute("SELECT COUNT(*) FROM models").fetchone()[0]);con.close()
    return dict(planned=sum(counts.values()),attempted=n,valid=len(d),complete=int(d.status.eq("COMPLETE").sum()),db=str(db),status="LIBRARY_COMPLETE_WITH_AUDIT" if n==sum(counts.values()) else "LIBRARY_PARTIAL")
def main(a):
    a.out.mkdir(parents=True,exist_ok=True)
    a.cache.mkdir(parents=True,exist_ok=True)
    prior=json.loads((a.previous/"summary.json").read_text())
    need(prior["model_samples"]==60 and prior["sample_status"]=={"EXPLICIT_UNITS_READ":60} and prior["synthetic_rows"]==3600,"Not reviewed 02B")
    # Recheck prior official-independent local curve hashes and compare with v7.
    old=pd.read_csv(a.previous/"throughput_validation.csv")
    need(len(old)==60 and old.sha256.notna().all(),"Missing 02B curve provenance")
    for row in old.itertuples(index=False):need(sha(Path(row.path))==row.sha256,"Local curve changed since 02B")
    result={"stage":"02C","status":"HOLD_FOR_REFERENCE","gate":"HOLD_FOR_REVIEW"}
    try:
        z,p=official_zip(a.cache,a.reference_zip)
        need(zipfile.is_zipfile(z),"Invalid reference ZIP")
        p["sha256"]=sha(z);js(a.out/"official_archive_provenance.json",p)
        curves,audit=official_curves(z,a.cache)
        pd.DataFrame(audit).to_csv(a.out/"official_curve_audit.csv",index=False)
        comparison=[]
        for b,(w,r) in curves.items():
            row=old[(old["filter"]==b)&(old.variant=="modAB_mean")].iloc[0]
            (x,y),_=m.filter_curve(Path(row.path),b,"modAB_mean")
            grid=np.unique(np.r_[w,x]);r1=np.interp(grid,w,r,left=0,right=0);r2=np.interp(grid,x,y,left=0,right=0)
            a1=r1/m.trap(r1/grid,grid);a2=r2/m.trap(r2/grid,grid)
            comparison.append(dict(filter=b,old_pivot_um=row.pivot_um,official_pivot_um=np.sqrt(m.trap(w*r,w)/m.trap(r/w,w)),normalized_response_L1=m.trap(abs(a1-a2)/grid,grid)))
        pd.DataFrame(comparison).to_csv(a.out/"local_vs_v7_curves.csv",index=False)
        result["official_filters_valid"]=len(curves)
    except Exception as e:
        curves={};audit=[];result["reference_error"]=repr(e);say("Reference: "+repr(e))
    if not a.skip_empirical:
        try:
            n,bytes_,nspec=empirical(a.cache);result.update(empirical_files_listed=n,empirical_bytes_downloaded_or_cached=bytes_,empirical_spectra_downloaded=nspec)
        except Exception as e:result["empirical_error"]=repr(e);say("Empirical: "+repr(e))
    for f in ("nircam_link_discovery.json","official_archive_members.json","empirical_inventory.json"):
        p=a.cache/f
        if p.is_file():(a.out/f).write_bytes(p.read_bytes())
    js(a.out/"summary.json",result)
    if len(curves)==len(PIVOTS):
        result["status"]="REFERENCE_READY"
        if a.build:
            result.update(build(a,curves,audit))
    result["notes"]=["Official v7 archive or individual curve identification may require manual provision. No automatic fallback to older curves.","All spectral files retained in separate groups; duplicate or non-BD physical parameter points not counted as distinct populations. SAND rest not promoted to recommended.","No SED fit or candidate-compatible template selection, no new morphology selection.","Empirical record acquisition is not validation of usable spectra; wavelength, flux and classification review required.","Full library SQLite stays on server; ZIP contains only review tables and logs."]
    js(a.out/"summary.json",result);say(json.dumps(result,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--previous",type=Path);p.add_argument("--out",type=Path);p.add_argument("--models",type=Path,default=m.MODELS);p.add_argument("--cache",type=Path,default=m.MODELS/"completeness_reference_v7");p.add_argument("--reference-zip",type=Path);p.add_argument("--build",action="store_true");p.add_argument("--skip-empirical",action="store_true");p.add_argument("--max-new",type=int,default=0);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:selftest()
    else:
        if not a.previous or not a.out or a.max_new<0:p.error("Need previous, out, nonnegative max-new")
        rc=0
        try:selftest();main(a)
        except Exception:
            traceback.print_exc();rc=1;a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
        finally:
            sys.stdout.flush();sys.stderr.flush()
            with zipfile.ZipFile(a.out/"review_completeness02c.zip","w",zipfile.ZIP_DEFLATED) as z:
                for f in sorted(a.out.iterdir()):
                    if f.is_file() and f.suffix in {".csv",".json",".txt",".png"}:z.write(f,f.name)
                log=Path(str(a.out)+".log")
                if log.is_file():z.write(log,"run.log")
            say("REVIEW_ZIP="+str(a.out/"review_completeness02c.zip"))
        raise SystemExit(rc)
