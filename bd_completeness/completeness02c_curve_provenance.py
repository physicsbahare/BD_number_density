#!/usr/bin/env python3
"""Check cached 02C curve provenance against individual current JDox table links.
No model recalculation or change to existing files. Numerical equality tests
are stronger than archive names or pivot checks; a version label is not inferred.
"""
import argparse, hashlib, json, re, sys, traceback, zipfile
from pathlib import Path
from urllib.parse import urljoin,urlparse
import numpy as np
import pandas as pd
import requests
import completeness02c_reference_library as lib

def sha(b):return hashlib.sha256(b).hexdigest()
def curve(raw):
    import io
    lines=raw.decode("utf-8-sig").splitlines()
    numeric=[x for x in lines if re.match(r"^\s*[+-]?(?:\d|\.\d)",x)]
    a=np.loadtxt(io.StringIO("\n".join(numeric)),delimiter="," if "," in numeric[0] else None)
    lib.need(a.ndim==2 and a.shape[1]==2 and np.isfinite(a).all(),"Invalid table")
    w,t=a.T
    lib.need(np.all(w>0) and np.all(np.diff(w)>0) and np.min(t)>=0 and np.max(t)>0,"Invalid response")
    return w,t
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    previous=a.previous
    s=json.loads((previous/"summary.json").read_text())
    lib.need(s["attempted"]==157456 and s["complete"]==157455,"Wrong 02C report")
    old=pd.read_csv(previous/"official_curve_audit.csv").set_index("filter")
    cache=a.cache
    archive=cache/"NIRCam_STScI_v7.zip"
    p=json.loads((previous/"official_archive_provenance.json").read_text())
    lib.need(lib.sha(archive)==p["sha256"],"Archive fingerprint changed")
    r=requests.get(lib.DOC,timeout=(20,60));r.raise_for_status()
    parser=lib.Links();parser.feed(r.text)
    links=[]
    for href,label,context,title in parser.links:
        if not href:continue
        url=urljoin(r.url,href);host=urlparse(url).hostname or ""
        if urlparse(url).scheme!="https" or not (host=="stsci.edu" or host.endswith(".stsci.edu")):continue
        links.append(dict(url=url,label=" ".join(label.split()),title=title,context=context))
    (a.out/"page_links.json").write_text(json.dumps(links,indent=2))
    rows=[]
    with zipfile.ZipFile(archive) as z:
        for b in lib.PIVOTS:
            o=old.loc[b];raw=z.read(o.member)
            lib.need(sha(raw)==o.sha256,"Old curve hash mismatch "+b)
            w,t=curve(raw)
            candidates=list(dict.fromkeys(x["url"] for x in links if x["label"].strip()==b or
              (re.search(r"(?<![A-Za-z0-9])"+b+r"(?![A-Za-z0-9])",x["url"],re.I) and re.search(r"mean.*throughput|throughput.*mean",x["url"],re.I))))
            row=dict(filter=b,candidates=json.dumps(candidates),old_sha256=sha(raw),status="UNRESOLVED")
            try:
                lib.need(len(candidates)==1,"Individual curve link missing or ambiguous")
                rr=requests.get(candidates[0],timeout=(20,60));rr.raise_for_status()
                lib.need(len(rr.content)<5*1024**2,"Oversize table")
                x,y=curve(rr.content)
                (a.out/(b+"_table.txt")).write_bytes(rr.content)
                grid=np.unique(np.r_[w,x]);v=np.interp(grid,w,t,left=0,right=0);q=np.interp(grid,x,y,left=0,right=0)
                v/=lib.m.trap(v/grid,grid);q/=lib.m.trap(q/grid,grid)
                l1=lib.m.trap(abs(v-q)/grid,grid)
                same_grid=np.array_equal(w,x)
                same_values=same_grid and np.array_equal(t,y)
                row.update(status="IDENTICAL_NUMERIC" if same_values else "NORMALIZED_EQUIVALENT" if l1<=1e-12 else "DIFFERENT_RESPONSE",url=candidates[0],final_url=rr.url,new_sha256=sha(rr.content),same_grid=same_grid,normalized_L1=l1,pivot_um=float(np.sqrt(lib.m.trap(x*y,x)/lib.m.trap(y/x,x))))
            except Exception as exc:row.update(reason=repr(exc))
            rows.append(row);print(b,row["status"],flush=True)
            pd.DataFrame(rows).to_csv(a.out/"curve_comparison.csv",index=False)
    ok=sum(x["status"] in {"IDENTICAL_NUMERIC","NORMALIZED_EQUIVALENT"} for x in rows)
    lib.js(a.out/"summary.json",dict(status="TABLE_RESPONSES_EQUIVALENT" if ok==20 else "REVIEW_REQUIRED",equivalent_filters=ok,total=20,archive_url=p["download_url"],table_source=lib.DOC,notes=["Archive name is v5 but current JDox labels the download v7. This compares actual numerical response shapes with individual current table downloads, not an independent release certificate.","No synthetic library changes. Normalization cancels in photon-weighted Fnu ratios."]))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--previous",type=Path,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--cache",type=Path,default=lib.m.MODELS/"completeness_reference_v7")
    a=p.parse_args()
    if a.out.exists():p.error("Fresh output required")
    rc=0
    try:main(a)
    except Exception:
        rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
    finally:
        sys.stdout.flush();sys.stderr.flush()
        with zipfile.ZipFile(a.out/"review_curve_provenance.zip","w",zipfile.ZIP_DEFLATED) as z:
            for f in sorted(a.out.iterdir()):
                if f.is_file() and f.suffix in {".csv",".json",".txt"}:z.write(f,f.name)
            log=Path(str(a.out)+".log")
            if log.is_file():z.write(log,"run.log")
        print("REVIEW_ZIP="+str(a.out/"review_curve_provenance.zip"),flush=True)
    raise SystemExit(rc)
