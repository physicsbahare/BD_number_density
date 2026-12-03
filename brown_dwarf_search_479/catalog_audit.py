"""Read-only 479 full-catalog audit. Hypotheses are diagnostics, not selection adoption."""
import argparse
import csv
import hashlib
import json
import os
import re
import warnings
from pathlib import Path
import numpy as np

BANDS=("F115W","F150W","F277W","F444W")
APERS=(.32,.48,.70,1.,1.40)

def stats(a):
    a=np.asarray(a,float); a=a[np.isfinite(a)]
    return {"n":len(a),"p16_p50_p84":np.percentile(a,[16,50,84]).tolist() if len(a) else []}

def rules(f,e,m,q):
    pos=np.isfinite(f[:,[0,2,3]]).all(1)&(f[:,[0,2,3]]>0).all(1)
    validmag=np.isfinite(m[:,[0,2,3]]).all(1)&(m[:,[0,2,3]]!=99).all(1)
    with np.errstate(divide="ignore",invalid="ignore"):
        sn=f/e
    color=pos&validmag&(m[:,0]-m[:,2]+1<m[:,2]-m[:,3])&(m[:,2]-m[:,3]>.9)
    gooderr=np.isfinite(e)&(e>0)
    det=gooderr[:,0]&gooderr[:,3]&(sn[:,0]>=2)&(sn[:,3]>5)
    quality={"use_phot_only":q,"no_quality_flag_diagnostic":np.ones(len(f),bool),
             "use_phot_finite_positive_errors_all4":q&gooderr.all(1)&np.isfinite(f).all(1),
             "use_phot_finite_positive_errors_color3":q&gooderr[:,[0,2,3]].all(1)}
    return {k:(color&v,color&v&(m[:,3]<27),color&v&(m[:,3]<27)&det) for k,v in quality.items()},sn

def search_sources(roots):
    results=[]; found=[]; examined=0
    for root in roots:
        for directory,dirs,files in os.walk(root,followlinks=False):
            dirs[:]=[d for d in dirs if d not in {".git","number_density_reference_479","__pycache__",".venv","node_modules","native_images","checkpoints","step05a_fits_cache"}]
            for name in files:
                p=Path(directory)/name
                if name=="JWST_photometry_v13_F444W_detection_NTHU.ipynb" or name=="02_primary_479_F115W_ge2_F444W_gt5.csv":
                    found.append(str(p))
                if p.suffix.lower() not in {".py",".ipynb",".md",".sh",".txt",".json"}: continue
                try:
                    if p.stat().st_size>5_000_000: continue
                    raw=p.read_text(errors="replace"); examined+=1
                    if p.suffix==".ipynb":
                        nb=json.loads(raw); raw="\n".join("".join(c.get("source",[])) for c in nb.get("cells",[]) if c.get("cell_type")=="code")
                    if not (("new_e_F115W" in raw or "F115W_ge2" in raw or "2765" in raw) and ("479" in raw or "1505" in raw or "F277W_relaxed" in raw)): continue
                    lines=raw.splitlines()
                    ix=[i for i,l in enumerate(lines) if re.search(r"2765|1505|02_primary_479|F277W_relaxed|F115W_ge2|new_e_F115W|color_cut|colour_cut",l,re.I)]
                    if not ix: continue
                    inds=sorted({j for i in ix for j in range(max(0,i-4),min(len(lines),i+5))})
                    results.append({"path":str(p),"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"excerpt":"\n".join(f"{i+1}: {lines[i]}" for i in inds)[:18000]})
                except (OSError,ValueError): continue
    return {"exact_named_files":found,"text_files_examined":examined,"matches":results[:100],"total_matching_files":len(results)}

def read_rosters(paths):
    out={}
    for p in paths:
        if not p.is_file(): continue
        with p.open(newline="",encoding="utf-8-sig") as f:
            r=csv.DictReader(f); cols=r.fieldnames or []; rows=list(r)
        candidates={}
        for c in cols:
            if not (re.search(r"(^id$|v13.*id|id.*v13|^source_id$|^catalog_id$)",c,re.I)): continue
            try:
                vals=[int(row[c]) for row in rows]
                candidates[c]=vals
            except (ValueError,TypeError): continue
        out[str(p)]={"rows":len(rows),"columns":cols,"id_columns":candidates,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()}
    return out

def main():
    from astropy.io import fits
    from astropy.wcs import WCS
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--project",type=Path,required=True);p.add_argument("--zk",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args(); bd=a.project; zk=a.zk
    a.out.parent.mkdir(parents=True,exist_ok=True)
    if a.out.exists(): raise FileExistsError(a.out)
    source=search_sources([bd,zk])
    rosters=read_rosters([bd/"data/stellar_locus/results_v1/candidates_primary_479_NO_CUT.csv",bd/"data/02_479_v13_COSMOS2025_sersic_Re_crossmatch_NO_CUT.csv"]+[Path(x) for x in source["exact_named_files"] if x.endswith(".csv")])
    report={"status":"DIAGNOSTIC_ONLY","source_search":source,"rosters":rosters,"manifests":{}}
    for rel in ("data/stellar_locus/results_v1/freeze_manifest.json","data/bd_step02a_f444w/f444w_479_manifest.json","results/step03h_real_injections/step03h_manifest.json","results/step03h_blank_bank/step03h_blank_manifest.json"):
        path=bd/rel
        if path.is_file():
            try: report["manifests"][rel]=json.loads(path.read_text())
            except ValueError: report["manifests"][rel]="invalid JSON"
    print("Source and roster inventory complete",flush=True)
    cpath=zk/"F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits"
    selected={};counts={}; weak={}; phot={b:{"n":0,"flux_mismatch":0,"mag_mismatch":0,"error_ratio_samples":[]} for b in BANDS}; bright=[]; all_ids=[]
    with fits.open(cpath,memmap=True) as h:
        tab=h[1].data
        if len(tab)!=3280023: raise ValueError("unexpected parent catalog size")
        for start in range(0,len(tab),100000):
            t=tab[start:start+100000]
            ids=np.array(t["ID"],dtype=np.int64); all_ids.append(ids)
            f=np.column_stack([t["f_"+b] for b in BANDS]);e=np.column_stack([t["new_e_"+b] for b in BANDS]);m=np.column_stack([t["mag_"+b] for b in BANDS])
            stages,sn=rules(f,e,m,t["use_phot"]==1)
            for k,(s1,s2,s3) in stages.items():
                counts.setdefault(k,np.zeros(3,dtype=np.int64));counts[k]+=np.array([s1.sum(),s2.sum(),s3.sum()])
                selected.setdefault(k,[]).extend(ids[s3].tolist());weak[k]=weak.get(k,0)+int((s3&(sn[:,2]<2)).sum())
            ap=np.asarray(t["use_aper"])
            for i,b in enumerate(BANDS):
                z=phot[b]
                for apv in APERS:
                    sel=np.isclose(ap,apv,rtol=0,atol=1e-6)&np.isfinite(f[:,i])
                    old=np.asarray(t["FLUX_APER_%03d_TOTAL_%s"%(round(apv*100),b)])
                    z["n"]+=int(sel.sum());z["flux_mismatch"]+=int((sel&~np.isclose(f[:,i],old,rtol=1e-10,atol=1e-8)).sum())
                pos=np.isfinite(f[:,i])&(f[:,i]>0)
                z["mag_mismatch"]+=int((~np.isclose(m[pos,i],31.4-2.5*np.log10(f[pos,i]),rtol=0,atol=1e-6)).sum())
                raw=np.asarray(t["e_"+b])
                with np.errstate(divide="ignore",invalid="ignore"): ratio=e[:,i]/raw
                z["error_ratio_samples"].extend(ratio[::251][np.isfinite(ratio[::251])].tolist())
            # Bright, compact-aperture controls, independent of candidate roster.
            good=(t["use_phot"]==1)&(sn[:,0]>30)&(sn[:,1]>30)&(sn[:,2]>30)&(sn[:,3]>30)&np.isclose(ap,.32)&np.isfinite(t["RA"])&np.isfinite(t["Dec"])
            ix=np.flatnonzero(good)
            if len(ix):
                rng=np.random.default_rng(start+479)
                for j in rng.choice(ix,min(12,len(ix)),replace=False):
                    bright.append([int(ids[j]),float(t["RA"][j]),float(t["Dec"][j]),float(t["x"][j]),float(t["y"][j]),*[float(t["FLUX_APER_032_"+b][j]) for b in BANDS]])
            if start%500000==0: print("catalog rows scanned",start,flush=True)
    report["catalog_rows"]=sum(map(len,all_ids)); report["unique_catalog_ids"]=len(np.unique(np.concatenate(all_ids)))
    report["selection_hypotheses"]={}
    for k,v in selected.items():
        s=set(v); comps={}
        for path,ro in rosters.items():
            for col,vals in ro["id_columns"].items():
                t=set(vals);comps[path+"::"+col]={"overlap":len(s&t),"reference_unique":len(t),"missing":sorted(t-s)[:100],"extra":sorted(s-t)[:100],"exact_set_match":s==t and len(v)==len(s) and len(vals)==len(t)}
        report["selection_hypotheses"][k]={"stage_counts":counts[k].tolist(),"weak_F277W":weak[k],"selected_ids":v,"comparisons":comps}
    for b,z in phot.items(): z["corrected_over_raw_error"]=stats(z.pop("error_ratio_samples"))
    report["photometry_checks"]=phot
    print("Catalog diagnostic complete",flush=True)
    # Geometry: header transforms and sparse aperture checks, not a registration correction.
    report["image_audit"]={}; wcs={}; sci_paths={}
    controls=np.asarray(bright,float)
    if len(controls)>120: controls=controls[np.random.default_rng(479).choice(len(controls),120,replace=False)]
    report["n_bright_controls"]=len(controls)
    for b in BANDS:
        for kind in ("SCI","ERR"):
            path=zk/f"{b}_psf_matched_F444W_{kind}_v13.fits"; key=b+"_"+kind
            try:
                with warnings.catch_warnings(record=True) as warn:
                    with fits.open(path,memmap=True) as h:
                        ext=next(i for i,x in enumerate(h) if x.header.get("NAXIS")==2 and x.header.get("NAXIS1",0)>10000)
                        x=h[ext]; head=x.header; offset=x.fileinfo()["datLoc"]
                        payload=int(head["NAXIS1"])*int(head["NAXIS2"])*abs(int(head["BITPIX"]))//8
                        trailing=path.stat().st_size-offset-payload
                        last=float(x.section[-1:,-1:][0,0]) if trailing>=0 else None
                        row={"path":str(path),"ext":ext,"BITPIX":head["BITPIX"],"BUNIT":head.get("BUNIT"),"PIXAR_SR":head.get("PIXAR_SR"),"data_offset":offset,"payload_bytes":payload,"bytes_after_payload":trailing,"last_pixel":last if last is None or np.isfinite(last) else str(last),"warnings":[str(w.message) for w in warn]}
                        wcs[key]=WCS(head).celestial
                        if kind=="SCI": sci_paths[b]=(path,ext)
                        report["image_audit"][key]=row
            except Exception as exc: report["image_audit"][key]={"error":str(exc)}
    report["header_wcs_delta_pixels"]={}
    ref=wcs["F444W_SCI"]; gx,gy=np.meshgrid(np.linspace(100,109789,5),np.linspace(100,115492,5))
    sky=ref.pixel_to_world(gx,gy)
    for k,w in wcs.items():
        x,y=w.world_to_pixel(sky);report["header_wcs_delta_pixels"][k]={"dx":stats(x-gx),"dy":stats(y-gy),"max_norm":float(np.max(np.hypot(x-gx,y-gy)))}
    report["aperture_alignment_diagnostics"]={}
    if len(controls):
        for i,b in enumerate(BANDS):
            path,ext=sci_paths[b]
            own=wcs[b+"_SCI"].all_world2pix(controls[:,1:3],0); refxy=ref.all_world2pix(controls[:,1:3],0)
            choices={"catalog_xy":controls[:,3:5],"F444W_header_xy":refxy,"own_header_xy":own}
            # approximate integer-centred aperture and local annulus; not production photometry.
            yy,xx=np.mgrid[-12:13,-12:13];ap=xx*xx+yy*yy<=(.16/.03)**2;ann=(xx*xx+yy*yy>=8**2)&(xx*xx+yy*yy<=12**2)
            with fits.open(path,memmap=True) as h:
                pix=h[ext].header.get("PIXAR_SR",2.11539874851881e-14)*1e15
                row={}
                for name,xy in choices.items():
                    ratios=[]
                    for j,(x,y) in enumerate(xy):
                        if not np.isfinite(x+y):continue
                        x,y=int(round(x)),int(round(y))
                        if not (12<=x<109890-12 and 12<=y<115593-12):continue
                        stamp=np.asarray(h[ext].section[y-12:y+13,x-12:x+13],float)
                        if not np.isfinite(stamp).all() or controls[j,5+i]<=0:continue
                        flux=(stamp[ap]-np.median(stamp[ann])).sum()*pix
                        ratios.append(flux/controls[j,5+i])
                    row[name]=stats(ratios)
                report["aperture_alignment_diagnostics"][b]=row
    report["psf_checks"]={}
    for path in (zk/"psf_F444W_003.fits",zk/"F444W_catalog_update/psf_F444W_003.fits",bd/"psf/psf_F444W_003.fits"):
        if path.is_file():
            with fits.open(path,memmap=True) as h:
                arr=np.asarray(h[0].data,float);report["psf_checks"][str(path)]={"shape":list(arr.shape),"sum":float(np.sum(arr)),"sha256":hashlib.sha256(path.read_bytes()).hexdigest()}
    with a.out.open("x") as f: json.dump(report,f,indent=2,default=str)
    print("DIAGNOSTIC ONLY",a.out,flush=True)
    for k,v in report["selection_hypotheses"].items(): print(k,v["stage_counts"],"weak F277W",v["weak_F277W"],flush=True)

if __name__=="__main__":main()
