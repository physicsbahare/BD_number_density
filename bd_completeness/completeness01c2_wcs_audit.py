#!/usr/bin/env python3
"""01C2: test v13 mosaic coordinate hypotheses with real catalog sources.
No FITS modification, no injection, no new morphology cut. Read sparse stamps.
Compare each band's own WCS against F444W reference pixel indices; the
alternative is not adopted merely from identical array shapes or CRPIX.
"""
import argparse, json, sys, traceback, zipfile
from pathlib import Path
from contextlib import ExitStack
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter
from astropy.io import fits
from pm_footprint import local_pm_sensitivity as p1

BANDS=("F115W","F150W","F277W","F444W")
SEED=20261208
def need(ok,msg):
    if not ok:raise ValueError(msg)
def say(s):print(s,flush=True)
def xy(ra,de):
    x,y=p1.lambert(ra,de);return np.column_stack([x,y])*206264.80624709636
def payload(path,h):
    info=h.fileinfo()
    need(h.header.get("NAXIS")==2 and not h.header.get("ZIMAGE",False) and h.header.get("PCOUNT",0)==0 and h.header.get("GCOUNT",1)==1,"Not regular 2D FITS")
    end=int(info["datLoc"])+int(np.prod(h.shape,dtype=np.int64))*abs(int(h.header["BITPIX"]))//8
    need(path.stat().st_size>=end,"Truncated pixel payload "+str(path))
def stamp(sc,x,y,rad=16):
    if not np.isfinite(x+y):return {"status":"BAD_COORD","hit":False}
    i,j=int(np.rint(x)),int(np.rint(y));ny,nx=sc.shape
    if i-rad<0 or j-rad<0 or i+rad>=nx or j+rad>=ny:return {"status":"OUTSIDE_ARRAY","hit":False}
    z=np.asarray(sc.data[j-rad:j+rad+1,i-rad:i+rad+1],float)
    if not np.isfinite(z).all():return {"status":"NONFINITE_PIXELS","hit":False}
    if np.all(z==0):return {"status":"ZERO_STAMP","hit":False}
    yy,xx=np.mgrid[-rad:rad+1,-rad:rad+1];rr=np.hypot(xx-(x-i),yy-(y-j))
    # Independent of ERR units. Search a small central neighborhood, not
    # the brightest peak anywhere in the large cutout.
    sm=gaussian_filter(z,1.)
    ann=(rr>=9)&(rr<=14);v=sm[ann];med=float(np.median(v))
    noise=float(1.482602218505602*np.median(np.abs(v-med)))
    if not np.isfinite(noise) or noise<=0:return {"status":"BAD_LOCAL_NOISE","hit":False}
    core=rr<=6
    iy,ix=np.unravel_index(np.argmax(np.where(core,sm,-np.inf)),sm.shape)
    dx=float(ix-rad-(x-i));dy=float(iy-rad-(y-j));dist=float(np.hypot(dx,dy))
    snr=float((sm[iy,ix]-med)/noise)
    # Diagnostic peak score, not a calibrated photometric SNR.
    return dict(status="MEASURED",hit=bool(dist<=2.5 and snr>=8),peak_dx_pix=dx,peak_dy_pix=dy,offset_pix=dist,peak_score=snr,center_response=float(sm[rad,rad]-med))
def catalog(cat):
    with fits.open(cat,memmap=True) as h:
        q=h[1];need(q.header["NAXIS2"]==3280023,"Wrong parent")
        for b in BANDS:need(q.columns["f_"+b].unit=="nJy","Catalog flux unit mismatch "+b)
        ra=np.asarray(q.data["RA"],float);de=np.asarray(q.data["Dec"],float)
        ids=np.asarray(q.data["ID"],np.int64)
        flux={b:np.asarray(q.data["f_"+b],float) for b in BANDS}
    valid=np.isfinite(ra)&np.isfinite(de)&(ra>=0)&(ra<360)&(de>=-90)&(de<=90)
    ra,de,ids=ra[valid],de[valid],ids[valid]
    return ra,de,ids,{b:v[valid] for b,v in flux.items()}
def choose(ra,de,ids,flux,band,sites,tree,near_per_site):
    # Bright, isolated reference objects only, not targets of the science
    # selection; spread across all 48 pre-existing randomly chosen cells.
    f=flux[band];ref=flux["F444W"]
    good=np.flatnonzero(np.isfinite(f)&(f>=3000)&(f<=100000)&np.isfinite(ref)&(ref>=1000)&(ref<=100000))
    need(len(good)>0,"No bright reference candidates "+band)
    pos=tree.data[good]
    sub=cKDTree(pos);centers=xy(sites.ra_deg,sites.dec_deg)
    used=set();records=[]
    for si,near in enumerate(sub.query_ball_point(centers,60.)):
        if not near:continue
        idx=good[np.asarray(near,dtype=int)]
        # Disallow crowded sources. Brightness ranking is independent of
        # image outcome and cannot favor either WCS hypothesis.
        dd,_=tree.query(tree.data[idx],k=2)
        idx=idx[dd[:,1]>.45]
        idx=idx[np.argsort(-f[idx],kind="stable")]
        count=0
        for j in idx:
            if int(ids[j]) in used:continue
            records.append(dict(site=int(sites.iloc[si].site),candidate_id=int(ids[j]),ra_deg=float(ra[j]),dec_deg=float(de[j]),catalog_band_flux_njy=float(f[j]),catalog_f444w_flux_njy=float(ref[j])))
            used.add(int(ids[j]));count+=1
            if count>=near_per_site:break
    return pd.DataFrame(records)
def self_test():
    y,x=np.mgrid[-30:31,-30:31];rng=np.random.default_rng(123)
    z=rng.normal(0,1,x.shape)+100*np.exp(-(x*x+y*y)/8.)
    sc=type("Image",(),dict(data=z,shape=z.shape))()
    need(stamp(sc,30.,30.)["hit"],"Central synthetic test")
    need(not stamp(sc,5.,5.)["hit"],"Array bounds test")
    need(not stamp(sc,35.,35.)["hit"],"Offset test")
    say("01C2 synthetic stamp tests passed")
def main(a):
    a.out.mkdir(parents=True,exist_ok=False)
    s=json.loads((a.previous/"summary.json").read_text())
    need(s["sites"]==48 and s["measured_site_filter_pairs"]==71,"Not reviewed 01C partial run")
    sites=pd.read_csv(a.previous/"site_plan.csv")
    need(len(sites)==48 and sites.site.nunique()==48,"Wrong site plan")
    base=a.jwst/"Zhenkai"
    ra,de,ids,flux=catalog(base/"F444W_catalog_update/cosmos_F444W_v13_catalog_v1.fits")
    tree=cKDTree(xy(ra,de));rows=[];headers=[];mappings=[];audits=[]
    with ExitStack() as stack:
        def op(b):
            p=base/(b+"_psf_matched_F444W_SCI_v13.fits")
            h=stack.enter_context(fits.open(p,memmap=True,lazy_load_hdus=True))
            sc=p1.hdu(h,["SCI",0,1]);payload(p,sc)
            w=p1.celestial(h,sc)
            need(str(sc.header.get("BUNIT","")).strip().replace(" ","")=="MJy/sr","Unknown SCI flux unit")
            headers.append(dict(filter=b,path=str(p),shape=list(sc.shape),wcs=w.to_header(relax=True).tostring(sep="\n",endcard=False,padding=False),file_bytes=p.stat().st_size))
            return sc,w
        rs,rw=op("F444W")
        for b in BANDS:
            try:
                sc,w=(rs,rw) if b=="F444W" else op(b)
                need(sc.shape==rs.shape,"Not the same shape; cannot test direct reference indices")
                d=choose(ra,de,ids,flux,b,sites,tree,a.per_site)
                need(len(d)>0,"No isolated references")
                x,y=w.all_world2pix(d.ra_deg.to_numpy(),d.dec_deg.to_numpy(),0,quiet=True)
                xr,yr=rw.all_world2pix(d.ra_deg.to_numpy(),d.dec_deg.to_numpy(),0,quiet=True)
                for k in range(len(d)):
                    mappings.append(dict(filter=b,site=int(d.site.iloc[k]),candidate_id=int(d.candidate_id.iloc[k]),dx_native_minus_ref=float(x[k]-xr[k]),dy_native_minus_ref=float(y[k]-yr[k])))
                for method,xx,yy in [("NATIVE_WCS",x,y),("F444W_INDEX",xr,yr)]:
                    if b=="F444W" and method=="F444W_INDEX":continue
                    for k in np.argsort(yy):
                        row=d.iloc[k].to_dict();result=stamp(sc,float(xx[k]),float(yy[k]))
                        rows.append(dict(filter=b,hypothesis=method,x=float(xx[k]),y=float(yy[k]),**row,**result))
                audits.append(dict(filter=b,status="PROCESSED",n_references=len(d),n_sites=d.site.nunique()))
            except Exception as e:audits.append(dict(filter=b,status="FAILED",reason=repr(e)))
            say(str(audits[-1]))
            pd.DataFrame(rows).to_csv(a.out/"source_checks_PRIVATE.csv",index=False)
            pd.DataFrame(audits).to_csv(a.out/"audit.csv",index=False)
            (a.out/"headers.json").write_text(json.dumps(headers,indent=2)+"\n")
            pd.DataFrame(mappings).to_csv(a.out/"mapping_offsets_PRIVATE.csv",index=False)
    t=pd.DataFrame(rows)
    comparisons=[];per_site=[]
    if len(t):
        for (b,method),g in t.groupby(["filter","hypothesis"]):
            for si,z in g.groupby("site"):
                per_site.append(dict(filter=b,hypothesis=method,site=int(si),n=len(z),measured=int(z.status.eq("MEASURED").sum()),hits=int(z.hit.sum()),hit_fraction=float(z.hit.mean())))
            comparisons.append(dict(filter=b,hypothesis=method,n=len(g),sites=int(g.site.nunique()),measured=int(g.status.eq("MEASURED").sum()),hits=int(g.hit.sum()),hit_fraction=float(g.hit.mean()),sites_with_hit=int(g[g.hit].site.nunique()),median_hit_offset_pix=float(g.loc[g.hit,"offset_pix"].median()) if "offset_pix" in g and g.hit.any() else None))
    pd.DataFrame(comparisons).to_csv(a.out/"hypothesis_summary.csv",index=False)
    pd.DataFrame(per_site).to_csv(a.out/"site_hypothesis_summary.csv",index=False)
    # Never auto-adopt: spatial coverage and failures require human review.
    summary=dict(status="AUDIT_COMPLETE",gate="HOLD_FOR_WCS_REVIEW",comparisons=comparisons,notes=["A hit is a central positive peak within 2.5 pixels with local filtered peak score >=8, not calibrated SNR.","Each band's two hypotheses use the same reference positions. Denominator includes outside-array and invalid stamps.","F444W header is itself checked against catalog sources. No geometry is adopted or FITS modified.","Bright isolated catalog sources are controls only, not a morphology completeness selection."])
    (a.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    say(json.dumps(summary,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--previous",type=Path);p.add_argument("--out",type=Path);p.add_argument("--jwst",type=Path,default=Path("/mnt/E_202/JWST"));p.add_argument("--per-site",type=int,default=6);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    else:
        if not a.previous or not a.out or a.out.exists() or not 3<=a.per_site<=20:p.error("Need previous, new output, per-site 3-20")
        rc=0
        try:self_test();main(a)
        except Exception:
            rc=1;traceback.print_exc();a.out.mkdir(parents=True,exist_ok=True);(a.out/"failure.txt").write_text(traceback.format_exc())
        finally:
            sys.stdout.flush();sys.stderr.flush()
            with zipfile.ZipFile(a.out/"review_completeness01c2.zip","w",zipfile.ZIP_DEFLATED) as z:
                for f in sorted(a.out.iterdir()):
                    if f.is_file() and f.suffix in {".csv",".json",".txt",".png"}:z.write(f,f.name)
                log=Path(str(a.out)+".log")
                if log.is_file():z.write(log,"run.log")
            say("REVIEW_ZIP="+str(a.out/"review_completeness01c2.zip"))
        raise SystemExit(rc)
