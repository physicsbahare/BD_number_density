"""Independent Flame Skimmer photometry calibration using released spectra.

Downloads only four small public SVO filter profiles (if not cached); no
survey images or atmospheric archives. Tests the hypothesis that raw flux
is mJy at 10 pc using the tabulated radius, against photon-weighted AB
synthetic fluxes calculated from the independent surface spectra. A failed
comparison is reported, not automatically corrected.
"""
import argparse, hashlib, io, json, re, urllib.request, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr
from astropy.table import Table

BANDS=['F115W','F150W','F277W','F444W']
RJ=7.1492e9
PC=3.0856775814913673e18
C=2.99792458e10
TRAP=np.trapezoid if hasattr(np,'trapezoid') else np.trapz
TARGETS=[(100,3.),(150,3.5),(200,3.75),(250,4.),(275,4.),(300,4.),(350,4.),(450,4.5),(1000,4.)]

def profile(b,cache):
    p=cache/(b+'.xml')
    url='https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=JWST/NIRCam.'+b
    if not p.exists():
        with urllib.request.urlopen(url,timeout=45) as r:raw=r.read(4*1024*1024)
        # Parse before caching.
        Table.read(io.BytesIO(raw),format='votable')
        p.write_bytes(raw)
    raw=p.read_bytes();t=Table.read(io.BytesIO(raw),format='votable')
    import astropy.units as u
    if t['Wavelength'].unit is None:raise ValueError('SVO wavelength unit missing')
    w=t['Wavelength'].quantity.to_value(u.cm)
    tr=np.asarray(t['Transmission'],float);ix=np.argsort(w);w=w[ix];tr=tr[ix]
    if len(w)<10 or np.any(np.diff(w)<=0) or np.any(tr<0) or not np.isfinite(tr).all():raise ValueError('invalid filter')
    return w,tr,{'url':url,'sha256':hashlib.sha256(raw).hexdigest(),'n':len(w),'lambda_um_range':[float(w[0]*1e4),float(w[-1]*1e4)]}

def synth(w,fl,wf,tr):
    # Photon counting: <Fnu>=integral(F_lambda T lambda dlambda) /
    # (c integral(T dlambda/lambda)); input wavelength cm, flux per cm.
    positive=tr>0
    if w[0]>wf[positive].min() or w[-1]<wf[positive].max():raise ValueError('spectral filter support missing')
    # Include filter nodes AND spectrum nodes; retain narrow spectral structure.
    lo=max(w[0],wf[0]);hi=min(w[-1],wf[-1])
    grid=np.unique(np.r_[w[(w>=lo)&(w<=hi)],wf[(wf>=lo)&(wf<=hi)]])
    R=np.interp(grid,wf,tr,left=0,right=0)
    F=np.interp(grid,w,fl)
    return TRAP(F*R*grid,grid)/(C*TRAP(R/grid,grid))*1e23 # surface Jy

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--flame',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--filter-cache',type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    a.filter_cache.mkdir(parents=True,exist_ok=True)
    report={'status':'INDEPENDENT_SPECTRAL_CALIBRATION','filters':{},'samples':[],'errors':[],'matched_spectra':0}
    try:
        filters={}
        for b in BANDS:
            w,t,info=profile(b,a.filter_cache);filters[b]=(w,t);report['filters'][b]=info
    except Exception as e:
        report['errors'].append({'stage':'filters','error':repr(e)})
        (a.out/'cold_photometry_calibration.json').write_text(json.dumps(report,indent=2))
        raise
    # The official notebook gives equilibrium filename
    # spectra_teff_1000_grav_100_mh_+0.0_co_1.0.nc, gravity in m/s2.
    # Disequilibrium files may have extra tokens: require an explicit Kzz.
    pattern=re.compile(r'spectra_teff_([0-9.]+)_grav_([0-9.]+)_mh_([+-]?[0-9.]+)_co_([0-9.]+)',re.I)
    catalog={}
    unmatched=[]
    for f in a.flame.rglob('spectra*.nc'):
        m=pattern.search(f.stem)
        if not m:
            if len(unmatched)<30:unmatched.append(str(f))
            continue
        try:T,grav,mh,co=map(float,m.groups());g=np.log10(grav*100)
        except ValueError:
            if len(unmatched)<30:unmatched.append(str(f))
            continue
        if co!=1 or mh not in (0.,-.5,-1.):continue
        kz=re.search(r'(?:log_?kzz|kzz)_?([+-]?[0-9.]+)',f.stem,re.I)
        # Avoid inferring ambiguous chemical identity; eq if no Kzz
        # and no disequilibrium indicator in its relative path.
        rel=str(f.relative_to(a.flame)).lower()
        if kz:
            z=float(kz.group(1))
            if z>9:z=np.log10(z)
            chem='deq'
        elif 'deq' in rel or 'diseq' in rel:continue
        else:chem='eq';z=None
        key=(chem,mh,T,round(g,2),z)
        catalog.setdefault(key,[]).append(f)
    report['unmatched_filename_examples']=unmatched
    report['matched_spectra']=len(catalog)
    report['example_matched_paths']=[str(v[0]) for v in list(catalog.values())[:20]]
    with zipfile.ZipFile(a.flame/'photometry_tables.zip') as z:
        for chem in ('eq','deq'):
            for mh in (0.,-.5,-1.):
                base=f'flame_skimmer_publication/{chem}/JWST/mh{mh:+.1f}_co1.0'
                f=pd.read_csv(io.BytesIO(z.read(base+'_flux.txt')),sep='\t')
                m=pd.read_csv(io.BytesIO(z.read(base+'_mag.txt')),sep='\t')
                for T,g in TARGETS:
                    # Try exact grid targets only, no nearest-neighbor substitution.
                    zs=[None] if chem=='eq' else [4.,7.]
                    for kzz in zs:
                        key=(chem,mh,float(T),g,kzz)
                        paths=catalog.get(key,[])
                        if not paths:continue
                        sel=(f.Teff==T)&np.isclose(f['log(g)'],g)
                        sm=(m.Teff==T)&np.isclose(m['log(g)'],g)
                        if kzz is not None:sel&=f['log(kzz)']==kzz;sm&=m['log(kzz)']==kzz
                        if sel.sum()!=1 or sm.sum()!=1:
                            report['errors'].append({'key':key,'error':'nonunique photometry row'});continue
                        fr=f[sel].iloc[0];mr=m[sm].iloc[0];path=sorted(paths)[0]
                        try:
                            with xr.open_dataset(path) as ds:
                                wave=np.asarray(ds['wavelength'].values,float).squeeze()
                                fl=np.asarray(ds['flux_emission'].values,float).squeeze()
                                units={'wave':str(ds['wavelength'].attrs),'flux':str(ds['flux_emission'].attrs)}
                            if wave.ndim!=1 or wave.shape!=fl.shape:raise ValueError('unexpected spectrum dimensions')
                            ix=np.argsort(wave);w=wave[ix]*1e-4;fl=fl[ix]
                            if np.any(np.diff(w)<=0) or not np.isfinite(fl).all():raise ValueError('invalid spectrum')
                            radius=float(fr['Radius/Rjup'])
                            if radius<=0:raise ValueError('invalid tabulated radius')
                            row={'key':key,'path':str(path),'duplicate_paths':len(paths),'radius_RJ':radius,'spectrum_metadata':units,'bands':{}}
                            for b in BANDS:
                                surface=synth(w,fl,*filters[b])
                                flux10=surface*(radius*RJ/(10*PC))**2
                                tab=float(fr[b]);mag=float(mr[b])
                                if not (surface>0 and tab>0 and np.isfinite(mag)):raise ValueError('nonpositive spectral or table flux')
                                row['bands'][b]={'surface_Jy':surface,'synthetic_10pc_Jy':flux10,'table_flux':tab,'table_mag':mag,'raw_mJy_to_synthetic_ratio':tab*1e-3/flux10,'inferred_zero_Jy_if_mJy':tab*1e-3*10**(.4*mag),'AB_minus_table_mag':-2.5*np.log10(flux10/3631)-mag}
                            report['samples'].append(row)
                        except Exception as e:report['errors'].append({'key':key,'path':str(path),'error':repr(e)})
    report['summary']={}
    for b in BANDS:
        vals=[r['bands'][b]['raw_mJy_to_synthetic_ratio'] for r in report['samples']]
        report['summary'][b]={'n':len(vals),'ratio_min_median_max':np.percentile(vals,[0,50,100]).tolist() if vals else None}
    report['note']='No AB conversion adopted automatically. Check ratios by Teff, gravity, chemistry, metallicity and filter, including filter version and spectral sampling. Flux table unit text conflicts with the inferred Vega-like mJy zero points. A ratio near one tests both flux unit and radius scaling.'
    (a.out/'cold_photometry_calibration.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print('DONE',a.out,'samples',len(report['samples']),'errors',len(report['errors']),flush=True)
if __name__=='__main__':main()
