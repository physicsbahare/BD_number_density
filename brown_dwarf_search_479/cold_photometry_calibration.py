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

def spectrum_key(path,root):
    # Actual release filenames include a prefix spectra_logkzz_<value>_
    # for DEQ. Gravity in filenames is rounded in m/s^2, whereas the
    # photometry table uses exact 0.25-dex nodes in cgs.
    pattern=r'spectra_(?:logkzz_([+-]?\d+(?:\.\d+)?)_)?teff_(\d+(?:\.\d+)?)_grav_(\d+(?:\.\d+)?)_mh_([+-]?\d+(?:\.\d+)?)_co_(\d+(?:\.\d+)?)(?:_R\d+)?'
    m=re.fullmatch(pattern,path.stem,re.I)
    if m is None:return None
    k,T,grav,mh,co=m.groups();T,grav,mh,co=map(float,(T,grav,mh,co))
    if grav<=0:raise ValueError('nonpositive gravity')
    g=float(np.log10(grav*100));node=round(g*4)/4
    if abs(g-node)>.035 or not 2<=node<=5.5:raise ValueError('gravity filename outside release grid')
    chem='deq' if k is not None else 'eq'
    kz=float(k) if k is not None else None
    if kz is not None and kz not in (2.,4.,7.,8.,9.):raise ValueError('unexpected logKzz')
    rel=str(path.relative_to(root)).lower()
    if chem=='eq' and ('_deq/' in rel or 'diseq' in rel):raise ValueError('chemistry mismatch')
    return (chem,mh,T,node,kz),co,g

def selftest():
    root=Path('/test')
    examples=[
        ('spectra_logkzz_4_teff_250_grav_178_mh_+0.5_co_1.0_R30000.nc',('deq',.5,250.,4.25,4.)),
        ('spectra_logkzz_7_teff_250_grav_1.7_mh_+0.5_co_1.0_R30000.nc',('deq',.5,250.,2.25,7.)),
        ('spectra_teff_1000_grav_100_mh_-1.0_co_1.0_R30000.nc',('eq',-1.,1000.,4.,None))]
    for name,key in examples:
        assert spectrum_key(root/name,root)[0]==key
    w=np.linspace(1e-4,5e-4,5001);wf=np.linspace(1.5e-4,4.5e-4,101)
    tr=np.sin(np.linspace(0,np.pi,len(wf)))**2
    fnu=1e-23
    assert abs(synth(w,fnu*C/w**2,wf,tr)-1)<1e-5
    print('PASS actual filename examples, rounded gravity and flat Fnu integration',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true')
    p.add_argument('--flame',type=Path)
    p.add_argument('--out',type=Path)
    p.add_argument('--filter-cache',type=Path)
    a=p.parse_args()
    if a.self_test:selftest();return
    if not all((a.flame,a.out,a.filter_cache)):p.error('--flame --out --filter-cache required')
    a.out.mkdir(parents=True,exist_ok=False)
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
    engines=xr.backends.list_engines()
    report['xarray_engines']=sorted(engines)
    engine=next((x for x in ('h5netcdf','netcdf4') if x in engines),None)
    if engine is None:
        report['errors'].append({'stage':'backend','error':'No HDF5/NetCDF4 reader available'})
        (a.out/'cold_photometry_calibration.json').write_text(json.dumps(report,indent=2))
        raise RuntimeError('Install h5netcdf+h5py or netCDF4 in isolated dependency directory')
    catalog={};unmatched=[];counts={}
    for f in a.flame.rglob('spectra*.nc'):
        try:parsed=spectrum_key(f,a.flame)
        except ValueError as e:
            if len(unmatched)<30:unmatched.append({'path':str(f),'error':str(e)})
            continue
        if parsed is None:
            if len(unmatched)<30:unmatched.append({'path':str(f),'error':'filename pattern'})
            continue
        key,co,g=parsed
        chem,mh,T,node,kzz=key
        if co!=1 or mh not in (0.,-.5,-1.):continue
        catalog.setdefault(key,[]).append(f)
        label=f'{chem}_mh{mh:+.1f}';counts.setdefault(label,set()).add(T)
    report['unmatched_filename_examples']=unmatched
    report['matched_spectra']=len(catalog)
    report['available_Teff_by_family']={k:sorted(v) for k,v in counts.items()}
    report['example_matched_paths']=[str(v[0]) for v in list(catalog.values())[:20]]
    report['engine']=engine
    with zipfile.ZipFile(a.flame/'photometry_tables.zip') as z:
        for chem in ('eq','deq'):
            for mh in (0.,-.5,-1.):
                base=f'flame_skimmer_publication/{chem}/JWST/mh{mh:+.1f}_co1.0'
                f=pd.read_csv(io.BytesIO(z.read(base+'_flux.txt')),sep='\t')
                m=pd.read_csv(io.BytesIO(z.read(base+'_mag.txt')),sep='\t')
                targets=list(TARGETS)+[(50,3.),(75,3.),(125,3.25),(175,3.5),(225,3.75),(250,4.25)]
                for T,g in targets:
                    # Try exact grid targets only, no nearest-neighbor substitution.
                    zs=[None] if chem=='eq' else [4.,7.,9.]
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
                            with xr.open_dataset(path,engine=engine) as ds:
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
    report['coverage_by_family']={}
    for chem in ('eq','deq'):
        for mh in (0.,-.5,-1.):
            rows=[r for r in report['samples'] if r['key'][0]==chem and r['key'][1]==mh]
            report['coverage_by_family'][f'{chem}_mh{mh:+.1f}']={'n':len(rows),'cold_n':sum(r['key'][2]<300 for r in rows),'temperatures':sorted(set(r['key'][2] for r in rows))}
    report['note']='No AB conversion adopted automatically. Check ratios by Teff, gravity, chemistry, metallicity and filter, including filter version and spectral sampling. Flux table unit text conflicts with the inferred Vega-like mJy zero points. A ratio near one tests both flux unit and radius scaling.'
    (a.out/'cold_photometry_calibration.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print('DONE',a.out,'samples',len(report['samples']),'errors',len(report['errors']),flush=True)
    if not report['samples']:raise RuntimeError('No successful spectral comparisons; inspect report')
if __name__=='__main__':main()
