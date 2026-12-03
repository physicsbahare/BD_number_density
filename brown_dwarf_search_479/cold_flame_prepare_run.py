"""Prepare exact local Flame Skimmer cooling tracks and run density synthesis.
Also audit paired JWST flux/absolute-magnitude tables WITHOUT adopting an
unverified AB/Vega zero point or radius scaling. No network or mosaic reads.
"""
import argparse, hashlib, io, json, subprocess, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import cold_population_synthesis as cp

EVO_HEADER=['Mass/Mjup','Age/Gyr','log(L/Lsun)','Teff','log(g)','Radius/Rjup']
BANDS=['F115W','F150W','F277W','F444W']
METALS=['+0.0','-0.5','-1.0']
def digest(b):return hashlib.sha256(b).hexdigest()
def file_hash(p,kind='sha256'):
    h=hashlib.new(kind)
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def write(path,obj):
    with path.open('x') as f:json.dump(obj,f,indent=2,allow_nan=False)
def finite_quant(a):
    a=np.asarray(a,float);a=a[np.isfinite(a)]
    return {'n':len(a),'min_p16_median_p84_max':np.percentile(a,[0,16,50,84,100]).tolist() if len(a) else None}
def table(z,member):
    raw=z.read(member)
    return raw,pd.read_csv(io.BytesIO(raw),sep='\t')
def evo(z,archive,chem,mh,out):
    member=f'flameskimmer_evolution_tables/{chem}/mh{mh}_co1.0.txt'
    raw,t=table(z,member)
    if list(t.columns)!=EVO_HEADER:raise ValueError('unexpected evolution schema '+str(t.columns))
    if not np.isfinite(t.to_numpy(float)).all():raise ValueError('nonfinite evolution data')
    c=pd.DataFrame({'mass_msun':t['Mass/Mjup']*cp.MJ_MSUN,'age_gyr':t['Age/Gyr'],'teff_K':t['Teff'],'radius_rjup':t['Radius/Rjup'],'logg_cgs':t['log(g)']})
    # Independent gravity and Stefan-Boltzmann checks; report rounded table
    # residuals rather than silently replacing the published data.
    g=np.log10(cp.G*c.mass_msun*cp.MSUN_G/(c.radius_rjup*cp.RJ_CM)**2)
    L=np.log10(4*np.pi*(c.radius_rjup*cp.RJ_CM)**2*5.670374419e-5*c.teff_K**4/3.828e33)
    report={'member':member,'member_sha256':digest(raw),'rows':len(t),'gravity_delta_dex':finite_quant(g-c.logg_cgs),'luminosity_delta_dex':finite_quant(L-t['log(L/Lsun)']),'mass_MJ':finite_quant(t['Mass/Mjup']),'age_Gyr':finite_quant(t['Age/Gyr']),'Teff_K':finite_quant(t['Teff']),'radius_RJ':finite_quant(t['Radius/Rjup']),'mass_tracks':[]}
    for m,q in t.groupby('Mass/Mjup',sort=True):
        q=q.sort_values('Age/Gyr')
        report['mass_tracks'].append({'mass_MJ':float(m),'n':len(q),'min_age_Gyr':float(q['Age/Gyr'].min()),'max_age_Gyr':float(q['Age/Gyr'].max()),'first_Teff_K':float(q['Teff'].iloc[0]),'last_Teff_K':float(q['Teff'].iloc[-1]),'duplicate_ages':int(q['Age/Gyr'].duplicated().sum())})
    csv=out/'tracks.csv'
    c.to_csv(csv,index=False,float_format='%.17g')
    prov={'canonical_schema_verified':True,'source_files':[{'archive':str(archive),'member':member,'member_sha256':digest(raw)}],'units':{'mass':'Mjup converted to Msun','age':'Gyr','temperature':'K','radius':'Rjup','gravity':'log10 cm/s2'},'composition':{'chemistry':chem,'mh':float(mh),'C/O_relative_solar':1.0},'canonical_sha256':file_hash(csv),'release':'https://doi.org/10.5281/zenodo.20030439','validation':'Exact local release header and tutorial units; original rows retained, no extrapolation.'}
    write(out/'provenance.json',prov)
    write(out/'track_support.json',report)
    return report

def photo(z,chem,mh,out):
    base=f'flame_skimmer_publication/{chem}/JWST/mh{mh}_co1.0'
    fb,f=table(z,base+'_flux.txt');mb,m=table(z,base+'_mag.txt')
    keys=['Teff','log(g)']+(['log(kzz)'] if chem=='deq' else [])
    meta=['Mass/Mjup','Radius/Rjup','Age/Gyr','log(L/Lsun)']
    needed=keys+meta+BANDS
    if not set(needed)<=set(f.columns) or not set(needed)<=set(m.columns):raise ValueError('JWST schema mismatch')
    if f.duplicated(keys).any() or m.duplicated(keys).any():raise ValueError('duplicate atmosphere keys')
    q=f[needed].merge(m[needed],on=keys,how='outer',suffixes=('_flux','_mag'),validate='one_to_one',indicator=True)
    if not (q['_merge']=='both').all():raise ValueError('flux and magnitude grids do not match')
    # Compare table physical metadata to each other and physical gravity;
    # some values are placeholders outside supported cooling-grid inversion.
    md={}
    for k in meta:
        a=q[k+'_flux'].to_numpy(float);b=q[k+'_mag'].to_numpy(float)
        md[k]={'exact_equal_including_nan':bool(np.array_equal(a,b,equal_nan=True)),'finite_rows':int(np.isfinite(a).sum())}
    mass=q['Mass/Mjup_flux'].to_numpy(float);rad=q['Radius/Rjup_flux'].to_numpy(float)
    with np.errstate(divide='ignore',invalid='ignore'):
        g=np.log10(cp.G*mass*cp.MJ_MSUN*cp.MSUN_G/(rad*cp.RJ_CM)**2)
    cold=(q['Teff']>=50)&(q['Teff']<300)
    report={'chemistry':chem,'mh':float(mh),'flux_member':base+'_flux.txt','mag_member':base+'_mag.txt','flux_sha256':digest(fb),'mag_sha256':digest(mb),'rows':len(q),'cold_rows':int(cold.sum()),'Teff_values':sorted(q['Teff'].unique().tolist()),'logg_values':sorted(q['log(g)'].unique().tolist()),'logkzz_values':sorted(q['log(kzz)'].unique().tolist()) if chem=='deq' else None,'metadata_comparison':md,'gravity_difference_dex':finite_quant(g-q['log(g)']),'cold_gravity_difference_dex':finite_quant((g-q['log(g)'])[cold]),'bands':{},'status':'RAW_PHOTOMETRY_AUDIT_NOT_AB_CALIBRATION'}
    for b in BANDS:
        F=q[b+'_flux'].to_numpy(float);M=q[b+'_mag'].to_numpy(float)
        valid=np.isfinite(F)&(F>0)&np.isfinite(M)&np.isfinite(rad)&(rad>0)
        zero=np.full(len(F),np.nan)
        zero[valid]=np.log10(F[valid])+.4*M[valid]
        # For a fixed flux zero point, this must be constant if the flux
        # includes the same radius as the magnitude. If flux is at surface,
        # adding 2 log10(radius) should make it constant. Neither test alone
        # establishes AB/Vega nor the physical unit of F.
        rzero=np.full(len(F),np.nan);rzero[valid]=zero[valid]+2*np.log10(rad[valid])
        report['bands'][b]={'valid_positive_flux_and_mag':int(valid.sum()),'invalid_cold_rows':int((cold&~valid).sum()),'log10_flux_plus_0p4mag':finite_quant(zero),'log10_flux_plus_0p4mag_plus_2log10R':finite_quant(rzero),'cold_log10_flux_plus_0p4mag':finite_quant(zero[cold]),'cold_mag':finite_quant(M[cold]),'cold_flux':finite_quant(F[cold])}
    # Retain full exact key + four-band data for later calibrated conversion.
    q.drop(columns=['_merge']).to_csv(out/'jwst_flux_mag_pairs.csv',index=False,float_format='%.17g')
    write(out/'photometry_audit.json',report)
    return report

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--flame',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--nodes',type=int,default=512)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    ez=a.flame/'evolution_tables.zip';pz=a.flame/'photometry_tables.zip'
    expected={'evolution_tables.zip':'6a45d37e431b665054a1eefeddc14cb0','photometry_tables.zip':'1a14aec657747413f3a33a65d1aec604'}
    files={}
    for f in (ez,pz):
        md5=file_hash(f,'md5');files[f.name]={'path':str(f),'md5':md5,'official_md5':expected[f.name],'sha256':file_hash(f),'bytes':f.stat().st_size}
        if md5!=expected[f.name]:raise ValueError('local release does not match published archive MD5: '+str(f))
    report={'status':'DENSITY_SYNTHESIS_AND_RAW_PHOTOMETRY_AUDIT','archives':files,'families':{},'note':'No AB flux, selection-matched count or physical metallicity prior adopted. Each chemistry/metallicity normalized independently for sensitivity, not added together.'}
    nb=a.flame/'Using Flame Skimmer.ipynb'
    notebook=json.loads(nb.read_text())
    report['official_notebook']={'sha256':file_hash(nb),'cells':[{'index':i,'source':''.join(c.get('source',[]))} for i,c in enumerate(notebook['cells']) if i>=20 or i in (3,4,5,6,7,8,9,10)]}
    # All six families with identical IMF and age scenarios. Each is a separate
    # sensitivity, not a separate additive population.
    with zipfile.ZipFile(ez) as e,zipfile.ZipFile(pz) as z:
        for chem in ('deq','eq'):
            for mh in METALS:
                key=f'{chem}_mh{mh}';d=a.out/key;d.mkdir()
                print('FAMILY',key,flush=True)
                family={}
                try:
                    family['tracks']=evo(e,ez,chem,mh,d)
                except Exception as exc:
                    family['prepare_error']=repr(exc);report['families'][key]=family;continue
                try:
                    family['photometry']=photo(z,chem,mh,d)
                except Exception as exc:
                    family['photometry_error']=repr(exc)
                cmd=[sys.executable,str(Path(cp.__file__).resolve()),'--tracks',str(d/'tracks.csv'),'--provenance',str(d/'provenance.json'),'--out',str(d/'density'),'--nodes',str(a.nodes)]
                with (d/'density_run.log').open('x') as log:
                    run=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=False)
                family['density_exit_code']=run.returncode
                den=d/'density/cold_population_density.json'
                if den.exists():family['density']=json.loads(den.read_text())
                else:family['density_log_tail']=(d/'density_run.log').read_text()[-5000:]
                report['families'][key]=family
                print('FINISHED',key,'density exit',run.returncode,flush=True)
    write(a.out/'cold_flame_results.json',report)
    print('DONE',a.out,flush=True)
    if any(v.get('density_exit_code')!=0 for v in report['families'].values()):print('One or more density families unsupported; inspect report; no silent fallback.',flush=True)

if __name__=='__main__':main()
