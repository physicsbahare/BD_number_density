"""Three independent cold-model benchmarks. No survey mosaic or new injection.
Observed WISE 0855 PRISM (CDS J/AJ/167/5), matched Elf Owl/Flame Skimmer
surface fluxes, and Lacy/Burrows clear/thin/thick NEQ spectra.
Run blocks independently; record any failures and never substitute a model.
"""
import argparse,hashlib,io,json,os,re,tarfile,urllib.request,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from cold_photometry_calibration import profile,synth,RJ,PC
from cold_physical_volumes import GRID,F25,F27,vol_functions,volume_weights,validate_calibration
from bds_selection import measured_selection

BANDS=['F115W','F150W','F277W','F444W']
DIST=2.278
DIST_ERR=.012
CDS='https://cdsarc.cds.unistra.fr/ftp/J/AJ/167/5/fig3.dat'
ENZO='https://raw.githubusercontent.com/onnalininn/Evaluator-of-Nearby-dwarf-stars-in-high-Z-photometrically-selected-Objects-ENZO/3399b7598ccb56feca05f1f6b82e4051e1e1c6b0/data_set/Elf_Owl_photometry/'
CLOUDS={
 'clear-neq':'0b34a058e70c0439ddba7bac562008f6ffa4cb23ad2bba89992f316c83b151de',
 'cloudy-thin-neq':'86b9b06ee00d581c21e5c58049b3e23fb54b0ccb040ac30213ad68e744ad4d32',
 'cloudy-thick-neq':'9a6ed906a41e88ef17fccab792f7bac5eb487c698da9c31d33b044c7d4cf17b0'}
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for c in iter(lambda:f.read(1024*1024),b''):h.update(c)
    return h.hexdigest()
def download(url,p,maximum,checksum=None):
    if p.exists():
        if checksum and sha(p)!=checksum:raise ValueError('cached checksum mismatch '+str(p))
        return p
    p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+'.partial')
    try:
        with urllib.request.urlopen(url,timeout=90) as r,tmp.open('wb') as f:
            n=0
            for c in iter(lambda:r.read(1024*1024),b''):
                n+=len(c)
                if n>maximum:raise ValueError('download exceeds explicit size limit')
                f.write(c)
        if checksum and sha(tmp)!=checksum:raise ValueError('download checksum mismatch')
        os.replace(tmp,p)
    finally:
        if tmp.exists():tmp.unlink()
    return p

def band_weights(w,valid,wf,tr):
    # Integrate photon-weighted Fnu with piecewise-linear interpolation
    # on adjacent measured samples. No interpolation across missing flux.
    # Split at all filter knots and use 4-node Gauss quadrature.
    nodes,gw=np.polynomial.legendre.leggauss(4)
    def integral(a,b):
        x=(a+b)/2+(b-a)/2*nodes
        return x,np.interp(x,wf,tr,left=0,right=0)/x*gw*(b-a)/2
    den=sum(integral(a,b)[1].sum() for a,b in zip(wf[:-1],wf[1:]))
    coeff=np.zeros(len(w))
    for i,(a,b) in enumerate(zip(w[:-1],w[1:])):
        if not(valid[i] and valid[i+1]) or b<=wf[0] or a>=wf[-1]:continue
        lo=max(a,wf[0]);hi=min(b,wf[-1])
        knots=np.r_[lo,wf[(wf>lo)&(wf<hi)],hi]
        for x0,x1 in zip(knots[:-1],knots[1:]):
            x,q=integral(x0,x1);t=(x-a)/(b-a)
            coeff[i]+=np.sum(q*(1-t));coeff[i+1]+=np.sum(q*t)
    covered=coeff.sum()/den
    return coeff/max(coeff.sum(),1e-300),float(covered)

def metrics(F,r,lookup=None):
    F=np.asarray(F,float)
    if F.shape!=(4,) or not np.isfinite(F).all() or np.any(F<=0):return None
    ratio=F/F[3]
    d25=10*np.sqrt(F[3]/F25);d27=d25*10**.4
    v=lookup or vol_functions(max(1.,d27))
    mag=31.4-2.5*np.log10(F)
    W=volume_weights(np.array([d25]),v,27.,20.)[0]
    p=np.zeros(len(GRID));zero=p.copy()
    for j,m in enumerate(GRID):
        f=10**((31.4-m)/2.5)
        good=r['matched'][:,j]&r['quality'][:,j]
        C=r['cor'][:,j,None]
        a=r['f0'][:,j]+f*ratio*r['slope'][:,j]
        a[:,3]=r['f444'][:,j]
        err=r['err'][:,j]*C*r['corr'][:,j]
        p[j]=measured_selection(a*C,err,good).mean()
        a[:,0]=r['f0'][:,j,0]
        zero[j]=measured_selection(a*C,err,good).mean()
    parent=v(np.array([d27]))[0];selected=p@W
    return {'flux_10pc_njy':F.tolist(),'absolute_AB':mag.tolist(),'colors_115_277_444':[float(mag[0]-mag[2]),float(mag[2]-mag[3]),float(mag[0]-mag[3])],'reach_m27_pc':float(d27),'reach_F115W_2sigma_pc':float(10*np.sqrt(F[0]/(2*18.771))),'parent_effective_volume_pc3_by_component':parent.tolist(),'selected_effective_volume_pc3_by_component':selected.tolist(),'selected_volume_fraction':float(selected.sum()/parent.sum()),'zero_blue_effective_volume_pc3':float((zero@W).sum()),'bright_m20_allpass_volume_pc3':float(v(np.array([d25*.1])).sum()),'response_domain':'true m20–27; no saturation, no extrapolation'}

def retrieve_wise(a):
    """Fetch exact published PRISM table via VizieR, with unit/row validation."""
    import astropy.units as u
    from urllib.parse import urlencode
    attempts=[]
    def parse_xml(p):
        # VOTable FIELD IDs need not equal the catalogue column names.
        # Inspect all tables and explicitly preserve the published names.
        from astropy.io.votable import parse
        doc=parse(str(p))
        schemas=[];matches=[]
        for node in doc.iter_tables():
            t=node.to_table(use_names_over_ids=True)
            schemas.append({'id':node.ID,'name':node.name,'rows':len(t),'columns':t.colnames,'units':[str(t[k].unit) for k in t.colnames]})
            if len(t)==953 and {'Wave','Flux','e_Flux'}<=set(t.colnames):
                matches.append(t)
        if len(matches)!=1:
            raise ValueError('expected exactly one 953-row PRISM table: '+json.dumps(schemas,default=str))
        t=matches[0];cols=[]
        for k,unit in [('Wave',u.um),('Flux',u.Jy),('e_Flux',u.Jy)]:
            c=t[k]
            if c.unit is None:raise ValueError('missing unit '+k)
            v=np.ma.asarray(c,dtype=float).filled(np.nan)
            cols.append((v*c.unit).to_value(unit))
        return np.column_stack(cols)
    def parse_fixed(p):
        def number(s):
            try:return float(s.strip())
            except ValueError:return np.nan
        return np.array([[number(line[:9]),number(line[10:22]),number(line[23:34])] for line in p.read_text().splitlines() if line.strip()])
    def check(rows):
        if rows.shape!=(953,3) or not np.isfinite(rows[:,0]).all() or len(np.unique(rows[:,0]))!=953:
            raise ValueError('unexpected CDS schema/row count/wavelengths')
        if not (.5<rows[:,0].min()<1.5 and 4.8<rows[:,0].max()<6.):
            raise ValueError('unexpected wavelength range')
        if not np.any(np.isfinite(rows[:,1])):raise ValueError('no observed flux')
        return rows
    if a.wise_file is not None:
        p=a.wise_file
        rows=check(parse_xml(p) if p.suffix.lower() in ('.xml','.vot','.votable') else parse_fixed(p))
        return rows,p,'user-provided published PRISM table',attempts
    # Try the previously downloaded Harvard response first, with corrected
    # FIELD name handling. New queries get distinct cache names.
    cached=a.cache/'wise0855_fig3_vizier.cfa.harvard.edu.xml'
    if cached.is_file():
        try:return check(parse_xml(cached)),cached,'cached Harvard VizieR PRISM response',attempts
        except Exception as e:attempts.append({'path':str(cached),'error':repr(e)})
    params=urlencode({'-source':'J/AJ/167/5/fig3','-out.all':'1','-out.max':'10000'})
    for host in ('vizier.cfa.harvard.edu','vizier.unistra.fr','vizier.cds.unistra.fr'):
        url='https://'+host+'/viz-bin/asu-xml?'+params
        p=a.cache/('wise0855_fig3_all_'+host+'.xml')
        try:
            download(url,p,4*1024*1024)
            return check(parse_xml(p)),p,url,attempts
        except Exception as e:
            attempts.append({'url':url,'error':repr(e)})
    # Independent table-access protocol, not another fixed-width mirror.
    tap='https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?'+urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'votable','MAXREC':'10000','QUERY':'SELECT * FROM "J/AJ/167/5/fig3"'})
    p=a.cache/'wise0855_fig3_tap.xml'
    try:
        download(tap,p,4*1024*1024)
        return check(parse_xml(p)),p,tap,attempts
    except Exception as e:attempts.append({'url':tap,'error':repr(e)})
    for url in (CDS,'https://cdsarc.cds.unistra.fr/ftp/cats/J/AJ/167/5/fig3.dat','https://cdsarc.u-strasbg.fr/ftp/J/AJ/167/5/fig3.dat'):
        p=a.cache/'wise0855_fig3.dat'
        try:
            download(url,p,1024*1024)
            return check(parse_fixed(p)),p,url,attempts
        except Exception as e:attempts.append({'url':url,'error':repr(e)})
    raise RuntimeError('All published PRISM retrieval routes failed: '+json.dumps(attempts))

def observed(a,filters,r):
    rows,path,source,attempts=retrieve_wise(a)
    rows=rows[np.argsort(rows[:,0])];w=rows[:,0]*1e-4
    if np.any(np.diff(w)<=0):raise ValueError('nonunique wavelengths')
    F=rows[:,1];E=rows[:,2];valid=np.isfinite(F)&np.isfinite(E)&(E>=0)
    result={'source':source,'retrieval_attempts':attempts,'sha256':sha(path),'n':len(w),'distance_pc':DIST,'distance_error_pc':DIST_ERR,'bands':{},'notes':'Independent-sample error only; spectral covariance, calibration and variability not included. Band integration excludes missing sample intervals. No negative flux clipping; no bandpass extrapolation.'}
    obs=[];errors=[]
    for b in BANDS:
        weights,cov=band_weights(w,valid,*filters[b])
        f=float(weights@np.where(valid,F,0));e=float(np.linalg.norm(weights*np.where(valid,E,0)))
        ok=cov>=.99 and f>0
        result['bands'][b]={'coverage_fraction':cov,'covered_band_flux_Jy':f,'diagonal_error_Jy':e,'accepted_as_full_band':bool(ok),'AB':float(-2.5*np.log10(f/3631)) if ok else None}
        obs.append(f if ok else np.nan);errors.append(e if ok else np.nan)
    obs=np.array(obs);errors=np.array(errors)
    np.savez_compressed(a.out/'wise0855_photometry.npz',bands=BANDS,flux_Jy=obs,diagonal_error_Jy=errors,distance_pc=DIST)
    result['template']=metrics(obs*1e9*(DIST/10)**2,r)
    return result,obs,errors

def flame_rows(a):
    p=a.flame/'photometry_tables.zip'
    if sha(p)!='4ef41b43028e4fae91c3a74ed98d372f3e6c2d9229c22531088b7f85abd44ed3':raise ValueError('unverified Flame release')
    frames=[]
    with zipfile.ZipFile(p) as z:
        for mh in (0.,-.5,-1.):
            for chem in ('eq','deq'):
                name=f'flame_skimmer_publication/{chem}/JWST/mh{mh:+.1f}_co1.0_flux.txt'
                d=pd.read_csv(io.BytesIO(z.read(name)),sep='\t')
                d=d[(d.Teff>=200)&(d.Teff<=450)].copy()
                d['mh']=mh;d['chem']=chem
                if chem=='eq':d['log(kzz)']=np.nan
                for b in BANDS:d[b]=d[b]*1e6/d['Radius/Rjup']**2
                frames.append(d)
    d=pd.concat(frames,ignore_index=True)
    if not np.isfinite(d[BANDS].to_numpy()).all() or (d[BANDS]<=0).any().any():raise ValueError('bad Flame photometry')
    return d

def compare_obs(F,obs,E):
    # F at 10pc, 1RJ. Normalize to observed F444W only to separate shape
    # from radius. This is a colour diagnostic, not an atmospheric retrieval.
    good=np.isfinite(obs)&(obs>0)
    if not good[3] or not np.any(good[:3]) or not np.isfinite(F).all() or np.any(F<=0):return {}
    pred=F*1e-9*(10/DIST)**2
    R=np.sqrt(obs[3]/pred[3]);res=np.full(4,np.nan)
    res[good]=-2.5*np.log10(pred[good]*R**2/obs[good])
    return {'F444W_scaled_radius_RJ':float(R),'radius_distance_only_sd_RJ':float(R*DIST_ERR/DIST),'delta_AB_after_F444W_scaling':[float(x) if np.isfinite(x) else None for x in res],'blue_bands_used':[b for b,v in zip(BANDS[:3],good[:3]) if v],'blue_color_rms_mag':float(np.sqrt(np.mean(res[:3][good[:3]]**2)))}

def elf_file(a,mh):
    name=f'flux_zp25_JWST_m{mh:+.1f}.dat'
    candidates=[a.models/name]
    if mh<0:candidates.append(a.models/('elfowl_minus05.tsv' if mh==-.5 else 'elfowl_minus10.tsv'))
    for p in candidates:
        if p.is_file():return p
    return download(ENZO+name,a.cache/name,10*1024*1024)
def elf_compare(a,fs,r):
    out=[];sources=[]
    # Exact matched Teff/metallicity/Kzz and C/O=1 times solar.
    # Elf gravity is calculated from rounded m/s2 filename; align nominal
    # quarter-dex grid (max .035 dex), not arbitrary nearest model.
    for mh in (0.,-.5,-1.):
        path=elf_file(a,mh)
        raw=path.read_bytes()
        git_hash=hashlib.sha1(('blob '+str(len(raw))+'\0').encode()+raw).hexdigest()
        expected={0.:'7f77a5d810a051f19da3864a21467961c422c199',-.5:'e81a574b1b6ee21b59a8fafcf5a135d32eccff1f',-1.:'c16358a512c4c3d6670e01a905d24b7f3481ff99'}[mh]
        if git_hash!=expected:raise ValueError('Elf Owl source blob mismatch '+str(path))
        sources.append({'path':str(path),'sha256':sha(path),'git_blob':git_hash})
        d=pd.read_csv(path,sep='\t')
        d=d[(d.Teff>=275)&(d.Teff<=450)&np.isclose(d.cto,1)&np.isclose(d.mh,mh)].copy()
        d['g_node']=np.rint(d.logg*4)/4
        if np.max(abs(d.logg-d.g_node))>.035:raise ValueError('unmatched gravity precision')
        if d.duplicated(['Teff','g_node','logkzz']).any():raise ValueError('ambiguous Elf Owl rows')
        for _,e in d.iterrows():
            q=fs[(fs.chem=='deq')&(fs.mh==mh)&(fs.Teff==e.Teff)&np.isclose(fs['log(g)'],e.g_node)&(fs['log(kzz)']==e.logkzz)]
            if len(q)!=1:continue
            f=q.iloc[0][BANDS].to_numpy(float)
            # Previously validated ENZO convention: d25^2=flux_zp25*R_pc^2.
            # For common radius 1RJ, remove model evolutionary radius.
            ef=e[['f_'+b for b in BANDS]].to_numpy(float)*F25*(RJ/PC/10)**2
            if not np.isfinite(ef).all() or np.any(ef<=0):raise ValueError('bad Elf flux')
            x=metrics(ef,r);y=metrics(f,r)
            out.append({'Teff':float(e.Teff),'logg_nominal':float(e.g_node),'mh':mh,'logkzz':float(e.logkzz),'Elf_name':e['name'],'Elf_PH3_label':str(e.PH3),'Elf_original_radius_RJ':float(e.Radius_pc*PC/RJ),'Elf':x,'Flame':y,'Flame_minus_Elf_AB':(-2.5*np.log10(f/ef)).tolist(),'F444W_flux_ratio':float(f[3]/ef[3])})
    if not out:raise ValueError('zero exactly matched overlap rows')
    return {'sources':sources,'matched_rows':len(out),'rows':out,'note':'Common radius 1RJ; same T/g/mh/C/O/Kzz, different opacity/chemistry including PH3. This is an inter-grid systematic, not a direct measurement or recalibration of the warm population.'}

def lacy_models(a,filters,r,obs,E):
    records={};archive_info={}
    for tag,checksum in CLOUDS.items():
        label='lacy2023-'+tag
        p=a.cloud_cache/(label+'.tgz')
        if not p.exists() and not a.download_clouds:raise FileNotFoundError(str(p)+' (enable --download-clouds to obtain only these three compact archives)')
        p=download('https://home.strw.leidenuniv.nl/~stolker/species/'+label+'.tgz',p,200*1024**2,checksum)
        archive_info[tag]={'path':str(p),'sha256':sha(p),'source':'species mirror, Lacy & Burrows (2023), ApJ 950,8'}
        found={}
        # Direct archive read, no extraction to disk. Species file format:
        # wavelength um, surface F_lambda W m^-2 um^-1 (data loader).
        with tarfile.open(p,'r:gz') as tar:
            for m in tar:
                if not m.isfile():continue
                path=Path(m.name)
                if path.suffix not in ('.dat','.npy'):continue
                parts=path.stem.split('_')
                try:T,g,mh=[float(parts[parts.index(k)+1]) for k in ('teff','logg','feh')]
                except (ValueError,IndexError):continue
                if not 200<=T<=450 or not np.isclose(mh,0):continue
                if m.size>10*1024**2:raise ValueError('unexpected spectrum size')
                raw=tar.extractfile(m).read()
                d=np.load(io.BytesIO(raw),allow_pickle=False) if path.suffix=='.npy' else np.loadtxt(io.BytesIO(raw))
                if d.ndim!=2 or d.shape[1]!=2 or not np.isfinite(d).all():raise ValueError('bad Lacy spectrum schema')
                d=d[np.argsort(d[:,0])];w,fl=d.T
                if np.any(np.diff(w)<=0):raise ValueError('nonunique model wavelengths')
                # bolometric surface flux W/m2 compared with sigma T^4.
                # Finite 0.4–300 um grid covers essentially all flux here.
                bol=float(trapezoid(fl,w)/(5.670374419e-8*T**4))
                if not .8<=bol<=1.2:raise ValueError(f'bolometric/unit check {path}: {bol}')
                # 1 W/m2/um = 1e7 erg/s/cm2/cm.
                F=np.array([synth(w*1e-4,fl*1e7,*filters[b]) for b in BANDS])*(RJ/(10*PC))**2*1e9
                key=(T,g,mh)
                if key in found:raise ValueError('duplicate Lacy model key')
                found[key]={'member':m.name,'bolometric_ratio':bol,'metrics':metrics(F,r),'WISE0855':compare_obs(F,obs,E)}
        if not found:raise ValueError('no parsed Lacy models '+tag)
        records[tag]=found
        print('LACY',tag,len(found),flush=True)
    keys=sorted(set.intersection(*(set(v) for v in records.values())))
    if not keys:raise ValueError('no matched clear/thin/thick Lacy models')
    rows=[]
    for key in keys:
        row={'Teff':key[0],'logg':key[1],'mh':key[2]}
        for tag in records:row[tag]=records[tag][key]
        clear=np.array(row['clear-neq']['metrics']['flux_10pc_njy'])
        for tag in ('cloudy-thin-neq','cloudy-thick-neq'):
            f=np.array(row[tag]['metrics']['flux_10pc_njy'])
            row[tag]['cloud_minus_clear_AB']=(-2.5*np.log10(f/clear)).tolist()
        rows.append(row)
    return {'archives':archive_info,'matched_rows':len(rows),'available_rows':{k:len(v) for k,v in records.items()},'rows':rows,'note':'Matched T,g,solar metallicity, NEQ model family, common 1RJ. No assumed equivalence of Lacy mixing to a specific Flame Kzz. No cloud population prior or extrapolation below 200 K.'}

def selftest():
    wf=np.linspace(1.,2.,101);tr=np.sin(np.linspace(0,np.pi,101))**2
    w=np.linspace(.9,2.1,121);valid=np.ones(len(w),bool)
    W,cov=band_weights(w,valid,wf,tr)
    assert abs(cov-1)<1e-10 and abs(W.sum()-1)<1e-12
    assert abs(W@np.full(len(w),3.)-3)<1e-12
    valid[(w>1.4)&(w<1.6)]=False
    _,bad=band_weights(w,valid,wf,tr)
    assert bad<.99
    F=np.array([1.,2.,3.,4.])*1e6
    obs=F*1e-9*(10/DIST)**2*1.2**2
    q=compare_obs(F,obs,np.ones(4))
    assert abs(q['F444W_scaled_radius_RJ']-1.2)<1e-12
    assert q['blue_color_rms_mag']<1e-12
    obs[0]=np.nan;q=compare_obs(F,obs,np.ones(4))
    assert q['delta_AB_after_F444W_scaling'][0] is None
    print('PASS flat-Fnu band integration, missing throughput and radius/color diagnostic',flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true')
    for k in ['flame','calibration','filter-cache','response','models','cache','cloud-cache','out']:p.add_argument('--'+k,type=Path)
    p.add_argument('--download-clouds',action='store_true')
    p.add_argument('--wise-only',action='store_true',help='Run only observed and Flame color comparison; preserve other run outputs')
    p.add_argument('--wise-file',type=Path,help='Optional locally downloaded exact CDS PRISM fixed-width or VOTable file')
    a=p.parse_args()
    if a.self_test:selftest();return
    required=['flame','calibration','filter_cache','response','cache','out']+([] if a.wise_only else ['models','cloud_cache'])
    if not all(getattr(a,k) for k in required):p.error('missing required path arguments')
    selftest()
    a.out.mkdir(parents=True,exist_ok=False)
    a.cache.mkdir(parents=True,exist_ok=True)
    if a.cloud_cache is not None:a.cloud_cache.mkdir(parents=True,exist_ok=True)
    val=validate_calibration(a.calibration)
    if sha(a.response)!='a115abb6b348ebde95f1dafa602320bbe5e28dfcb6fa32bfefa8a7cd85c9ded9':raise ValueError('response library hash differs from verified cold run')
    with np.load(a.response,allow_pickle=False) as z:r={k:z[k] for k in z.files}
    if len(r['xy'])!=512 or len(np.unique(r['xy'],axis=0))!=512 or not np.array_equal(r['grid'],GRID):raise ValueError('unexpected response library')
    filters={};info={}
    prior=json.loads(a.calibration.read_text())
    for b in BANDS:
        w,t,meta=profile(b,a.filter_cache)
        if meta['sha256']!=prior['filters'][b]['sha256']:raise ValueError('filter hash differs from validated calibration: '+b)
        filters[b]=(w,t);info[b]=meta
    result={'status':'BENCHMARKS_NOT_POPULATION_RECALIBRATION','calibration':val,'response_sha256':sha(a.response),'filters':info,'errors':{}}
    fs=flame_rows(a)
    result['limitations']='All model comparisons at common 1RJ, no population reweighting. WISE template at observed absolute luminosity, not 1RJ. Model ranking uses colors normalized in F444W and is not an atmospheric retrieval. At least 99% filter throughput coverage required; if missing blue bands, report partial color comparison and no full selection prediction. No spectral covariance or variability model.'
    obs=np.full(4,np.nan);E=obs.copy()
    try:
        result['WISE0855'],obs,E=observed(a,filters,r)
        print('WISE0855 COMPLETE',flush=True)
    except Exception as e:result['errors']['WISE0855']=repr(e)
    # Compare all Flame 250–300 K rows to the observed four-band template.
    if np.isfinite(obs[3]) and obs[3]>0 and np.any(np.isfinite(obs[:3])&(obs[:3]>0)):
        out=[]
        for _,q in fs[(fs.Teff>=250)&(fs.Teff<=300)].iterrows():
            F=q[BANDS].to_numpy(float)
            out.append({'Teff':float(q.Teff),'logg':float(q['log(g)']),'mh':float(q.mh),'chem':q.chem,'logkzz':float(q['log(kzz)']) if q.chem=='deq' else None,**compare_obs(F,obs,E)})
        result['WISE0855_Flame_color_comparison']=sorted(out,key=lambda x:x['blue_color_rms_mag'])
    (a.out/'cold_benchmarks.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    if a.wise_only:
        print('WISE ONLY DONE',a.out,'errors',result['errors'],flush=True)
        return
    for key,fun in [('Elf_overlap',lambda:elf_compare(a,fs,r)),('water_clouds',lambda:lacy_models(a,filters,r,obs,E))]:
        try:result[key]=fun();print(key,'COMPLETE',flush=True)
        except Exception as e:result['errors'][key]=repr(e);print(key,'FAILED',repr(e),flush=True)
        (a.out/'cold_benchmarks.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print('DONE',a.out,'errors',result['errors'],flush=True)

if __name__=='__main__':main()
