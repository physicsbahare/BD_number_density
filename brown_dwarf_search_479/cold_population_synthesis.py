"""Sub-300 K population synthesis, independent of the frozen warm prediction.

Input: verified canonical evolution CSV (one fixed composition/chemistry),
columns mass_msun,age_gyr,teff_K,radius_rjup. Optional logg_cgs for cross-check.
No extrapolation of cooling tracks or observed temperature densities.
Uses deterministic quadrature of dN/dM ~ M^-alpha and specified age prior.
Calibrate total local density amplitude to measured Kirkpatrick bins only.
Raghu et al. 2024 (ApJ 974,222) motivates IMF/low-mass sensitivity.
This is a new conditional model, not an exact reproduction of Raghu's simulation.
"""
import argparse, csv, hashlib, json
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator

MJ_MSUN=1.8981245973360505e27/1.988409870698051e30
RJ_CM=7.1492e9
G=6.67430e-8
MSUN_G=1.988409870698051e33
EDGES=np.r_[np.arange(50.,301.,50.),np.arange(450.,2251.,150.)]
RHO=np.array([.00309,.00420,.00310,.00199,.00158,.00138,.00212,.00104,.00078,.00072,.00048,.00081,.00036])
SIGMA=np.array([np.nan,.00067,.00037,.00031,.00027,.00026,.00030,.00023,.00019,.00019,.00016,.00019,np.nan])
# EDGES has five cold bins followed by thirteen historical bins.
assert len(EDGES)==19 and len(RHO)==13

def read_tracks(path):
    a=np.genfromtxt(path,delimiter=',',names=True,encoding='utf-8')
    fields=['mass_msun','age_gyr','teff_K','radius_rjup']
    if a.dtype.names is None or not set(fields)<=set(a.dtype.names):raise ValueError('canonical CSV fields required: '+str(fields))
    return {k:np.atleast_1d(a[k]).astype(float) for k in fields+(['logg_cgs'] if 'logg_cgs' in a.dtype.names else [])}

def validate_tracks(data):
    cols=['mass_msun','age_gyr','teff_K','radius_rjup']
    a=np.column_stack([data[k] for k in cols])
    if len(a)<4 or not np.isfinite(a).all() or np.any(a<=0):raise ValueError('invalid evolution values')
    if np.unique(a[:,:2],axis=0).shape[0]!=len(a):raise ValueError('duplicate mass-age rows: use one composition/chemistry')
    if np.any((a[:,0]>.2)|(a[:,1]>20)|(a[:,2]>10000)|(a[:,3]<.1)|(a[:,3]>10)):raise ValueError('unexpected units/values; verify source mapping')
    logg=np.log10(G*a[:,0]*MSUN_G/(a[:,3]*RJ_CM)**2)
    if 'logg_cgs' in data:
        delta=np.abs(logg-data['logg_cgs'])
        if not np.isfinite(delta).all() or np.max(delta)>.06:raise ValueError('tabulated gravity inconsistent with mass/radius (>.06 dex)')
    return np.unique(a[:,0])

def track_grid(data,mass,age):
    """Interpolate log T and radius versus log age along each mass track;
    interpolate between bracketing masses in log M. Fail on missing support.
    PCHIP versus linear-in-log-age interpolation tested independently later.
    """
    masses=validate_tracks(data)
    low,high=mass.min(),mass.max()
    if low<masses[0] or high>masses[-1]:raise ValueError('mass interval outside track support')
    l=max(0,np.searchsorted(masses,low,side='right')-1)
    h=min(len(masses),np.searchsorted(masses,high,side='left')+1)
    keys=masses[l:h];vals=[]
    for M in keys:
        ix=np.flatnonzero(data['mass_msun']==M)
        ix=ix[np.argsort(data['age_gyr'][ix])]
        t=data['age_gyr'][ix]
        if len(t)<2 or age.min()<t[0] or age.max()>t[-1]:raise ValueError(f'mass {M:g} lacks requested age support [{age.min():g},{age.max():g}] Gyr; available [{t.min():g},{t.max():g}]')
        arr=np.column_stack([data['teff_K'][ix],data['radius_rjup'][ix]])
        vals.append(PchipInterpolator(np.log(t),np.log(arr),axis=0,extrapolate=False)(np.log(age)))
    vals=np.array(vals)
    k=np.clip(np.searchsorted(keys,mass,side='right')-1,0,len(keys)-2)
    q=(np.log(mass)-np.log(keys[k]))/(np.log(keys[k+1])-np.log(keys[k]))
    y=np.exp((1-q[:,None,None])*vals[k]+q[:,None,None]*vals[k+1])
    if not np.isfinite(y).all():raise ValueError('unsupported interpolated cells')
    T,R=y[:,:,0],y[:,:,1]
    g=np.log10(G*mass[:,None]*MSUN_G/(R*RJ_CM)**2)
    return T,R,g

def quadrature(data,alpha,min_mj,age_min,age_max,n,age_prior='constant',max_msun=.075):
    # Exact cell integrals of the IMF; midpoint in log mass and log age
    # for mapping the continuous cells to tracks. Resolution convergence
    # is quantified by n and 2n, not by assuming exact bin boundaries.
    me=np.geomspace(min_mj*MJ_MSUN,max_msun,n+1)
    ae=np.geomspace(age_min,age_max,n+1)
    if me[0]>=me[-1] or age_min>=age_max:raise ValueError('invalid scenario domain')
    # Check endpoints, not merely quadrature midpoints.
    validate_tracks(data)
    track_grid(data,np.array([me[0],me[-1]]),np.array([ae[0],ae[-1]]))
    m=np.sqrt(me[:-1]*me[1:]);age=np.sqrt(ae[:-1]*ae[1:])
    if abs(alpha-1)<1e-12:wm=np.diff(np.log(me))
    else:wm=np.diff(me**(1-alpha))/(1-alpha)
    if age_prior=='constant':wa=np.diff(ae)
    elif age_prior=='old_weighted':
        # Illustrative smooth alternative: birthrate proportional to age.
        # Not the exact Raghu et al. late-burst functional form.
        wa=np.diff(ae**2)/2
    else:raise ValueError(age_prior)
    w=wm[:,None]*wa[None,:];w/=w.sum()
    T,R,g=track_grid(data,m,age)
    p=np.histogram(T,bins=EDGES,weights=w)[0]
    below=float(w[T<EDGES[0]].sum());above=float(w[T>EDGES[-1]].sum())
    # np.histogram includes rightmost endpoint, which is counted explicitly.
    if abs(p.sum()+below+above-1)>1e-10:raise RuntimeError('mass-age probability not conserved')
    return dict(mass=m,age=age,T=T,R=R,g=g,w=w,p=p,below50=below,above2250=above)

def normalize(q,fit_hi):
    p=q['p'][5:]
    # Fit only complete bins starting at 450 K, not 300–450/2100–2250.
    fit=np.isfinite(SIGMA)&(EDGES[5:-1]>=450)&(EDGES[6:]<=fit_hi)
    if fit.sum()<3 or np.any(p[fit]<=0):raise ValueError('insufficient model support in measured normalization bins')
    s=SIGMA[fit];f=p[fit];y=RHO[fit]
    denom=np.sum((f/s)**2);A=float(np.sum(f*y/s**2)/denom)
    Aerr=float(1/np.sqrt(denom))
    if A<=0:raise ValueError('nonpositive density scale')
    rho=A*q['p'];err=Aerr*q['p']
    chi=float(np.sum(((A*f-y)/s)**2))
    cold=[]
    for i in range(5):
        cold.append({'temperature_K':[float(EDGES[i]),float(EDGES[i+1])],'local_density_pc3':float(rho[i]),'normalization_only_sd_pc3':float(err[i]),'population_probability':float(q['p'][i])})
    return {'fit_bins_K':[[float(a),float(b)] for a,b in zip(EDGES[5:-1][fit],EDGES[6:][fit])],'density_amplitude_pc3':A,'amplitude_stat_sd_pc3':Aerr,'chi2':chi,'dof':int(fit.sum()-1),'reduced_chi2':chi/(fit.sum()-1),'cold_bins':cold,'cold_total_pc3':float(rho[:5].sum()),'below50_model_density_pc3':A*q['below50'],'above2250_model_density_pc3':A*q['above2250'],'warm_check':[{ 'temperature_K':[float(a),float(b)],'predicted_density_pc3':float(r),'observed_density_pc3':float(obs),'observed_sigma_pc3':float(s) if np.isfinite(s) else None,'lower_limit':bool(not np.isfinite(s))} for a,b,r,obs,s in zip(EDGES[5:-1],EDGES[6:],rho[5:],RHO,SIGMA)],'cold300_450_lower_limit_ratio':float(rho[5]/RHO[0])}

def selftest():
    # Toy analytic T(M,t), R(M,t). This tests interpolation and accounting,
    # not the physical accuracy of Flame Skimmer.
    m=np.geomspace(.0008,.08,40);a=np.geomspace(.005,12,42)
    M,A=np.meshgrid(m,a,indexing='ij')
    T=1000*(M/.02)**.55*A**(-.25)
    d={'mass_msun':M.ravel(),'age_gyr':A.ravel(),'teff_K':T.ravel(),'radius_rjup':np.ones(M.size)}
    q=quadrature(d,.5,3.,.1,10.,128)
    assert np.max(np.abs(q['T']/(1000*(q['mass'][:,None]/.02)**.55*q['age'][None,:]**(-.25))-1))<1e-11
    z=normalize(q,1050)
    assert z['cold_total_pc3']>=0 and z['dof']==3
    try:quadrature(d,.5,.01,.1,10.,32)
    except ValueError:pass
    else:raise AssertionError('out-of-domain mass silently extrapolated')
    print('PASS analytic cooling interpolation, probability conservation, normalization and extrapolation rejection')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true')
    p.add_argument('--tracks',type=Path)
    p.add_argument('--provenance',type=Path)
    p.add_argument('--out',type=Path)
    p.add_argument('--nodes',type=int,default=512)
    a=p.parse_args()
    if a.self_test:selftest();return
    if not all([a.tracks,a.provenance,a.out]):p.error('--tracks, --provenance and --out required')
    # The canonical conversion must be audited against the actual release.
    prov=json.loads(a.provenance.read_text())
    if prov.get('canonical_schema_verified') is not True or not prov.get('source_files') or not prov.get('units') or not prov.get('composition'):
        raise ValueError('verified canonical mapping/provenance required')
    digest=hashlib.sha256(a.tracks.read_bytes()).hexdigest()
    if prov.get('canonical_sha256')!=digest:raise ValueError('canonical CSV provenance hash mismatch')
    if a.nodes<128 or a.nodes>2048:raise ValueError('nodes must be 128..2048')
    d=read_tracks(a.tracks);masses=validate_tracks(d)
    a.out.mkdir(parents=True,exist_ok=False)
    scenarios=[('reference',.5,5.,.1,10.,'constant',1050)]
    scenarios += [(f'cutoff_{m:g}MJ',.5,m,.1,10.,'constant',1050) for m in (1.,3.,10.)]
    scenarios += [(f'alpha_{x:g}',x,5.,.1,10.,'constant',1050) for x in (.3,.6,.8)]
    scenarios += [('age_min_0p01',.5,5.,.01,10.,'constant',1050),('old_weighted',.5,5.,.1,10.,'old_weighted',1050),('normalization_1350',.5,5.,.1,10.,'constant',1350)]
    result={'status':'CONDITIONAL_LOCAL_DENSITY_SYNTHESIS_NOT_SURVEY_COUNT','canonical_tracks_sha256':digest,'provenance':prov,'track_mass_range_msun':[float(masses[0]),float(masses[-1])],'temperature_bins_K':EDGES.tolist(),'nodes_per_axis':[a.nodes,2*a.nodes],'scenarios':{},'assumptions':'One composition track family; reference alpha=.5, minimum mass 5 MJ, max .075 Msun, constant birthrate age .1-10 Gyr; alternatives illustrative. Fit measured complete bins by weighted least squares, ignore endpoint lower limits in fit. Errors on amplitude only; no model, age, IMF or binary uncertainty included. No extrapolation outside mass-age support. No photometric survey expectation computed here.'}
    for name,alpha,mmin,amin,amax,prior,hi in scenarios:
        params={'alpha':alpha,'minimum_mass_MJ':mmin,'maximum_mass_msun':.075,'age_Gyr':[amin,amax],'age_prior':prior,'normalization_upper_K':hi}
        try:
            coarse=quadrature(d,alpha,mmin,amin,amax,a.nodes,prior)
            fine=quadrature(d,alpha,mmin,amin,amax,2*a.nodes,prior)
            c=normalize(coarse,hi);f=normalize(fine,hi)
        except ValueError as e:
            result['scenarios'][name]={'parameters':params,'status':'UNSUPPORTED','reason':str(e)}
            print(name,'UNSUPPORTED',e,flush=True);continue
        err=np.array([r['local_density_pc3'] for r in f['cold_bins']])-np.array([r['local_density_pc3'] for r in c['cold_bins']])
        result['scenarios'][name]={'parameters':params,'status':'COMPUTED','fine':f,'coarse':c,'density_resolution_delta_pc3':err.tolist()}
        cold=(fine['T']>=50)&(fine['T']<300)
        ii,jj=np.nonzero(cold)
        # Keep joint mass-age-temperature-radius-gravity probability mass for
        # later atmosphere interpolation, not independent marginal averages.
        np.savez_compressed(a.out/(name+'_cold_cells.npz'),mass_msun=fine['mass'][ii],age_gyr=fine['age'][jj],teff_K=fine['T'][ii,jj],radius_rjup=fine['R'][ii,jj],logg_cgs=fine['g'][ii,jj],density_weight_pc3=fine['w'][ii,jj]*f['density_amplitude_pc3'])
        print(name,'rho50_300',f['cold_total_pc3'],'chi2/dof',f['reduced_chi2'],flush=True)
    with (a.out/'cold_population_density.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False)
    if result['scenarios']['reference']['status']!='COMPUTED':raise RuntimeError('reference unsupported; inspect report, no adopted density')
    print('DONE',a.out,flush=True)

if __name__=='__main__':main()
