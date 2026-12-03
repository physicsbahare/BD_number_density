"""Physical cold-cell photometry and effective-volume inputs.

Uses the validated mJy at 10 pc convention, removes published table radius
before interpolation, and restores physical evolutionary radius exactly once.
Keeps all density weights and reports missing atmosphere coverage. Computes
geometric F444W parent and an explicitly noiseless median-depth diagnostic.
Prepares compressed magnitude/colour integration weights for real-image replay.
No image I/O; no new model download. Cold counts do not replace warm counts.
"""
import argparse,hashlib,io,json,zipfile,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
from numpy.polynomial.legendre import leggauss
from scipy.integrate import cumulative_trapezoid, quad_vec
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.cosmosweb_counts import galactic_lb,disk_rho,halo_rho,local_component_densities

BANDS=['F115W','F150W','F277W','F444W']
EDGES=np.arange(50.,301.,50.)
GRID=np.array([12,14,16,18,19,20,21,22,23,24,24.5,25,25.5,26,26.25,26.5,26.75,27,27.25,27.5])
AREA=.5344869778178907
SIG=np.array([18.7710,15.4645,6.3305,7.1696])
F27=10**((31.4-27)/2.5)
F25=10**((31.4-25)/2.5)
ZP=31.4
CAL_HASH='690f5ab945d50566a9ecc51edc20338448ef00cdeb2cb5917a8c6a9541c4dfcf'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def bsum(b,w):return np.bincount(b,weights=w,minlength=5)
def vol_functions(maxd):
    # Dense quadrature of the cumulative volume for unit TOTAL local density,
    # partitioned exactly as warm model. Integrate both d^2 rho and its log-d
    # moment to integrate a piecewise-linear recovery curve in magnitude.
    l,b=galactic_lb();a,t,h=local_component_densities(1.)
    d=np.geomspace(min(1e-10,maxd*1e-12),maxd*1.01,100001)
    den=np.column_stack([disk_rho(d,l,b,a,2600.,187.),disk_rho(d,l,b,t,3600.,900.),halo_rho(d,l,b,h)])
    f=den*d[:,None]**2*AREA*(np.pi/180)**2
    # Add the tiny analytic local-density endpoint from zero to first node.
    c=np.array([a,t,h])*AREA*(np.pi/180)**2*d[0]**3/3
    V=cumulative_trapezoid(f,d,axis=0,initial=0)+c
    L=cumulative_trapezoid(f*np.log(d[:,None]),d,axis=0,initial=0)+c*(np.log(d[0])-1/3)
    def lookup(r,moment=False):
        r=np.asarray(r);x=np.maximum(r,d[0]);arr=L if moment else V
        out=np.stack([np.interp(np.log(x),np.log(d),arr[:,k]) for k in range(3)],axis=-1)
        if np.any(r>d[-1]):raise ValueError('distance outside quadrature')
        small=r<d[0]
        if np.any(small):
            rr=r[small];c0=np.array([a,t,h])*AREA*(np.pi/180)**2*rr[:,None]**3/3
            if moment:c0*= (np.log(np.maximum(rr,1e-300))[:,None]-1/3)
            out[small]=c0
        return out
    return lookup

def volume_weights(d25,lookup,upper,lower):
    """Linear recovery interpolation at GRID nodes, integral only [lower,upper].
    The very bright part below first modeled node is deliberately NOT extrapolated.
    """
    W=np.zeros((len(d25),len(GRID),3))
    for i,(lo,hi) in enumerate(zip(GRID[:-1],GRID[1:])):
        left=max(lo,lower);right=min(hi,upper)
        if right<=left:continue
        d0=d25*10**(.2*(left-25));d1=d25*10**(.2*(right-25))
        dv=lookup(d1)-lookup(d0);dl=lookup(d1,True)-lookup(d0,True)
        mom=(25-5*np.log10(d25))[:,None]*dv+5/np.log(10)*dl
        W[:,i]+=(hi*dv-mom)/(hi-lo);W[:,i+1]+=(mom-lo*dv)/(hi-lo)
    if W.size and np.min(W)<-1e-8*max(1.,W.max()):raise ValueError('negative volume weight')
    return np.maximum(W,0.)

def check_volume_basis():
    # Independent direct distance quadrature versus cumulative-moment basis.
    l,b=galactic_lb();a,t,h=local_component_densities(1.)
    def den(d):
        return np.array([disk_rho(d,l,b,a,2600.,187.),disk_rho(d,l,b,t,3600.,900.),halo_rho(d,l,b,h)])
    r=np.array([.001,1.,100.,500.])
    # Derive numerical lookup support from the farthest test model and
    # faintest tested magnitude, not a fixed distance cap.
    v=vol_functions(r.max()*10**(.2*(GRID.max()-25)))
    P=np.random.default_rng(479).uniform(0,1,len(GRID))
    for lower,upper in [(12,27),(20,27),(12,27.5)]:
        actual=np.einsum('nmc,m->nc',volume_weights(r,v,upper,lower),P)
        exact=[]
        for d25 in r:
            knots=d25*10**(.2*(GRID[(GRID>lower)&(GRID<upper)]-25))
            f=lambda d:den(d)*d*d*AREA*(np.pi/180)**2*np.interp(25+5*np.log10(d/d25),GRID,P)
            ans,_=quad_vec(f,d25*10**(.2*(lower-25)),d25*10**(.2*(upper-25)),points=knots,epsabs=1e-30,epsrel=1e-9)
            exact.append(ans)
        if not np.allclose(actual,exact,rtol=2e-5,atol=1e-25):raise ValueError('cumulative moment basis fails independent quadrature')
    print('PASS independent cumulative-volume and response-weight quadrature',flush=True)

def read_grid(pz,chem,mh,kzz):
    member=f'flame_skimmer_publication/{chem}/JWST/mh{mh}_co1.0_flux.txt'
    raw=pz.read(member);d=pd.read_csv(io.BytesIO(raw),sep='\t')
    if kzz is not None:d=d[d['log(kzz)']==kzz]
    d=d[(d.Teff>=50)&(d.Teff<=450)].copy()
    ts=np.sort(d.Teff.unique());gs=np.sort(d['log(g)'].unique())
    if d.duplicated(['Teff','log(g)']).any() or len(d)!=len(ts)*len(gs):raise ValueError('incomplete atmospheric grid '+member)
    d=d.sort_values(['Teff','log(g)'])
    r=d['Radius/Rjup'].to_numpy(float)
    f=d[BANDS].to_numpy(float)*1e6/r[:,None]**2 # mJy -> nJy, normalize to 1 RJ at 10pc
    if not np.isfinite(f).all() or np.any(f<=0) or np.any(r<=0):raise ValueError('invalid atmosphere grid')
    logf=np.log(f.reshape(len(ts),len(gs),4))
    inter=RegularGridInterpolator((ts,gs),logf,bounds_error=False,fill_value=np.nan)
    linear=RegularGridInterpolator((ts,gs),np.exp(logf),bounds_error=False,fill_value=np.nan)
    return inter,linear,ts,gs,hashlib.sha256(raw).hexdigest()

def validate_calibration(path):
    if sha(path)!=CAL_HASH:raise ValueError('calibration file hash differs from verified upload')
    j=json.loads(path.read_text())
    if len(j['samples'])!=96 or j['errors']:raise ValueError('spectral calibration incomplete')
    for b in BANDS:
        v=np.array([r['bands'][b]['raw_mJy_to_synthetic_ratio'] for r in j['samples']])
        if not np.isfinite(v).all() or np.max(abs(v-1))>.01:raise ValueError('flux calibration failure')
    return {'sha256':sha(path),'n':96,'cold_n':84,'max_relative_difference':max(abs(r['bands'][b]['raw_mJy_to_synthetic_ratio']-1) for r in j['samples'] for b in BANDS),'cold_spectral_validation_range_K':[125,250]}

def load_cells(path,scenario):
    z=np.load(path,allow_pickle=False)
    T=z['teff_K'];g=z['logg_cgs'];R=z['radius_rjup'];w=z['density_weight_pc3']
    if not (T.shape==g.shape==R.shape==w.shape) or not np.isfinite(np.column_stack([T,g,R,w])).all() or np.any(w<0):raise ValueError('invalid joint cells')
    bins=np.searchsorted(EDGES,T,side='right')-1
    if np.any((bins<0)|(bins>=5)):raise ValueError('cold temperature outside domain')
    target=np.array([x['local_density_pc3'] for x in scenario['fine']['cold_bins']])
    if not np.allclose(bsum(bins,w),target,rtol=1e-9,atol=1e-12):raise ValueError('density cell weights do not reproduce original result')
    return T,g,R,w,bins

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['flame','density','calibration','out']:p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    check_volume_basis()
    cal=validate_calibration(a.calibration)
    old=json.loads((a.density/'cold_flame_results.json').read_text())
    archive=a.flame/'photometry_tables.zip'
    if sha(archive)!=old['archives']['photometry_tables.zip']['sha256']:raise ValueError('release archive changed')
    report={'status':'PHYSICAL_COLD_PARENT_AND_RESPONSE_WEIGHTS_NOT_SELECTED_COUNT','calibration':cal,'area_deg2':AREA,'median_sigma_njy':SIG.tolist(),'temperature_bins_K':EDGES.tolist(),'magnitude_grid':GRID.tolist(),'assumptions':'Each chemistry, metallicity and Kzz is a separate scenario. Local density from supported cooling tracks only; log surface flux interpolated in T/logg, physical radius restored once. Fixed original Galactic component fractions and structure, same composition used for all components within each scenario. Noiseless diagnostic uses expected flux and median point-source errors; not real selection completeness. Actual recovery weights require subsequent image response. No extrapolation of bright recovery or atmosphere support.','families':{}}
    with zipfile.ZipFile(archive) as pz:
        for fam,v in old['families'].items():
            chem,mh=fam.split('_mh');sc=v['density']['scenarios']
            ddir=a.out/fam;ddir.mkdir();report['families'][fam]={}
            for kzz in ([2.,4.,7.,8.,9.] if chem=='deq' else [None]):
                key='eq' if kzz is None else f'kzz{kzz:g}'
                inter,linear,ts,gs,member_hash=read_grid(pz,chem,mh,kzz)
                if member_hash!=v['photometry']['flux_sha256']:raise ValueError('photometry member changed')
                # Fixed colour evaluation nodes at two resolutions. Nearest
                # response-node assignment is numerical only; luminosity and
                # distance weights still use exact cell T,g,R. Compare resolutions.
                axes={}
                for label,dt,dg in [('coarse',5.,.1),('fine',2.5,.05)]:
                    tg=np.linspace(50,300,int(250/dt)+1);gg=np.linspace(gs.min(),gs.max(),round((gs.max()-gs.min())/dg)+1)
                    tt,gg0=np.meshgrid(tg,gg,indexing='ij');nodes=np.column_stack([tt.ravel(),gg0.ravel()])
                    F=np.exp(inter(nodes));rat=F/F[:,3,None]
                    axes[label]=(tg,gg,nodes,rat)
                entry={'member_sha256':member_hash,'scenarios':{}}
                allweights={label:[] for label in axes};names=[];bounds=[];rho=[]
                for name,s in sc.items():
                    if s['status']!='COMPUTED':continue
                    T,g,R,w,binid=load_cells(a.density/fam/'density'/(name+'_cold_cells.npz'),s)
                    logF=inter(np.column_stack([T,g]));ok=np.isfinite(logF).all(1)
                    missing=bsum(binid[~ok],w[~ok]);T=T[ok];g=g[ok];R=R[ok];w=w[ok];binid=binid[ok]
                    F=np.exp(logF[ok])*R[:,None]**2
                    Flin=linear(np.column_stack([T,g]))*R[:,None]**2
                    d25=10*np.sqrt(F[:,3]/F25);d27=d25*10**.4;d275=d25*10**.5
                    dl=10*np.sqrt(Flin[:,3]/F27)
                    lookup=vol_functions(max(np.max(d275,initial=1.),np.max(dl,initial=1.)))
                    vol=lookup(d27);vp=lookup(d275);vbright=lookup(d25*10**(.2*(12-25)));v20=lookup(d25*.1)
                    # Noiseless counterpart of original measured selection:
                    # true blue SNR>=2; F444W >5sigma and m<27; measured-colour
                    # inequalities applied to truth (same AB flux convention).
                    ratio=F/F[:,3,None]
                    color=(2*np.log10(ratio[:,2])<np.log10(ratio[:,0])-.4)&(np.log10(ratio[:,2])<-.36)
                    dj=np.minimum(10*np.sqrt(F[:,0]/(2*SIG[0])),10*np.sqrt(F[:,3]/max(F27,5*SIG[3])))
                    Vj=lookup(dj)*color[:,None]
                    by=lambda x:np.stack([bsum(binid,w*x[:,c]) for c in range(3)],axis=1)
                    parent=by(vol);parent275=by(vp);bright=by(vbright);bright20=by(v20);ideal=by(Vj)
                    rec={'atmosphere_support_status':('EMPTY_COLD_POPULATION' if not len(F) and not np.any(missing>0) else 'NO_SUPPORTED_ATMOSPHERE' if not len(F) else 'PARTIAL' if np.any(missing>0) else 'COMPLETE'),'density_pc3':bsum(binid,w).tolist(),'missing_atmosphere_density_pc3':missing.tolist(),'missing_track_probability':s['fine']['unsupported_probability'],'parent_m27_by_bin_component':parent.tolist(),'parent_m27p5_by_bin_component':parent275.tolist(),'bright_m12_allpass_bound_by_bin_component':bright.tolist(),'bright_m20_allpass_bound_by_bin_component':bright20.tolist(),'noiseless_median_depth_selected_by_bin_component':ideal.tolist(),'parent_linear_flux_interpolation_by_bin_component':by(lookup(dl)).tolist(),'parent_total':float(parent.sum()),'noiseless_selected_total':float(ideal.sum()),'parent_m27p5_total':float(parent275.sum())}
                    # Two finite-domain weights: bright-inclusive idealized
                    # response m12–27, and validated brightness range m20–27.
                    # Third domain adds the true-magnitude tail to 27.5.
                    W=np.stack([volume_weights(d25,lookup,u,l) for l,u in [(12,27),(20,27),(12,27.5)]],axis=1)
                    chk=np.stack([vol-vbright,vol-v20,vp-vbright],axis=1)
                    if not np.allclose(W.sum(2),chk,rtol=2e-5,atol=1e-12):raise ValueError('volume basis does not conserve parent')
                    for label,(tg,gg,nodes,rat) in axes.items():
                        it=np.clip(np.rint((T-tg[0])/(tg[1]-tg[0])).astype(int),0,len(tg)-1)
                        ig=np.clip(np.rint((g-gg[0])/(gg[1]-gg[0])).astype(int),0,len(gg)-1)
                        ni=it*len(gg)+ig;combined=binid*len(nodes)+ni
                        arr=np.empty((3,5,len(nodes),len(GRID),3),float)
                        for dom in range(3):
                            for mi in range(len(GRID)):
                                for comp in range(3):
                                    arr[dom,:,:,mi,comp]=np.bincount(combined,weights=w*W[:,dom,mi,comp],minlength=5*len(nodes)).reshape(5,len(nodes))
                        allweights[label].append(arr)
                    names.append(name);bounds.append(np.stack([bright,bright20]));rho.append(bsum(binid,w))
                    entry['scenarios'][name]=rec
                    print(fam,key,name,'parent',rec['parent_total'],'noiseless',rec['noiseless_selected_total'],flush=True)
                for label,(tg,gg,nodes,rat) in axes.items():
                    arr=np.stack(allweights[label]);active=np.any(arr>0,axis=(0,1,2,4,5))
                    if not np.isfinite(rat[active]).all():raise ValueError('invalid response nodes')
                    np.savez_compressed(ddir/(key+'_'+label+'_weights.npz'),scenario_names=np.array(names),nodes=nodes[active],ratios=rat[active],weights=arr[:,:,:,active,:,:],magnitudes=GRID,bright_bounds=np.array(bounds),density=np.array(rho))
                report['families'][fam][key]=entry
    (a.out/'cold_parent_and_weights.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print('DONE',a.out,flush=True)
if __name__=='__main__':main()
