"""Integrate empirical recovery grid over pinned Galactic model.
Diagnostic only: median solar reach, sampled center area, no calibrated morphology.
Optional location-specific point-source depth boundary, with separate k=4,5,6.
"""
import argparse,json,hashlib,sys
from pathlib import Path
import numpy as np
from scipy.integrate import quad_vec
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.cosmosweb_counts import TEFF_DENSITY_2024,galactic_lb,disk_rho,halo_rho,local_component_densities

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--recovery',type=Path,required=True);p.add_argument('--pilot',type=Path,required=True)
    p.add_argument('--depth',type=Path);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    with np.load(a.recovery/'recovery_vectors.npz',allow_pickle=False) as z:
        r=z['records'];m=z['magnitudes'];xy=z['xy'];ratios=z['ratios']
        assert list(z['columns'])[7:10]==['forced_pass','blind_pass','blind_pass_no_baseline']
    report=json.loads((a.recovery/'injection_pilot.json').read_text())
    p=json.loads((a.pilot/'depth_pilot.json').read_text());area=p['sampled_coverage']['fourband_intersection']['area_deg2'];omega=area*(np.pi/180)**2
    t=np.genfromtxt(ROOT/'data/elfowl_fiveband_bin_reach.csv',delimiter=',',names=True)
    d25=t['d25_F444W_pc'];D=np.column_stack([t[f'd25_{b}_pc'] for b in ['F115W','F150W','F277W','F444W']])
    assert np.allclose(ratios,(D/D[:,3,None])**2)
    n=len(xy);K=len(t);M=len(m)
    assert r.shape==(n*K*M,13) and len(np.unique(r[:,:3],axis=0))==len(r)
    assert np.array_equal(np.unique(r[:,0]),np.arange(n)) and np.array_equal(np.unique(r[:,1]),np.arange(K)) and np.array_equal(np.unique(r[:,2]),m)
    for row in report['rows']:
        q=r[(r[:,1]==(row['teff_lo_K']-300)//150)&(r[:,2]==row['m444_true'])]
        assert len(q)==row['n_all']
        for col,key in enumerate(['n_supported','baseline_matches','blind_matches','quality_proxy_pass','forced_pass','blind_pass','blind_pass_no_baseline'],3):
            assert int(q[:,col].sum())==row[key]
    r=r[np.lexsort((r[:,2],r[:,1],r[:,0]))].reshape(n,K,M,13)
    l,b=galactic_lb()
    rho=np.array([TEFF_DENSITY_2024[(int(x),int(y))][0] for x,y in zip(t['teff_lo_K'],t['teff_hi_K'])])
    rhoerr=np.array([TEFF_DENSITY_2024[(int(x),int(y))][1] or 0 for x,y in zip(t['teff_lo_K'],t['teff_hi_K'])])
    def dens(d,k):
        thin,thick,halo=local_component_densities(rho[k])
        return np.array([disk_rho(d,l,b,thin,2600,187),disk_rho(d,l,b,thick,3600,900),halo_rho(d,l,b,halo)])
    def weights(k,upper):
        w=np.zeros((M,3))
        d=d25[k]*10**(.2*(min(upper,m[0])-25))
        bright=omega*quad_vec(lambda x:dens(x,k)*x*x,0,d)[0]
        for i,(lo,hi) in enumerate(zip(m[:-1],m[1:])):
            end=min(hi,upper)
            if end<=lo:continue
            def f(mag):
                d=d25[k]*10**(.2*(mag-25))
                return omega*dens(d,k)*d**3*np.log(10)/5
            w[i]+=quad_vec(lambda mag:f(mag)*(hi-mag)/(hi-lo),lo,end)[0]
            w[i+1]+=quad_vec(lambda mag:f(mag)*(mag-lo)/(hi-lo),lo,end)[0]
        return w,bright
    rng=np.random.default_rng(20261203);draw=rng.integers(0,n,(10000,n))
    def summarize(v):
        bybin=v.mean(0).sum(1);b=v.sum((1,2))[draw].mean(1)
        return {'total':float(bybin.sum()),'by_temperature_bin':bybin.tolist(),'by_component':v.mean(0).sum(0).tolist(),'position_bootstrap_p16_p50_p84':np.percentile(b,[16,50,84]).tolist(),'position_bootstrap_sd':float(b.std(ddof=1)),'local_density_stat_sd_conditional':float(np.sqrt(np.sum((bybin*rhoerr/rho)**2)))}
    def integrate(limits):
        # cache identical limits; variable depth may need 128*13 quadratures.
        limits=np.asarray(limits);v=np.zeros((n,K,3));nv=v.copy();fv=v.copy();covered=v.copy();brightmax=v.copy()
        cache={}
        for i,upper in enumerate(limits):
            if not np.isfinite(upper):raise ValueError('invalid depth center; no silent omission')
            for k in range(K):
                key=(k,float(upper))
                if key not in cache:cache[key]=weights(*key)
                w,br=cache[key]
                covered[i,k]=r[i,k,:,8]@w
                v[i,k]=covered[i,k]+r[i,k,0,8]*br
                nv[i,k]=r[i,k,:,9]@w+r[i,k,0,9]*br
                fv[i,k]=r[i,k,:,7]@w+r[i,k,0,7]*br
                brightmax[i,k]=br
        return {'blind':summarize(v),'blind_no_baseline':summarize(nv),'forced':summarize(fv),'tested_mag_only':float(covered.mean(0).sum()),'bright_constant_contribution':float((v-covered).mean(0).sum()),'bright_max_possible_if_all_pass':float(brightmax.mean(0).sum())}
    result={'status':'CONDITIONAL_PILOT_NOT_FINAL_COUNT','area_deg2':area,'positions':n,'grid_magnitudes':m.tolist(),'component_order':['thin','thick','halo'],'temperature_bins':[[int(x),int(y)] for x,y in zip(t['teff_lo_K'],t['teff_hi_K'])],'assumptions':'linear interpolation of per-position recovery in true AB magnitude, constant recovery below brightest tested magnitude; median solar model per bin; no claim of metallicity/radius uncertainty, global quality masks, calibrated source noise or morphology; density endpoint lower limits treated as fixed for statistical error only','m27_parent':integrate(np.full(n,27.)),'m27p5_parent_sensitivity':integrate(np.full(n,27.5))}
    if a.depth:
        with np.load(a.depth,allow_pickle=False) as z:
            if not np.array_equal(z['xy'],xy):raise ValueError('depth position mismatch')
            s=z['sigma_total_njy'][:,3]
        if not np.isfinite(s).all() or np.any(s<=0):raise ValueError('depth invalid at one or more sampled centers')
        result['depth_limit_sensitivity']={}
        for k in (4,5,6):
            lim=np.minimum(27.,31.4-2.5*np.log10(k*s))
            result['depth_limit_sensitivity'][str(k)]={'n_depth_limited':int((lim<27).sum()),'m_limit_percentiles':np.percentile(lim,[0,16,50,84,100]).tolist(),**integrate(lim)}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False)
    print('PILOT',result['m27_parent']['blind']['total'],a.out,flush=True)

if __name__=='__main__':main()
