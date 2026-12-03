"""One-at-a-time Galactic parameter stress tests using saved mixed-metallicity
recovery. No data/model re-extraction. Scenarios are not statistical priors.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.cosmosweb_counts import TEFF_DENSITY_2024,galactic_lb,disk_rho,halo_rho,local_component_densities

def integrate(P,d25,ib,groups,grid,area,thinH=187,thickH=900,thickfrac=.02,halofrac=.0025,upper=27.):
    rho0=np.array([TEFF_DENSITY_2024[(300+150*k,450+150*k)][0] for k in range(13)])
    l,b=galactic_lb();nodes,w=leggauss(32);vbin=np.zeros((13,3))
    for g in range(3):
        s=groups==g;bins=ib[s];rr=d25[s,3,None];prob=P[s]
        rho=rho0[bins]/np.bincount(bins,minlength=13)[bins]
        a,t,h=local_component_densities(rho[:,None],thickfrac,halofrac)
        def dens(d):
            if g==0:return disk_rho(d,l,b,a,2600.,thinH)
            if g==1:return disk_rho(d,l,b,t,3600.,thickH)
            return halo_rho(d,l,b,h)
        rr0=rr*10**(.2*(grid[0]-25));d=rr0*(nodes+1)/2
        v=prob[:,0]*np.sum(dens(d)*d*d*w*rr0/2,axis=1)
        for i,(lo,hi) in enumerate(zip(grid[:-1],grid[1:])):
            span=max(0,min(hi,upper)-lo)
            if not span:continue
            mag=lo+span*(nodes+1)/2;d=rr*10**(.2*(mag-25))
            pp=prob[:,i,None]*(hi-mag)/(hi-lo)+prob[:,i+1,None]*(mag-lo)/(hi-lo)
            v+=np.sum(dens(d)*d**3*np.log(10)/5*w*span/2*pp,axis=1)
        vbin[:,g]=np.bincount(bins,weights=v,minlength=13)*area*(np.pi/180)**2
    return vbin

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metal',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    j=json.loads((a.metal/'metallicity_sensitivity.json').read_text())
    with np.load(a.metal/'metallicity_vectors.npz',allow_pickle=False) as z:
        P=z['passed'].mean(0);args=[P,z['d25'],z['model_bin'],z['metallicity_group'],z['magnitudes'],j['area_deg2']]
    scenarios={'baseline':{},'thinH_80pct':{'thinH':149.6},'thinH_120pct':{'thinH':224.4},'thickH_80pct':{'thickH':720.},'thickH_120pct':{'thickH':1080.},'thick_fraction_half':{'thickfrac':.01},'thick_fraction_double':{'thickfrac':.04},'halo_fraction_half':{'halofrac':.00125},'halo_fraction_double':{'halofrac':.005}}
    result={'status':'ILLUSTRATIVE_GALACTIC_STRESS_TEST_NOT_UNCERTAINTY_PRIOR','intrinsic_m444_limit':27.,'metallicity':'thin0/thick-0.5/halo-1','area_deg2':j['area_deg2'],'scenarios':{}}
    ref=integrate(*args).sum()
    if abs(ref-j['results']['27.0']['thin0_thick_minus05_halo_minus10']['total'])>1e-7:raise ValueError('baseline mismatch')
    for k,d in scenarios.items():
        b=integrate(*args,**d);n=float(b.sum())
        result['scenarios'][k]={'changed_parameters':d,'total':n,'components':b.sum(0).tolist(),'by_bin':b.sum(1).tolist(),'change_percent':float(100*(n/ref-1))}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False)
    print('DONE',a.out)

if __name__=='__main__':main()
