"""Independent verification of expanded 512-position conditional prediction.
NumPy only. Original Galactic model and densities reproduced explicitly to
cross-check the main implementation. Read saved arrays; no image I/O.
Run: python verify_expanded_population.py RUN/output OUT.json
Optional original metallicity_vectors.npz in same input directory.
"""
import numpy as np, json
from numpy.polynomial.legendre import leggauss
from pathlib import Path
import sys
root=Path(sys.argv[1])
z=np.load(root/'expanded_population_vectors.npz',allow_pickle=False); j=json.loads((root/'spatial_noise_sensitivity.json').read_text())
p=z['baseline_pass']; v=z['per_position_counts']; xy=z['xy']; grid=z['grid']; g=z['metallicity_group']; ib=z['model_bin']; reach=z['d25']; old=z['baseline_match']; area=j['area_deg2']; P=p.mean(0)
if len(np.unique(xy,axis=0))!=512 or len(np.unique(z['indices']))!=512:raise ValueError('duplicate positions')
if p.shape!=(512,19820,15) or not np.isfinite(v).all():raise ValueError('invalid shape or values')
rho=np.array([.00309,.00420,.00310,.00199,.00158,.00138,.00212,.00104,.00078,.00072,.00048,.00081,.00036]); rhoerr=np.array([0,.00067,.00037,.00031,.00027,.00026,.00030,.00023,.00019,.00019,.00016,.00019,0])
ra,dec=np.deg2rad([150.12,2.2]); a=np.array([np.cos(dec)*np.cos(ra),np.cos(dec)*np.sin(ra),np.sin(dec)]); mat=np.array([[-.0548755604162154,-.8734370902348850,-.4838350155487132],[.4941094278755837,-.4448296299600112,.7469822444972189],[-.8676661490190047,-.1980763734312015,.4559837761750669]]); x,y,zz=mat@a; l=np.arctan2(y,x)%(2*np.pi); b=np.arcsin(zz)

def integrate(upper=27.,H=187.,Hthick=900.,ft=.02,fh=.0025,met=(0,1,2),nodes=48):
    t,w=leggauss(nodes); out=np.zeros((13,3)); geo=np.zeros((13,3)); coeff=np.array([1,ft,fh])/(1+ft+fh)
    for c,metal in enumerate(met):
        s=g==metal; bins=ib[s]; d25=reach[s,3,None]; prob=P[s]; local=rho[bins,None]*coeff[c]/np.bincount(bins,minlength=13)[bins,None]
        def dens(d):
            R=np.hypot(8300-d*np.cos(b)*np.cos(l),-d*np.cos(b)*np.sin(l)); Z=27+d*np.sin(b)
            if c<2:return local*np.exp(-(R-8300)/[2600,3600][c]-np.abs(Z-27)/[H,Hthick][c])
            return local*(np.hypot(8300,27/.64)/np.hypot(R,Z/.64))**2.77
        dmax=d25*10**(.2*(grid[0]-25)); d=dmax*(t+1)/2; u=np.sum(dens(d)*d*d*w*dmax/2,axis=1); val=prob[:,0]*u; total=u.copy()
        for i,(lo,hi) in enumerate(zip(grid[:-1],grid[1:])):
            span=max(0,min(upper,hi)-lo)
            if span==0:continue
            m=lo+span*(t+1)/2; d=d25*10**(.2*(m-25)); f=dens(d)*d**3*np.log(10)/5*w*span/2
            pr=prob[:,i,None]*(hi-m)/(hi-lo)+prob[:,i+1,None]*(m-lo)/(hi-lo)
            val+=np.sum(f*pr,axis=1);total+=np.sum(f,axis=1)
        out[:,c]=np.bincount(bins,weights=val,minlength=13);geo[:,c]=np.bincount(bins,weights=total,minlength=13)
    return out*area*(np.pi/180)**2,geo*area*(np.pi/180)**2

def summary(a):return dict(total=float(a.sum()),components=a.sum(0).tolist(),by_bin=a.sum(1).tolist(),density_stat_sd=float(np.linalg.norm(a.sum(1)*rhoerr/rho)))
result={'status':'CONDITIONAL_PHOTOMETRIC_PREDICTION_NOT_UNRESTRICTED_COUNT','area_deg2':area,'coordinates_deg':np.rad2deg([l,b]).tolist(),'positions':512,'grid_decisions':int(p.size),'literature_scale_height_scenarios':{},'metallicity_scenarios':{},'galactic_stress_scenarios':{}}
for lim,li in [(27.,0),(27.5,1)]:
    a,geo=integrate(upper=lim); target=v[:,li,0].mean(0); delta=np.max(np.abs(a-target));print('reintegrated',lim,a.sum(),'max bin/component difference',delta,'parent',geo.sum());assert delta<1e-5
    result[str(lim)]={'prediction':summary(a),'geometric_parent':summary(geo),'max_abs_bin_component_diff':float(delta)}
for H in [119.,150.,175.,187.,200.,324.]:
    a,_=integrate(H=H);result['literature_scale_height_scenarios'][str(H)]=summary(a); print('H',H,a.sum())
for name,met in [('all_solar',(0,0,0)),('all_minus05',(1,1,1)),('all_minus10',(2,2,2)),('mixed_A',(0,1,2)),('mixed_B',(0,1,1))]:
    a,_=integrate(met=met);result['metallicity_scenarios'][name]=summary(a);print(name,a.sum())
for name,kw in [('thinH_80pct',{'H':149.6}),('thinH_120pct',{'H':224.4}),('thickH_80pct',{'Hthick':720.}),('thickH_120pct',{'Hthick':1080.}),('thick_fraction_half',{'ft':.01}),('thick_fraction_double',{'ft':.04}),('halo_fraction_half',{'fh':.00125}),('halo_fraction_double',{'fh':.005})]:
    a,_=integrate(**kw);result['galactic_stress_scenarios'][name]=summary(a); print(name,a.sum())
if (root/'metallicity_vectors.npz').exists():
    with np.load(root/'metallicity_vectors.npz',allow_pickle=False) as q:
        assert np.array_equal(q['passed'],p[:128]);assert np.array_equal(q['xy'],xy[:128]); assert np.array_equal(q['d25'],reach); assert np.array_equal(q['baseline_match'],old[:128]);print('original grid exact')
    result['original_grid_exact']=True
a=v[:,0,0].sum((1,2)); result['old_new_difference']={'difference':float(a[:128].mean()-a[128:].mean()),'independent_se':float(np.hypot(a[:128].std(ddof=1)/np.sqrt(128),a[128:].std(ddof=1)/np.sqrt(384)))}
result['spatial_block_diagnostics']={}
for size in [5000,10000,20000]:
    _,ii=np.unique(xy//size,axis=0,return_inverse=True); n=np.bincount(ii); sums=np.bincount(ii,weights=a); rng=np.random.default_rng(20261203); idx=rng.integers(0,len(n),(10000,len(n))); boot=sums[idx].sum(1)/n[idx].sum(1); result['spatial_block_diagnostics'][str(size)]={'occupied_blocks':len(n),'bootstrap_sd':float(boot.std(ddof=1))}; print('blocks',size,len(n),boot.std(ddof=1))
print('old/new',result['old_new_difference']); out=Path(sys.argv[2])
with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False)
print(out)
