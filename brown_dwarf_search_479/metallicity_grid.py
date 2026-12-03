"""Metallicity sensitivity with the validated real-image aperture response.
Solar saved grid must replay exactly. Equal rows per temperature bin separately
for each metallicity. Component-specific metallicities are illustrative, not
a measured population prior. No source shot-noise or global mask calibration.
"""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import ndimage
from numpy.polynomial.legendre import leggauss
import injection_pilot as ip
from bds_selection import measured_selection
from depth_pilot_fast import clean_json
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from src.cosmosweb_counts import TEFF_DENSITY_2024,galactic_lb,disk_rho,halo_rho,local_component_densities

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def make_weights(d25,rho,grid,area,upper):
    """Weights per individual model row; density divided across rows in bin."""
    l,b=galactic_lb();omega=area*(np.pi/180)**2
    thin,thick,halo=local_component_densities(rho[:,None])
    def den(d):
        return np.stack([disk_rho(d,l,b,thin,2600,187),disk_rho(d,l,b,thick,3600,900),halo_rho(d,l,b,halo)],axis=-1)
    nodes,w=leggauss(32)
    weights=np.zeros((len(d25),len(grid),3))
    r=d25[:,None]*10**(.2*(min(upper,grid[0])-25));d=r*(nodes+1)/2
    weights[:,0]=omega*np.sum(den(d)*d[...,None]**2*w[None,:,None]*r[...,None]/2,axis=1)
    for i,(lo,hi) in enumerate(zip(grid[:-1],grid[1:])):
        span=max(0,min(hi,upper)-lo)
        if span==0:continue
        mag=lo+span*(nodes+1)/2;d=d25[:,None]*10**(.2*(mag-25))
        q=omega*den(d)*d[...,None]**3*(np.log(10)/5)*w[None,:,None]*span/2
        weights[:,i]+=np.sum(q*((hi-mag)/(hi-lo))[None,:,None],axis=1)
        weights[:,i+1]+=np.sum(q*((mag-lo)/(hi-lo))[None,:,None],axis=1)
    return weights

def aperture_response(sci,err,ps,x,y,dered):
    """Use same mask/SEP estimator as original pilot; signed linear flux response.
    Flux for injected total dereddened nJy F = base + response * F.
    Flags/variance do not depend on amplitude in no-source-shot-noise pilot.
    """
    f0=np.full((5,4),np.nan);slope=f0.copy();e=f0.copy()
    for b in range(4):
        base=sci[b];E=err[b];good=np.isfinite(base)&np.isfinite(E)&(E>0)&(base!=0)
        mask=np.ascontiguousarray(~good,bool);var=np.ascontiguousarray(np.where(good,E**2,0),np.float32)
        def run(F):
            im=np.ascontiguousarray(np.where(good,base+ps*(F/(ip.FAC*dered[b])),0),np.float32)
            f,er,flag=ip.sep.sum_circle(im,np.full(5,x),np.full(5,y),ip.RAD,var=var,mask=mask,subpix=0)
            ok=np.isfinite(f)&np.isfinite(er)&(er>=0)&(flag==0)
            return np.where(ok,f*ip.FAC*dered[b],np.nan),np.where(ok,er*ip.FAC*dered[b],np.nan)
        f0[:,b],e[:,b]=run(0)
        f1,_=run(1000)
        slope[:,b]=(f1-f0[:,b])/1000
    return f0,slope,e

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ['solar','minus05','minus10','bank','refined','pilot','zk','out']:
        p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    with np.load(a.solar/'full_solar_grid_vectors.npz',allow_pickle=False) as z:
        solar={k:z[k] for k in z.files}
    sj=json.loads((a.solar/'full_solar_grid.json').read_text())
    if sj['validation']['selection_mismatch'] or sj['validation']['n_detection_quality_aperture_mismatches']:raise ValueError('solar gate failed')
    pin=np.genfromtxt(ROOT/'data/elfowl_fiveband_bin_reach.csv',delimiter=',',names=True)
    D=np.column_stack([pin[f'd25_{b}_pc'] for b in ip.BANDS])
    reach_list=[solar['d25']];bin_list=[solar['model_bin']];temp_list=[solar['teff']]
    if len(reach_list[0])!=6600 or not np.allclose(np.array([np.median(reach_list[0][bin_list[0]==k],axis=0) for k in range(13)]),D,rtol=0,atol=1e-6):raise ValueError('solar reach changed')
    hashes={}
    for metal,path,expected in [(-.5,a.minus05,'e81a574b1b6ee21b59a8fafcf5a135d32eccff1f'),(-1.,a.minus10,'c16358a512c4c3d6670e01a905d24b7f3481ff99')]:
        blob=path.read_bytes()
        actual=hashlib.sha1(('blob '+str(len(blob))+'\0').encode()+blob).hexdigest()
        if actual!=expected:raise ValueError('pinned upstream blob mismatch '+str(path))
        hashes[str(metal)]={'git_blob':actual,'sha256':sha(path)}
        data=pd.read_csv(path,sep='\t')
        if not np.allclose(data['mh'],metal):raise ValueError('wrong metallicity')
        if data['name'].duplicated().any():raise ValueError('duplicate model names')
        raw=data[['Teff','Radius_pc']+['f_'+b for b in ip.BANDS]].to_numpy(float)
        if not np.isfinite(raw).all() or np.any(raw[:,1:]<=0):raise ValueError('invalid model values')
        ib=np.floor((raw[:,0]-300)/150).astype(int);keep=(ib>=0)&(ib<13)
        if np.any(np.bincount(ib[keep],minlength=13)==0):raise ValueError('missing temperature bin')
        reach_list.append(np.sqrt(raw[keep,2:])*raw[keep,1,None]);bin_list.append(ib[keep]);temp_list.append(raw[keep,0])
    reach=np.concatenate(reach_list);ib=np.concatenate(bin_list);teff=np.concatenate(temp_list)
    groups=np.repeat(np.arange(3),[len(x) for x in reach_list])
    ratio=(reach/reach[:,3,None])**2;ref_ratio=(D/D[:,3,None])**2
    with np.load(a.refined/'recovery_vectors.npz',allow_pickle=False) as z:
        rec=z['records'];xy=z['xy'];grid=z['magnitudes'];R=z['ratios']
    if not np.allclose(R,ref_ratio):raise ValueError('representative ratios changed')
    if not np.array_equal(solar['xy'],xy) or not np.array_equal(solar['magnitudes'],grid):raise ValueError('solar positions/grid mismatch')
    n=len(xy);M=len(grid)
    if rec.shape!=(n*13*M,13):raise ValueError('recovery shape')
    rec=rec[np.lexsort((rec[:,2],rec[:,1],rec[:,0]))].reshape(n,13,M,13)
    with np.load(a.bank,allow_pickle=False) as z:
        if not np.array_equal(z['xy'],xy):raise ValueError('bank positions changed')
        dered=z['dered'];bank={k:z[k] for k in [b+'_'+t for b in ip.BANDS for t in ('SCI','ERR')]+['WHT','BKG']}
    with np.load(a.refined/'depth_vectors.npz',allow_pickle=False) as z:
        if not np.array_equal(z['xy'],xy):raise ValueError('depth positions changed')
        sigma=z['sigma_total_njy']
    if not np.isfinite(sigma).all() or np.any(sigma<=0):raise ValueError('invalid depth')
    p0=json.loads((a.pilot/'depth_pilot.json').read_text());area=p0['sampled_coverage']['fourband_intersection']['area_deg2']
    rho0=np.array([TEFF_DENSITY_2024[(300+k*150,450+k*150)][0] for k in range(13)])
    per_model=np.concatenate([rho0[g]/np.bincount(g,minlength=13)[g] for g in bin_list])
    ps,ee=ip.ee_model(a.zk)
    ip.sep.set_extract_pixstack(50000000)
    if hasattr(ip.sep,'set_sub_object_limit'):ip.sep.set_sub_object_limit(10000)
    rng=np.random.default_rng(ip.SEED+1)
    # Models + median representatives in the same vectorized evaluation.
    allratio=np.vstack([ratio,ref_ratio]);B=len(reach)
    passed=np.zeros((n,B,M),bool);ref=np.zeros((n,13,M),bool)
    near0=np.zeros(n,bool);mismatch=[];flags_mismatch=[]
    for i,(X,Y) in enumerate(xy):
        sci=np.array([bank[b+'_SCI'][i] for b in ip.BANDS]);err=np.array([bank[b+'_ERR'][i] for b in ip.BANDS]);wht=bank['WHT'][i];bkg=bank['BKG'][i]
        star=(16500-ip.HALF<=X<19500+ip.HALF and 66000-ip.HALF<=Y<69000+ip.HALF)
        if star or not np.isfinite(wht[ip.HALF,ip.HALF]+bkg[ip.HALF,ip.HALF]) or wht[ip.HALF,ip.HALF]<=0:continue
        dx,dy=rng.uniform(-.5,.5,2);x0=ip.HALF+dx;y0=ip.HALF+dy
        model=ndimage.shift(ps,(dy,dx),order=3,mode='constant',cval=0.,prefilter=True)
        avg,var,sn,mask=ip.det_image(bkg,wht);base,_=ip.extract(sn);near0[i]=ip.near(base,x0,y0) is not None
        for mi,m in enumerate(grid):
            f444=10**((31.4-m)/2.5);truth=f444*allratio
            injected=np.where(np.isfinite(wht)&(wht>0),bkg+model*f444/(ip.FAC*dered[i,3]),bkg)
            avg,var,sn,mask=ip.det_image(injected,wht);obj,seg=ip.extract(sn);jj=ip.near(obj,x0,y0)
            if bool(jj is not None)!=bool(rec[i,0,mi,5]):flags_mismatch.append([i,mi,'detection'])
            if jj is None:continue
            x,y,df,de,cor,blend,iso,low,artifact=ip.det_phot(obj,seg,jj,avg,var,mask,ee)
            # Same F444W true flux for every model: quality and aperture are common.
            f,e=ip.aperture_all(sci,err,model,truth[-1]/(ip.FAC*dered[i]),x,y,dered[i])
            with np.errstate(divide='ignore',invalid='ignore'):
                bp=bool(np.isfinite(f[2,3]) and f[2,3]>10**((31.4-26)/2.5) and 0<f[2,3]/f[0,3]<1.14)
            quality=not(low or artifact or bp);ap=0
            for h,d in enumerate(ip.DIAM):
                if quality and 2*np.sqrt(iso/np.pi)/(1.2 if blend[h] else 1)>d:ap=h
            if quality!=bool(rec[i,0,mi,6]) or ap!=int(rec[i,0,mi,10]):flags_mismatch.append([i,mi,'quality_or_aperture'])
            f0,slope,e0=aperture_response(sci,err,model,x,y,dered[i])
            measured=f0[ap]+truth*slope[ap]
            # Use exact F444W result already calculated; avoid a linear approximation there.
            measured[:,3]=f[ap,3];errtotal=np.broadcast_to(e0[ap]*cor[ap]*ip.CORR[ap],measured.shape).copy()
            errtotal[:,3]=e[ap,3]*cor[ap]*ip.CORR[ap,3]
            good=measured_selection(measured*cor[ap],errtotal,np.full(len(truth),quality,bool))
            passed[i,:,mi]=good[:B];ref[i,:,mi]=good[B:]
            bad=np.flatnonzero(ref[i,:,mi]!=rec[i,:,mi,8].astype(bool))
            for k in bad:mismatch.append([i,int(k),mi])
        print('FULL GRID',i+1,'/',n,flush=True)
    bad=int(np.count_nonzero(ref!=rec[:,:,:,8].astype(bool)))
    if not np.array_equal(near0,rec[:,0,0,4].astype(bool)):flags_mismatch.append(['baseline'])
    validation={'representative_trials':n*13*M,'selection_mismatch':bad,'examples':mismatch[:100],'detection_quality_aperture_mismatches':flags_mismatch[:100],'n_detection_quality_aperture_mismatches':len(flags_mismatch)}
    with (a.out/'response_validation.json').open('x') as f:json.dump(validation,f,indent=2)
    # Fail closed on any difference. A discrepancy must be investigated rather
    # than tuning the representative gate or claiming full-grid equivalence.
    if bad or flags_mismatch:raise RuntimeError('representative replay failed; inspect response_validation.json')
    solar_mismatch=int(np.count_nonzero(passed[:,groups==0,:]!=solar['passed']))
    validation['solar_full_grid_mismatch']=solar_mismatch
    validation['solar_full_grid_trials']=int(solar['passed'].size)
    with (a.out/'metallicity_validation.json').open('x') as f:json.dump(validation,f,indent=2)
    if solar_mismatch:raise RuntimeError('solar full-grid replay failed')
    rhoerr=np.array([TEFF_DENSITY_2024[(300+k*150,450+k*150)][1] or 0 for k in range(13)])
    result={'status':'CONDITIONAL_METALLICITY_SENSITIVITY_NOT_FINAL','model_hashes':hashes,'model_bin_counts':{str(mh):np.bincount(g,minlength=13).tolist() for mh,g in zip([0.,-.5,-1.],bin_list)},'positions':n,'area_deg2':area,'validation':validation,'assumptions':'equal model rows within each temperature and metallicity bin; each metallicity independently normalized to same local density, component assignment illustrative; true magnitude domain; no new source shot noise, global mask or morphology calibration','results':{}}
    draw=np.random.default_rng(20261203).integers(0,n,(10000,n))
    def summarize(v,solar_v):
        vv=v.sum((1,2));boot=vv[draw].mean(1);bn=v.mean(0).sum(1)
        delta=(vv-solar_v.sum((1,2)))[draw].mean(1)
        return {'total':float(vv.mean()),'components':v.mean(0).sum(0).tolist(),'by_bin':bn.tolist(),'surface_density_deg2':float(vv.mean()/area),'bootstrap_sd':float(boot.std(ddof=1)),'density_stat_sd':float(np.linalg.norm(bn*rhoerr/rho0)),'paired_change_vs_solar':float((vv-solar_v.sum((1,2))).mean()),'paired_change_bootstrap_p16_p84':np.percentile(delta,[16,84]).tolist(),'exclude_baseline_total':float(np.mean(np.where(near0,0,vv)))}
    for lim in (27.,27.5):
        vv=[]
        for g in range(3):
            sel=groups==g
            w=make_weights(reach[sel,3],per_model[sel],grid,area,lim)
            v=np.einsum('nbm,bmc->nbc',passed[:,sel,:],w,optimize=True)
            vv.append(np.stack([v[:,ib[sel]==k,:].sum(1) for k in range(13)],axis=1))
        if not np.isclose(vv[0].mean(0).sum(),sj['results'][str(lim)]['total'],atol=1e-7,rtol=1e-10):raise ValueError('solar integration mismatch')
        mix=np.stack([vv[g][:,:,g] for g in range(3)],axis=-1)
        mix2=np.stack([vv[0][:,:,0],vv[1][:,:,1],vv[1][:,:,2]],axis=-1)
        result['results'][str(lim)]={name:summarize(v,vv[0]) for name,v in [('all_solar',vv[0]),('all_minus05',vv[1]),('all_minus10',vv[2]),('thin0_thick_minus05_halo_minus10',mix),('thin0_thick_minus05_halo_minus05',mix2)]}
    np.savez_compressed(a.out/'metallicity_vectors.npz',passed=passed,teff=teff,model_bin=ib,metallicity_group=groups,d25=reach,xy=xy,magnitudes=grid,baseline_match=near0)
    with (a.out/'metallicity_sensitivity.json').open('x') as f:json.dump(clean_json(result),f,indent=2,allow_nan=False)
    print('DONE',a.out,flush=True)

if __name__=='__main__':main()
