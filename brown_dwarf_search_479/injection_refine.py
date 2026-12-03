"""Refine the existing injection pilot without rereading any mosaic.
Reuse original 128 locations and RNG offsets; add bright and boundary magnitudes.
Measure location-specific point-source catalog noise. Still a pilot.
"""
import argparse,sys,json
from pathlib import Path
import numpy as np
import injection_pilot as ip

def main():
    p=argparse.ArgumentParser(add_help=False)
    p.add_argument('--bank',type=Path,required=True)
    args,rest=p.parse_known_args()
    bankpath=args.bank.resolve()
    with np.load(bankpath,allow_pickle=False) as z:
        xy=z['xy'];dist=z['dist'];dered=z['dered'];idx=z['indices']
        bank={k:z[k] for k in [b+'_'+kind for b in ip.BANDS for kind in ('SCI','ERR')]+['WHT','BKG']}
    if not all(v.shape==(len(xy),201,201) for v in bank.values()):
        raise ValueError('invalid image bank shape')
    ip.MAG=np.array([20.,21.,22.,23.,24.,24.5,25.,25.5,26.,26.25,26.5,26.75,27.,27.25,27.5])
    def cached(zk,pilot,out,n):
        if n!=len(xy):raise ValueError('positions must match bank')
        with np.load(pilot/'map_cache/WHT.npz',allow_pickle=False) as z:
            if not np.array_equal(z['center'][idx],bank['WHT'][:,100,100],equal_nan=True):
                raise ValueError('bank and pilot mismatch')
        for b in ip.BANDS:
            for kind in ('SCI','ERR'):
                k=b+'_'+kind
                with np.load(pilot/'map_cache'/f'{k}.npz',allow_pickle=False) as z:
                    if not np.array_equal(z['center'][idx],bank[k][:,100,100],equal_nan=True):
                        raise ValueError('bank mismatch '+k)
        _,ee=ip.ee_model(zk);sigma=np.full((n,4),np.nan)
        for i in range(n):
            for b,name in enumerate(ip.BANDS):
                s=bank[name+'_SCI'][i];e=bank[name+'_ERR'][i]
                good=np.isfinite(s)&np.isfinite(e)&(e>0)&(s!=0)
                f,err,flag=ip.sep.sum_circle(np.ascontiguousarray(np.where(good,s,0),dtype=np.float32),np.array([100.]),np.array([100.]),ip.RAD[0],var=np.ascontiguousarray(np.where(good,e**2,0),dtype=np.float32),mask=np.ascontiguousarray(~good),subpix=0)
                if flag[0]==0 and np.isfinite(err[0]) and err[0]>0:
                    sigma[i,b]=err[0]*ip.FAC*dered[i,b]*ip.CORR[0,b]/min(float(ee(.16)),1.)
        np.savez_compressed(out/'depth_vectors.npz',xy=xy,sigma_total_njy=sigma,indices=idx,dered=dered)
        print('Reusing original image bank; valid F444W depth centers',np.isfinite(sigma[:,3]).sum(),'/',n,flush=True)
        return xy,dist,dered,bank
    ip.build_bank=cached
    sys.argv=[sys.argv[0],*rest]
    ip.main()
    print('Refined grid complete. Source photon noise and global mask remain pending.',flush=True)

if __name__=='__main__':main()
