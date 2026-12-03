"""Small FITS test of strip reader, stamp support and cache; no survey access."""
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from astropy.io import fits
import depth_pilot_fast as d

def main():
    d.SHAPE=(145,151)
    rng=np.random.default_rng(479)
    im=rng.uniform(.01,2,d.SHAPE).astype('float32')
    im[30,35]=0;im[95,90]=np.nan
    x=np.array([0,35,150,90,80,60,72]);y=np.array([0,30,144,95,64,63,128])
    sx=np.array([35,80,60,90,100]);sy=np.array([30,64,63,95,115])
    active=np.array([True,True,True,True,False])
    yy,xx=np.mgrid[-24:25,-24:25]
    ann=(xx*xx+yy*yy>=15**2)&(xx*xx+yy*yy<=23**2)
    weights=[d.aperture_weights(.32),d.aperture_weights(.48)]
    cw=np.array([weights[0]])
    nblank=4
    with TemporaryDirectory() as t:
        p=Path(t)/'tiny.fits';fits.PrimaryHDU(im).writeto(p)
        for kind in ['SCI','ERR','WHT']:
            c=Path(t)/f'{kind}.npz'
            a=d.map_pass(p,0,kind,x,y,sx,sy,active,weights,cw,nblank,ann,c,64)
            np.testing.assert_allclose(a['center'],im[y,x],equal_nan=True,rtol=0,atol=0)
            for j,(u,v) in enumerate(zip(sx,sy)):
                stamp=im[v-24:v+25,u-24:u+25].astype(float)
                ok=bool(active[j] and np.isfinite(stamp).all() and (kind=='SCI' or (stamp>0).all()))
                assert a['valid'][j]==ok,(kind,j)
                if not ok or kind=='WHT':continue
                for k,w in enumerate(weights):
                    expected=(stamp*w).sum()*d.FAC if kind=='SCI' else np.sqrt(((stamp*w)**2).sum())*d.FAC
                    np.testing.assert_allclose(a['first'][j,k],expected,rtol=1e-13)
                    if kind=='SCI':np.testing.assert_allclose(a['second'][j,k],((stamp-np.median(stamp[ann]))*w).sum()*d.FAC,rtol=1e-13)
            cached=d.map_pass(p,0,kind,x,y,sx,sy,active,weights,cw,nblank,ann,c,64)
            for k in a:np.testing.assert_allclose(a[k],cached[k],equal_nan=True,rtol=0,atol=0)
    print('PASS: strip centers, cross-boundary stamps, zero SCI, positive ERR/WHT, NaN rejection, cache replay')

if __name__=='__main__':main()
