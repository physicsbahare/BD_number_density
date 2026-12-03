"""Provisional measured-flux core, NOT a reproduction of the frozen catalog."""
import numpy as np

F27 = 10**((31.4 - 27.) / 2.5)  # nJy, total-flux AB convention

def measured_selection(flux, error, quality):
    """Arrays (...,4): F115W,F150W,F277W,F444W; corrected total nJy.

    quality is an externally established boolean mask (required). Unknown
    F150W/F277W error and quality conditions must be resolved from frozen code.
    Only the three color bands are validated here, not the full catalog rule.
    """
    f, e = np.asarray(flux, float), np.asarray(error, float)
    q = np.asarray(quality)
    if f.shape != e.shape or f.ndim < 1 or f.shape[-1] != 4:
        raise ValueError('expected matching (...,4) arrays')
    if q.dtype.kind != 'b' or q.shape != f.shape[:-1]:
        raise ValueError('explicit boolean quality mask required')
    a, c, d = (f[..., k] for k in (0, 2, 3))
    ea, ed = e[..., 0], e[..., 3]
    valid = np.isfinite(a)&np.isfinite(c)&np.isfinite(d)&(a>0)&(c>0)&(d>0)
    valid &= np.isfinite(ea)&np.isfinite(ed)&(ea>0)&(ed>0)
    with np.errstate(invalid='ignore', divide='ignore', over='ignore'):
        m444 = 31.4 - 2.5*np.log10(d)
        # log-space evaluation avoids overflow from squared fluxes.
        col1 = 2*np.log10(c) < np.log10(a)+np.log10(d)-0.4
        col2 = np.log10(c)-np.log10(d) < -0.36
        return q & valid & (a/ea>=2) & (d/ed>5) & (m444<27) & col1 & col2

def intrinsic_reach(d25, sigma444_total, k=5.):
    """Proposed F444W parent-domain reach; not a calibrated survey limit.

    F115W stays in measured selection; an alternative intrinsic joint-band
    domain must be reported separately if adopted after calibration.
    """
    d, s = np.asarray(d25, float), np.asarray(sigma444_total, float)
    if not np.isfinite(k) or k<=0 or np.any(~np.isfinite(d)|(d<=0)) or np.any(~np.isfinite(s)|(s<=0)):
        raise ValueError('positive finite reach, noise and k required')
    return d*np.sqrt(10**((31.4-25.)/2.5)/np.maximum(F27,k*s))

if __name__ == '__main__':
    # 42 weak-F277W sources must not be excluded solely on their SNR.
    f=np.array([100.,-10.,10.,100.]); e=np.array([50.,20.,20.,19.])
    assert measured_selection(f,e,True)
    for i,v in [(0,99.9),(2,0.),(2,-1.),(3,0.)]:
        x=f.copy(); x[i]=v; assert not measured_selection(x,e,True)
    x=e.copy(); x[3]=20.; assert not measured_selection(f,x,True)
    assert not measured_selection(f,e,False)
    x=f.copy(); x[3]=F27; assert not measured_selection(x,np.array([50.,20.,20.,1.]),True)
    # Compare directly to Chen magnitudes on positive random fluxes.
    rng=np.random.default_rng(479)
    f=np.exp(rng.uniform(-3,9,(100000,4))); e=np.exp(rng.uniform(-2,5,f.shape)); m=31.4-2.5*np.log10(f)
    expected=(f[:,0]/e[:,0]>=2)&(f[:,3]/e[:,3]>5)&(m[:,3]<27)&(m[:,0]-m[:,2]+1<m[:,2]-m[:,3])&(m[:,2]-m[:,3]>.9)
    assert np.array_equal(measured_selection(f,e,np.ones(len(f),bool)),expected)
    assert np.allclose(intrinsic_reach(100.,1.,5),100.*10**.4)
    assert intrinsic_reach(100.,100.,4)>intrinsic_reach(100.,100.,5)>intrinsic_reach(100.,100.,6)
    print('PASS: synthetic measured-flux boundaries, 100000-row magnitude equivalence, weak F277W, finite domain')
