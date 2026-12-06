"""Dave's published four-band Gaussian selection, in corrected catalog-flux units.

Source: Kumar et al. manuscript Section 2.2 and 6; validate_dave_paper_selection.py
and the 125-row v13 fixture (mag444 = 31.4 - 2.5 log10(f444_nJy)).
The measured magnitude threshold is part of the same random F444W measurement
as its SNR and the hybrid F277W ratio, not a true-magnitude cut.

This module audits the final notebook's selection function. It does not
reconstruct its depth maps, atmospheric weights, or published count.
"""
from __future__ import annotations
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ndtr

BANDS = ("F115W", "F150W", "F277W", "F444W")
MAG_LIMIT = 26.2
F444_LIMIT_UJY = 10.0**((23.9-MAG_LIMIT)/2.5)
_X, _W = leggauss(64)

def interval_probability(a, b):
    """Stable normal probability in [a,b], a<=b."""
    return np.maximum(0., np.where(a>=0, ndtr(-a)-ndtr(-b), ndtr(b)-ndtr(a)))

def joint_selection(fluxes, sigmas, units="uJy"):
    """Independent Gaussian errors; fluxes and sigmas in identical total units.

    The same measured F444W must exceed the SNR, magnitude and ratio
    thresholds. Negative/zero measured F277W uses 2*sigma277; positive
    F277W uses its measured value. Blue SNR conditions are signed.
    No extra completeness, masks or population prior is included.
    """
    if units not in ("uJy","nJy"):
        raise ValueError("Use uJy or nJy")
    f115,f150,f277,f444,s115,s150,s277,s444 = np.broadcast_arrays(
        *[np.asarray(fluxes[b],float) for b in BANDS],
        *[np.asarray(sigmas[b],float) for b in BANDS])
    if not all(np.isfinite(a).all() for a in (f115,f150,f277,f444,s115,s150,s277,s444)):
        raise ValueError("Nonfinite flux or sigma")
    if any(np.any(a<=0) for a in (s115,s150,s277,s444)):
        raise ValueError("Nonpositive sigma")
    limit=F444_LIMIT_UJY*(1000. if units=="nJy" else 1.)
    a=f277/s277
    b=f444/s444
    min444=np.maximum(5.,limit/s444)
    slope=30.*s277/s444
    # F277W <= 0: the effective denominator is fixed.
    negative=ndtr(-a)*ndtr(b-np.maximum(min444,2.*slope))
    # Positive F277W: split the integral at the exact threshold kink.
    turn=np.minimum(2.,min444/slope)
    constant=interval_probability(-a,turn-a)*ndtr(b-min444)
    # Split around the Gaussian survival-function transition as well. Without
    # this, a very steep ratio threshold can be missed by fixed quadrature.
    bounds=[turn,np.clip((b-9.)/slope,turn,2.),
            np.clip((b+9.)/slope,turn,2.),np.full_like(turn,2.)]
    variable=np.zeros_like(turn)
    for left,right in zip(bounds[:-1],bounds[1:]):
        h=(right-left)/2.
        x=left[...,None]+h[...,None]*(_X+1.)
        variable+=h*np.sum(_W*np.exp(-.5*(x-a[...,None])**2)/
                            np.sqrt(2*np.pi)*ndtr(b[...,None]-slope[...,None]*x),axis=-1)
    p=ndtr(2.-f115/s115)*ndtr(2.-f150/s150)*(negative+constant+variable)
    return np.clip(p,0.,1.)

def audit_notebook(ns):
    """Check the exact photometric rule against an independent implementation.

    Final notebook API is in uJy. These are corrected catalog total fluxes,
    not raw PSF-aperture fluxes. Optional extra_completeness must be applied
    on the same true F444W magnitudes, separately from the noisy cuts.
    Fail on missing magnitude cut or a changed blue/ratio convention.
    """
    f444=np.array([.045,.095,.12022644,.14,.20,.40])
    tested=0; max_difference=0.
    for s444 in (.009,.025,.045):
        for s277 in (.0015,.003,.012):
            for blue in (0.,.02):
                for f277 in (0.,.002,.018):
                    f=dict(F115W=np.full_like(f444,blue),F150W=np.full_like(f444,blue),
                           F277W=np.full_like(f444,f277),F444W=f444)
                    s=dict(F115W=.018,F150W=.022,F277W=s277,F444W=s444)
                    reference=joint_selection(f,s)
                    if callable(ns.get("extra_completeness")):
                        reference=reference*np.asarray(ns["extra_completeness"](
                                      23.9-2.5*np.log10(f444)),float)
                    observed=np.asarray(ns["p_dave_selection"](f,s),float)
                    if observed.shape!=reference.shape or not np.isfinite(observed).all():
                        raise ValueError("Notebook selection function returned invalid probabilities")
                    diff=float(np.max(np.abs(reference-observed)))
                    max_difference=max(diff,max_difference);tested+=len(f444)
    # A small numerical tolerance allows the original GL quadrature at kinks.
    if max_difference>0.005:
        raise ValueError("Notebook does not reproduce the final joint Dave cuts "
                         "(including measured m444<26.2); max probability difference "
                         f"{max_difference:.6g}. Do not fold this model.")
    return dict(test_points=tested,max_abs_probability_difference=max_difference,
                rule="measured F444W magnitude+SNR and hybrid F277W ratio jointly",
                flux_units="corrected total catalog uJy")

def self_test():
    from scipy.integrate import quad
    from scipy.stats import norm
    rng=np.random.default_rng(713)
    worst=0.
    for k in range(150):
        f=dict(zip(BANDS,10**rng.uniform(-3.5,-.45,4)))
        s=dict(zip(BANDS,10**rng.uniform(-3.2,-1.1,4)))
        cut=max(5.,F444_LIMIT_UJY/s["F444W"])
        a=f["F277W"]/s["F277W"]; b=f["F444W"]/s["F444W"]
        slope=30*s["F277W"]/s["F444W"]
        neg=norm.cdf(-a)*norm.sf(max(cut,2*slope)-b)
        pos=quad(lambda x:norm.pdf(x-a)*norm.sf(max(cut,slope*x)-b),
                 0,2,points=[min(2.,cut/slope)],epsabs=1e-12)[0]
        p=(neg+pos)*norm.cdf(2-f["F115W"]/s["F115W"])*norm.cdf(2-f["F150W"]/s["F150W"])
        actual=float(joint_selection(f,s));worst=max(worst,abs(actual-p))
        assert abs(actual-p)<2e-7,(actual,p,f,s)
        assert np.isclose(actual,joint_selection({k:1000*v for k,v in f.items()},
                          {k:1000*v for k,v in s.items()},"nJy"),rtol=1e-10,atol=1e-12)
    f={b:0. for b in BANDS};f["F444W"]=.09
    s={b:.002 for b in BANDS}
    assert joint_selection(f,s)<1e-20
    f["F444W"]=.2
    assert joint_selection(f,s)>.90
    print(f"Dave joint-selection checks passed; max error vs independent quadrature={worst:.3g}")

if __name__=="__main__":
    self_test()
