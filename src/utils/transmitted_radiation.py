"""Noncanceling difference of two transmitted spectra on one fixed state.

transmitted_radiation_residual compares two stellar energy-flux spectra on
the same wavelength grid: the flux transmitted through the wind face that a
lower-column solution consumed and the flux transmitted through the face a
later wind produced. radiation_response.compare_response calls it with the
direct transmitted flux of both faces and the response weights of the
adapter's response record; there the spectra are (beam, wavelength)
arrays, each flattened together with every weight array in the same
order (radiation_response.py). The residual is a convergence measure of the
radiation handed across the wind face, not a radiation model or an adoption
tolerance.

Inputs: the two spectra (1-D, finite, nonnegative, same shape) and a dict
of named response weights, each a 1-D row or a 2-D array whose rows are,
for example, depths in the lower column. The weights contain the wavelength
widths, angular factors and the physical absorption, heating or
photochemical response; for photolysis an energy-flux spectrum needs a
cross-section / photon-energy weight with the yield, since energy flux is
not photon flux. Both spectra use the same weights, computed on the
consumed state; they are never recomputed from another state for the
second spectrum.

Output: the largest residual over all responses and rows, and for each
response the residual of every row, its active flag, and the scaled
numerator, denominator and log scale (see the function docstring).
"""
import numpy as np


def real_array(values,name):
    array=np.asarray(values)
    if array.dtype.kind not in 'fiu':
        raise ValueError(name+' must contain real numeric values')
    array=np.asarray(array,dtype=np.float64)
    if not np.isfinite(array).all() or np.any(array<0):
        raise ValueError(name+' must be finite and nonnegative')
    return array


def transmitted_radiation_residual(produced,consumed,response_weights):
    """Return weighted L1 differences and the maximum over named responses.

    For each fixed row W >= 0, compute
      sum(W abs(F_produced-F_consumed)) /
      max(sum(W F_produced), sum(W F_consumed)).
    Unlike a difference of integrals, the numerator cannot cancel between
    wavelengths. The triangle inequality also bounds the change of that
    particular weighted response by this numerator. This does not establish
    that a finite set of weights controls every physical response.

    Both-zero weighted flux gives residual zero and active=False. One-zero
    weighted flux gives residual one. No small-flux cutoff is applied. The
    value can reach two when equal-power spectra have disjoint support.
    An absent or invalid response is refused, rather than assigned zero.
    Returned numerator and denominator arrays are scaled by exp(-log_scale).
    The physical weighted integrals are recovered by multiplying each by
    exp(log_scale), or compared in log space if that would overflow. They
    let the caller normalize a weak deep heating response by an appropriate
    column or local energy measure; this function does not choose that measure.
    log_scale is -inf when both weighted fluxes are exactly zero; numerator
    and denominator are then zero and active is False.
    """
    p=real_array(produced,'Produced flux');c=real_array(consumed,'Consumed flux')
    if p.ndim!=1 or c.shape!=p.shape or not p.size:
        raise ValueError('Two nonempty spectra on exactly the same grid are required')
    if not isinstance(response_weights,dict) or not response_weights:
        raise ValueError('Named physical response weights are required')
    log_p=np.full(p.shape,-np.inf);log_c=np.full(c.shape,-np.inf)
    np.log(p,out=log_p,where=p>0);np.log(c,out=log_c,where=c>0)
    residuals={};active={};numerators={};denominators={};scales={};largest=0.
    for name,values in response_weights.items():
        if not isinstance(name,str) or not name:
            raise ValueError('Each response needs a nonempty name')
        w=real_array(values,'Response '+name)
        if w.ndim not in (1,2) or w.shape[-1]!=p.size or not w.size:
            raise ValueError('Response weights do not match the spectral grid: '+name)
        w=np.atleast_2d(w)
        if not np.any(w>0,axis=1).all():
            raise ValueError('An all-zero response row is not valid evidence: '+name)
        # Normalize each weighted response in log space. Scaling all flux
        # samples by their global maximum would erase a very small band even
        # when it is the only band to which this response is sensitive.
        log_w=np.full(w.shape,-np.inf);np.log(w,out=log_w,where=w>0)
        a,b=log_w+log_p,log_w+log_c
        shift=np.maximum(a.max(axis=1),b.max(axis=1))[:,None]
        supported=np.isfinite(shift)
        a=np.subtract(a,shift,out=np.full_like(a,-np.inf),where=supported)
        b=np.subtract(b,shift,out=np.full_like(b,-np.inf),where=supported)
        a,b=np.exp(a),np.exp(b)
        denominator=np.maximum(a.sum(axis=1),b.sum(axis=1))
        numerator=np.abs(a-b).sum(axis=1)
        value=np.divide(numerator,denominator,
                        out=np.zeros(w.shape[0]),where=denominator>0)
        if not np.isfinite(value).all():
            raise ValueError('Nonfinite transmitted-radiation residual: '+name)
        residuals[name]=value
        active[name]=denominator>0
        numerators[name]=numerator
        denominators[name]=denominator
        scales[name]=shift[:,0]
        largest=max(largest,float(value.max()))
    return dict(maximum=largest,by_response=residuals,active=active,
                numerator=numerators,denominator=denominators,log_scale=scales)
