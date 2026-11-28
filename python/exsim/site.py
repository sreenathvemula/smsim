"""Site and crustal amplification of EXSIM_DMB.

Public API
    amplf(f, afreq, amp, namp=None)   amplification at f (Hz, scalar or array) by straight-line interpolation
                                      between the table points (afreq ascending, amp), constant outside   amplf

The tables come from the files named in the params file (exsim.params.read_params fills
p.freq_crustal_amps, p.amp_crustal_amps, p.freq_site_amps, p.amp_site_amps).
Fortran's amplf returns nothing (the result is undefined) when f lies between table points of a table that is not
ascending; here that case raises ValueError.
"""

import numpy as np

F = np.float32


def amplf(f, afreq, amp, namp=None):
    """Amplification at f: amp[0] for f <= afreq[0], amp[namp-1] for f >= afreq[namp-1], else linear in f. Ports amplf."""
    afreq = np.asarray(afreq, dtype=F)
    amp = np.asarray(amp, dtype=F)
    n = len(afreq) if namp is None else int(namp)
    f = np.asarray(f, dtype=F)
    if n > 1 and np.any(np.diff(afreq[:n]) < 0):
        scalar = [_amplf_scalar(x, afreq, amp, n) for x in f.ravel()]
        out = np.array(scalar, dtype=F).reshape(f.shape)
        return F(out) if out.ndim == 0 else out
    # first i (1-based i >= 2) with f <= afreq(i): searchsorted gives the first 0-based index with afreq >= f
    i = np.clip(np.searchsorted(afreq[:n], f, side="left"), 1, max(n - 1, 1))
    lo = i - 1
    with np.errstate(all="ignore"):
        d = (amp[i] - amp[lo]) / (afreq[i] - afreq[lo]) * (f - afreq[lo]) if n > 1 else F(0.0)
    mid = amp[lo] + d
    out = np.where(f <= afreq[0], amp[0], np.where(f >= afreq[n - 1], amp[n - 1], mid)).astype(F)
    return F(out) if out.ndim == 0 else out


def _amplf_scalar(f, afreq, amp, n):
    """The Fortran loop, for a table that is not ascending."""
    f = F(f)
    if f <= afreq[0]:
        return amp[0]
    if f >= afreq[n - 1]:
        return amp[n - 1]
    for i in range(1, n):
        if f <= afreq[i]:
            d = (amp[i] - amp[i - 1]) / (afreq[i] - afreq[i - 1]) * (f - afreq[i - 1])
            return F(amp[i - 1] + d)
    raise ValueError("amplf: no interval found (frequency table not ascending); Fortran returns an undefined value")
