"""Filters applied in the Fourier spectrum.

Public API (f in Hz, scalar or array)
    buttrlcf(f, fcut, norder)    -> response of the two-pass (acausal) Butterworth low-cut filter
    high_cut_filter(f, params)   -> high-cut taper (itype_hcfilt 0, 1 or 2)
"""

import numpy as np

from .fortran_io import fstop

from .constants import PI
from .f32math import real_range_vec


def buttrlcf(f, fcut, norder):
    """Low-cut filter response 1/(1 + (fcut/f)**(2*norder)); 1 if fcut = 0, 0 at f = 0. Ports buttrlcf.

    The filter mimics a two-pass zero-phase Butterworth filter, so the response is 1/2 at fcut.
    """
    f = np.asarray(f, dtype=float)
    if fcut == 0.0:
        return np.ones(f.shape) if f.ndim else 1.0
    with np.errstate(all="ignore"):
        out = np.where(f == 0.0, 0.0, 1.0 / (1.0 + real_range_vec((fcut / f) ** (2.0 * norder))))
    return out if f.ndim else float(out)


def high_cut_filter(f, p):
    """High-cut filter: 1 below fhc1, 0 above fhc2, a cosine taper to the power eta_hcfilt between.

    itype_hcfilt 0: none. 1: raised half-cycle of cosine. 2: quarter cycle of cosine. Ports high_cut_filter.
    """
    f = np.asarray(f, dtype=float)
    if p.itype_hcfilt == 0:
        return np.ones(f.shape) if f.ndim else 1.0
    x = (f - p.fhc1) / (p.fhc2 - p.fhc1)
    with np.errstate(all="ignore"):
        if p.itype_hcfilt == 1:
            mid = (0.5 * (1.0 + np.cos(PI * x))) ** p.eta_hcfilt
        elif p.itype_hcfilt == 2:
            mid = np.cos(0.5 * PI * x) ** p.eta_hcfilt
        else:
            fstop(" ERROR: itype_hcfilt /= 0, 1, or 2; QUITTING!!")
    out = np.where(f <= p.fhc1, 1.0, np.where(f >= p.fhc2, 0.0, mid))
    return out if f.ndim else float(out)
