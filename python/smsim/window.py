"""Time-domain windows and the sample counts of a simulation (ports of wind_box, wind_exp and
get_npts_for_td_calcs).

Public API
    wind_box(i, nstart, nstop, ntaper)       cosine-tapered box window at 1-based sample index i
    wind_exp_coeffs(eps_w, eta_w)            (a, b, c) of the Sargoni and Hart window
    wind_exp(t, te, eps_w, eta_w)            exponential window at time t (s)
    get_npts_for_td_calcs(params, run)       -> TdGrid (nstart, nstop, npw2, te, ntaper, ...)

Indices. nstart, nstop and npw2 are the Fortran 1-based values: the noise occupies samples nstart to
nstop (inclusive) of a series of npw2 samples, i.e. Python indices nstart - 1 to nstop - 1. wind_box
takes the 1-based i as Fortran does.

Precision. Fortran does these index computations in REAL (float32) and truncates to INTEGER, so a
value such as tshift/dt = 49999.996 gives nstart = 50000, not 50001. The code below repeats the
operations in float32 to get the same integers. The durations come from the float64 port of
dursource and durpath and are rounded to float32 first. If a duration lands within float32
rounding of an integer sample count, the count could still differ by one from the Fortran run.
"""

from dataclasses import dataclass

import numpy as np

from .f32math import expf, ifix, log10f, logf, powf, vexpf, vpowf, vsinf, wrap32
from .fortran_io import fstop, ld_real, ld_str

from .duration import durex as _durex

_f32 = np.float32
_PI32 = _f32(4.0) * np.arctan(_f32(1.0))  # wind_box: pi = 4.0 * atan(1.0) in REAL


def wind_box(i, nstart, nstop, ntaper):
    """Box window of unit height with raised-cosine tapers of ntaper samples at both ends.

    i is the 1-based sample index (scalar or array). The window is 0 outside nstart ... nstop, 1
    between nstart + ntaper and nstop - ntaper, and a half-cosine ramp in the two tapers. Ports wind_box.
    """
    i = np.asarray(i)
    w = np.zeros(i.shape, dtype=_f32)
    inside = (i >= nstart) & (i <= nstop)
    w[inside] = 1.0
    ramp = inside & ~((i >= nstart + ntaper) & (i <= nstop - ntaper))
    if np.any(ramp):
        dum1 = _f32(nstop + nstart) / _f32(2.0)
        dum2 = _f32(nstop - nstart - ntaper) / _f32(2.0)
        arg = _PI32 * (np.abs(i[ramp].astype(_f32) - dum1) - dum2) / _f32(ntaper)
        w[ramp] = _f32(0.5) * (_f32(1.0) - vsinf(arg))
    return w if w.ndim else w[()]


def wind_exp_coeffs(eps_w, eta_w):
    """Shape coefficients (a, b, c) of w(t) = a (t/te)^b exp(-c t/te) (Boore, BSSA 1983, p. 1869).

    eps_w is the fraction of the duration at which the window peaks, eta_w the fraction of the peak
    amplitude at the end of the window. a is chosen so that the peak is 1. Ports the new_mr block of
    wind_exp, in float32 with the C-runtime logf, expf and powf.
    """
    eps, eta = _f32(eps_w), _f32(eta_w)
    with np.errstate(all="ignore"):
        b = -eps * logf(eta) / (_f32(1.0) + eps * (logf(eps) - _f32(1.0)))
        c = b / eps
        a = powf(expf(_f32(1.0)) / eps, b)
    return a, b, c


def wind_exp(t, te, eps_w, eta_w):
    """Exponential (Sargoni and Hart 1974) window at time t (s, scalar or array, 0 for t < 0).

    te is the window time scale (s). Unlike Fortran there is no new_mr switch: the coefficients are
    recomputed on every call, which gives the same values. Ports wind_exp.
    """
    a, b, c = wind_exp_coeffs(eps_w, eta_w)
    t = np.asarray(t, dtype=_f32)
    ratio = t / _f32(te)
    with np.errstate(all="ignore"):  # negative t gives nan, replaced by 0 below
        w = a * vpowf(ratio, b) * vexpf(-c * ratio)
    w = np.where(t < 0.0, _f32(0.0), w).astype(_f32)
    return w if w.ndim else w[()]


@dataclass
class TdGrid:
    """Sample counts and window time scales that get_npts_for_td_calcs returns."""

    nstart: int  # first sample of the noise (1-based)
    nstop: int  # last sample of the noise (1-based)
    npw2: int  # length of the series, a power of two
    te: float  # window time scale (s); 0 for the box window
    ntaper: int  # taper samples at each end of the box window (0 for the exponential window)
    nmotion: int  # nstop - nstart
    tshift: float  # start time actually used (s): the params value, or the low-cut pad if longer
    dursource: float
    durpath: float
    durex: float  # dursource + durpath


def get_npts_for_td_calcs(p, run):
    """Number of samples, noise extent, window time scale and taper for one M and R.

    The noise lasts durex (box window) or tw = f_te_xtnd * f_tb2te * durex (exponential window),
    starts at tshift (at least the low-cut filter pad tfpad), and the series is padded to a power of
    two of at least dur_fctr times the motion duration plus the start time and pad. p is the Params,
    run the RunState of the spectrum module (rmod and the corner frequencies). Ports
    get_npts_for_td_calcs; it does not change p (Fortran overwrites tshift in COMMON).
    """
    dt = _f32(p.dt)
    ds, dp, _ = _durex(p, run.scale, run.rmod)
    ds, dp = _f32(ds), _f32(dp)
    dex = _f32(ds + dp)
    ntaper = 0
    if p.indxwind == 0:
        if dex < dt:
            fstop(ld_str(" durex (= ") + ld_real(dex) + ld_str(") < dt (= ") + ld_real(dt) + ld_str("); QUIT!!!"))
        nmotion = ifix(dex / dt)
        ntaper = ifix(_f32(p.taper) * _f32(nmotion))
        nmotion = wrap32(nmotion + ntaper)
        te = _f32(0.0)
    else:
        tb = dex
        te = _f32(p.f_tb2te) * tb
        tw = _f32(p.f_te_xtnd) * te
        if tw < dt:
            fstop(ld_str(" tw (= ") + ld_real(tw) + ld_str(") < dt (= ") + ld_real(dt) + ld_str("); QUIT!!!"))
        nmotion = ifix(tw / dt)
    if p.fcut == 0.0:
        tfpad = _f32(0.0)
    else:
        tfpad = _f32(1.5) * _f32(p.norder // 2) / _f32(p.fcut)  # Converse, USGS OFR 92-296A
    tshift = _f32(p.tshift)
    if tfpad > tshift:
        tshift = tfpad
    nstart = ifix(tshift / dt + _f32(1.0))
    nstop = wrap32(nstart + nmotion)
    tsimdur = _f32(_f32(_f32(nstart) * dt + _f32(p.dur_fctr) * _f32(nmotion) * dt) + tfpad)
    with np.errstate(all="ignore"):
        # alog10(2.0) is folded by the compiler (correctly rounded); alog10 of the runtime value is log10f of the C runtime
        expo = ifix(log10f(tsimdur / dt + _f32(1.0)) / _f32(np.log10(np.float64(2.0))))
        npw2 = ifix(np.power(_f32(2.0), _f32(expo)))
    if _f32(wrap32(npw2 - 1)) * dt < tsimdur:
        npw2 = wrap32(2 * npw2)
    return TdGrid(nstart, nstop, npw2, float(te), ntaper, nmotion, float(tshift), float(ds), float(dp), float(dex))
