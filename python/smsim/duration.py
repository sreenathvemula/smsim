"""Source and path durations, and the oscillator-duration corrections of random-vibration theory.

Public API
    dursource(params, scale)  -> source duration (s) = w_fa/fa + w_fb/fb (numsource 13: 10**(0.488 M - 2.244))
    durpath(rmod, params)     -> path duration (s), piecewise linear in rmod, slope slast beyond the last knot
    durex(params, scale, rmod) -> (dursource, durpath, dursource + durpath), as in get_npts_for_td_calcs
    bt12osc_eval_eq(per_dex, damp, c1..c7)       -> Drms/Dex for one table cell (Boore and Thompson 2012)
    drms_dex_f(per_dex, m, r, damp, bt, ynull)   -> Drms/Dex bilinearly interpolated in M and log10 R
    bt12_td_rv_for_pga_or_pgv_f(m, r, table, bt, ynull) -> TD/RV factor bilinearly interpolated in M and log10 R

bt is a params.Bt12Pars (table read from the pars file), table is bt.td_rv_pga or bt.td_rv_pgv.
Out-of-range M or R, or a table cell with zero coefficients, gives ynull (-9.99), as in Fortran.
"""

import numpy as np

from .constants import TWOPI
from .f32math import log10f, powf
from .fortran_io import ld_line, ld_str
from .util import locate

YNULL = -9.99
NMPARAM, NRPARAM = 13, 15  # Fortran dimensions: the screen messages print the arrays padded with zeros to this size


def dursource(p, scale):
    """Source duration (s). Ports dursource; scale is the SourceScale from spect_scale."""
    if scale.numsource != 13:
        f = np.float32
        with np.errstate(all="ignore"):  # fa = 0 gives an infinite duration, as in Fortran REAL arithmetic
            return float(f(p.w_fa) / f(scale.fa) + f(p.w_fb) / f(scale.fb))
    f = np.float32  # numsource 13: 10.0**(0.488*amag - 2.244) in REAL, with powf of the C runtime
    with np.errstate(all="ignore"):
        return float(powf(f(10.0), f(0.488) * f(scale.amag) - f(2.244)))


def durpath(rmod, p):
    """Path duration (s) at point-source distance rmod (km). Ports durpath.

    Constant dur[0] up to rdur[0], linear between knots, and dur[-1] + (rmod - rdur[-1])*slast
    beyond the last knot.
    """
    f = np.float32  # REAL arithmetic: a one-ulp difference in dursource + durpath can change ifix(tw/dt) by one sample
    rdur, dur = p.rdur, p.dur
    if rmod != rmod:  # NaN: every comparison below is false and the result is NaN
        return float("nan")
    with np.errstate(all="ignore"):
        rm = f(rmod)
        if rm <= f(rdur[0]):
            return float(f(dur[0]))
        if rm >= f(rdur[-1]):
            return float(f(dur[-1]) + (rm - f(rdur[-1])) * f(p.slast))
        j = locate(rdur, rmod)
        return float(f(dur[j]) + (rm - f(rdur[j])) * (f(dur[j + 1]) - f(dur[j])) / (f(rdur[j + 1]) - f(rdur[j])))


def durex(p, scale, rmod):
    """Return (dursource, durpath, durex = dursource + durpath), the durations of get_npts_for_td_calcs."""
    ds = dursource(p, scale)
    dp = durpath(rmod, p)
    return ds, dp, ds + dp


def bt12osc_eval_eq(per_dex, damp, c1, c2, c3, c4, c5, c6, c7, twopi=TWOPI):
    """Drms/Dex = F * bt12osc for eta = per_dex = oscillator period / Dex. Ports bt12osc_eval_eq.

    c1 = A, c2 = B, c3 = 2, c4 = eps, c5 = alpha, c6 = n, c7 = delta.
    """
    eta, damp = np.float64(per_dex), np.float64(damp)  # IEEE arithmetic: damping 0 gives an infinite factor
    with np.errstate(all="ignore"):
        f = c1 + c2 * (1.0 - eta ** c3) / (1.0 + eta ** c3)
        bt12osc = 1.0 + c4 * (1.0 / (twopi * damp)) * (eta / (1.0 + c5 * eta ** c6)) ** c7
        return f * bt12osc


def _padded(a, n):
    """a padded with zeros to n values, as the Fortran array dimensioned nmparam or nrparam prints (longer tables print whole)."""
    out = np.zeros(max(n, len(a)))
    out[:len(a)] = a
    return out


def bt12osc_eval_eq32(per_dex, damp, c1, c2, c3, c4, c5, c6, c7, twopi=TWOPI):
    """bt12osc_eval_eq in REAL arithmetic, in the order of the Fortran statements, with powf of the C runtime.

    The exact port calls this one (drms_dex_f). bt12osc_eval_eq (float64) is kept for smsim.fast.
    """
    F = np.float32
    eta, damp, twopi = F(per_dex), F(damp), F(twopi)
    c1, c2, c3, c4, c5, c6, c7 = (F(c) for c in (c1, c2, c3, c4, c5, c6, c7))
    one = F(1.0)
    with np.errstate(all="ignore"):  # damping 0 gives an infinite factor, as in Fortran
        pw = powf(eta, c3)
        f = c1 + c2 * (one - pw) / (one + pw)
        bt12osc = one + c4 * (one / (twopi * damp)) * powf(eta / (one + c5 * powf(eta, c6)), c7)
        return F(f * bt12osc)


def _cell(m, r, bt, message=None):
    """Table indices (j, k) around (m, r), or None when outside the table. Fortran j, k == 0 or n.

    message: name of the Fortran routine that prints a line to the screen when m or r is out of
    range ("drms_dex_f"), or None for a silent routine.
    """
    j = locate(np.asarray(bt.m[:bt.nm], dtype=np.float32), np.float32(m))
    if j < 0 or j >= bt.nm - 1:
        if message:
            print(ld_str(" In " + message + ", m is out of range: m, j,  m4bt12osc = "))
            print(ld_line(float(np.float32(m)), j + 1, *_padded(bt.m, NMPARAM)))
        return None
    logr = float(log10f(np.float32(r)))
    k = locate(np.asarray(bt.logr[:bt.nr], dtype=np.float32), logr)
    if k < 0 or k >= bt.nr - 1:
        if message:
            print(ld_str(" In " + message + ", logr is out of range: r, logr, k,  logr4bt12osc = "))
            print(ld_line(float(np.float32(r)), float(np.float32(logr)), k + 1, *_padded(bt.logr, NRPARAM)))
        return None
    return j, k, logr


def _interp32(bt, j, k, logr, m, y):
    """The bilinear interpolation of drms_dex_f and bt12_td_rv_for_pga_or_pgv_f in REAL arithmetic (y: the four corners)."""
    F = np.float32
    bm, bl = np.asarray(bt.m, dtype=F), np.asarray(bt.logr, dtype=F)
    m, logr, one = F(m), F(logr), F(1.0)
    t = (m - bm[j]) / (bm[j + 1] - bm[j])
    u = (logr - bl[k]) / (bl[k + 1] - bl[k])
    return (one - t) * (one - u) * y[0] + t * (one - u) * y[1] + t * u * y[2] + (one - t) * u * y[3]


def drms_dex_f(per_dex, m, r, damp, bt, ynull=YNULL, twopi=TWOPI):
    """Drms/Dex at magnitude m and distance r (km, Rps), interpolating log Drms/Dex. Ports drms_dex_f (REAL arithmetic)."""
    cell = _cell(m, r, bt, "drms_dex_f")
    if cell is None:
        return ynull
    j, k, logr = cell
    if bt.c[0, j, k] == 0.0 and bt.c[1, j, k] == 0.0:
        return ynull
    y = []
    with np.errstate(all="ignore"):
        for jj, kk in ((j, k), (j + 1, k), (j + 1, k + 1), (j, k + 1)):
            c = bt.c[:, jj, kk]
            y.append(np.float32(log10f(bt12osc_eval_eq32(per_dex, damp, *c, twopi))))
        y_interp = _interp32(bt, j, k, logr, m, y)
        return float(powf(np.float32(10.0), y_interp))


def bt12_td_rv_for_pga_or_pgv_f(m, r, table, bt, ynull=YNULL):
    """TD/RV factor for PGA or PGV at m, r: table is bt.td_rv_pga or bt.td_rv_pgv. Ports the Fortran function."""
    cell = _cell(m, r, bt)
    if cell is None:
        return ynull
    j, k, logr = cell
    if table[j, k] == 0.0:
        print(ld_str(" For M, R, j, k, bt12_td_rv(j,k), bt12_td_rv_for_pga_or_pgv_f = "))
        print(ld_line(float(np.float32(m)), float(np.float32(r)), j + 1, k + 1, float(table[j, k]), float(ynull)))
        return ynull
    F = np.float32
    y = [F(table[j, k]), F(table[j + 1, k]), F(table[j + 1, k + 1]), F(table[j, k + 1])]
    with np.errstate(all="ignore"):
        return float(_interp32(bt, j, k, logr, m, y))
