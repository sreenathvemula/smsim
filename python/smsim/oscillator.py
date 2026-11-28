"""Peak response of a single-degree-of-freedom oscillator to an acceleration series (ports of
rdrvaa, rd_calc, icmpmx and rs_calc).

Public API (acc in cm/s^2 sampled at dt, omega = 2 pi / period in rad/s, damp as a fraction)
    rdrvaa(acc, omega, damp, dt, d0=0.0, v0=0.0)  -> (rd, rv, aa)  peak relative displacement,
                                                    relative velocity, absolute acceleration
    rd_calc(acc, omega, damp, dt, d0=0.0, v0=0.0) -> rd, with the sign convention of rd_calc
    icmpmx(ug, dt, pr, w, d)                      -> (SD, RV, AA) with straight-line interpolation
    rs_calc(acc, omega, damp, dt, v0=0.0, d0=0.0, use_straightline_interp=False) -> (rd, rv, aa)

Method. Nigam and Jennings (1969): within each sample interval the acceleration is a straight line,
so the oscillator state (y, ydot) at sample i + 1 follows from the state at i by a fixed 2 x 2
matrix plus a term linear in acc[i] and acc[i + 1]. The Fortran loop applies this recurrence one
sample at a time. The port solves the same recurrence with scipy.signal.lfilter, which is a
second-order recursive filter with the same poles. Both run in double precision. The recurrence is
linear and the Fortran and Python evaluation orders differ, so results agree to about 1e-12
relative, not bit for bit. omega, damp and dt are rounded to float32 first, because the Fortran
arguments are REAL.

The peak is taken over the states after samples 1 ... n - 1 (the initial state is not included),
as in the Fortran loop.
"""

import math

import numpy as np
from scipy.signal import lfilter

_f32 = np.float32


def _coeffs(omega, damp, dt):
    """Matrix and forcing coefficients of the Nigam-Jennings recurrence (shared by rdrvaa and rd_calc)."""
    # numpy float64 scalars: omega = 0 gives inf or NaN, damping >= 1 gives sqrt of a negative number (NaN), as in Fortran
    omega, damp, dt = np.float64(_f32(omega)), np.float64(_f32(damp)), np.float64(_f32(dt))
    with np.errstate(all="ignore"):
        return _coeffs_ieee(omega, damp, dt)


def _coeffs_ieee(omega, damp, dt):
    d2 = np.sqrt(1.0 - damp * damp)
    bom = damp * omega
    omd = omega * d2
    om2 = omega * omega
    c1 = 1.0 / om2
    omt = omega * dt
    omdt = omd * dt
    c2 = 2.0 * damp / (om2 * omt)
    c3 = c1 + c2
    c4 = 1.0 / (omega * omt)
    ee = np.exp(-damp * omt)
    ss = np.sin(omdt) * ee
    cc = np.cos(omdt) * ee
    s1 = ss / omd
    s2 = s1 * bom
    s3 = s2 + cc
    s4 = c4 * (1.0 - s3)
    s5 = s1 * c4 + c2
    return dict(a11=s3, a12=s1, a21=-om2 * s1, a22=cc - s2, b11=s3 * c3 - s5, b12=-c2 * s3 + s5 - c1,
                b21=-s1 + s4, b22=-s4, om2=om2, d3=2.0 * bom)


def _peak(x):
    """Peak |x| as REAL, as the Fortran loop finds it: it starts at 0 and replaces only when |x| > peak, so NaN is ignored."""
    with np.errstate(all="ignore"):
        a = np.abs(np.asarray(x, dtype=float))
        return float(_f32(np.nanmax(a, initial=0.0))) if a.size else 0.0


def _peak64(x):
    """As _peak, in double precision (icmpmx returns float64)."""
    with np.errstate(all="ignore"):
        a = np.abs(np.asarray(x, dtype=float))
        return float(np.nanmax(a, initial=0.0)) if a.size else 0.0


def _solve_2x2(a11, a12, a21, a22, p, q, y0, v0):
    """States y[0..n-1], v[0..n-1] of y[k+1] = a11 y[k] + a12 v[k] + p[k], v[k+1] = a21 y[k] + a22 v[k] + q[k].

    p and q have n - 1 elements and (y[0], v[0]) = (y0, v0). The initial state is entered as a
    forcing term at step -1, so that one pair of lfilter calls solves the whole recurrence.
    """
    pp = np.concatenate(([y0], p))
    qq = np.concatenate(([v0], q))
    den = [1.0, -(a11 + a22), a11 * a22 - a12 * a21]
    with np.errstate(all="ignore"):
        y = lfilter([1.0, -a22], den, pp) + lfilter([0.0, a12], den, qq)
        v = lfilter([1.0, -a11], den, qq) + lfilter([0.0, a21], den, pp)
    return y, v


def _states(acc, omega, damp, dt, y0, v0):
    c = _coeffs(omega, damp, dt)
    a = np.asarray(acc, dtype=float)
    p = c["b11"] * a[:-1] + c["b12"] * a[1:]
    q = c["b21"] * a[:-1] + c["b22"] * a[1:]
    y, v = _solve_2x2(c["a11"], c["a12"], c["a21"], c["a22"], p, q, y0, v0)
    return y, v, c


def rdrvaa(acc, omega, damp, dt, d0=0.0, v0=0.0):
    """Peak relative displacement, relative velocity and absolute acceleration (float32 values). Ports rdrvaa."""
    y, v, c = _states(acc, omega, damp, dt, float(_f32(d0)), float(_f32(v0)))
    y, v = y[1:], v[1:]
    with np.errstate(all="ignore"):
        ra = -c["d3"] * v - c["om2"] * y
    return (_peak(y), _peak(v), _peak(ra))


def rd_calc(acc, omega, damp, dt, d0=0.0, v0=0.0):
    """Peak relative displacement only. Ports rd_calc, which starts from y = -d0, ydot = -v0
    (rdrvaa uses +d0, +v0), so the two differ when d0 or v0 is not zero."""
    y, _, _ = _states(acc, omega, damp, dt, -float(_f32(d0)), -float(_f32(v0)))
    return _peak(y[1:])


def icmpmx(ug, dt_in, pr, w, d):
    """Peak SD, RV, AA of an oscillator of period pr (s), omega w and damping d, with the acceleration
    sampled finer than ug by a straight-line interpolation. Ports icmpmx (Youngs and Idriss).

    ug has kug + 1 samples at spacing dt_in (s). Each interval is divided into ns sub-steps, with
    ns chosen so that the sub-step is at most pr/10. Returns (SD, RV, AA) as float64.
    """
    ug = np.asarray(ug, dtype=float)
    kug = ug.size - 1
    wd = math.sqrt(1.0 - d * d) * w
    w2 = w * w
    w3 = w2 * w
    f2 = 1.0 / w2
    f3 = d * w
    f4 = 1.0 / wd
    f5 = f3 * f4
    f6 = 2.0 * f3
    ns = int(10.0 * dt_in / pr - float(_f32(0.01))) + 1
    dt = dt_in / ns
    f1 = 2.0 * d / w3 / dt
    e = math.exp(-f3 * dt)
    g1 = e * math.sin(wd * dt)
    g2 = e * math.cos(wd * dt)
    h1 = wd * g2 - f3 * g1
    h2 = wd * g1 + f3 * g2
    dug = (ug[1:] - ug[:-1]) / ns  # per interval
    g = (ug[:-1, None] + dug[:, None] * np.arange(ns)[None, :]).ravel()  # acceleration at each sub-step start
    dugf = np.repeat(dug, ns)
    z1 = f2 * dugf
    z3 = f1 * dugf
    z4 = z1 / dt
    u = f2 * g - z3
    m11, m12 = g1 * f5 + g2, g1 * f4
    m21, m22 = h1 * f5 - h2, h1 * f4
    p = (m11 - 1.0) * u + g1 * f4 * z4 - z1
    q = m21 * u + h1 * f4 * z4 - z4
    x1, x2 = _solve_2x2(m11, m12, m21, m22, p, q, 0.0, 0.0)  # states 0 ... K, state 0 = 0
    x1, x2 = x1[1:], x2[1:]
    x3 = -f6 * x2 - w2 * x1
    return float(_peak64(x1)), float(_peak64(x2)), float(_peak64(x3))


def rs_calc(acc, omega, damp, dt, v0=0.0, d0=0.0, use_straightline_interp=False):
    """Peak response (rd, rv, aa) of one oscillator, as float32 values. Ports rs_calc.

    With use_straightline_interp the straight-line interpolation of icmpmx is used when the period
    is shorter than 10 dt (or dt is 0), otherwise, and by default, rdrvaa. gm_td always uses the
    default. Note the argument order (v0 before d0), as in Fortran.
    """
    omega, damp, dt = float(_f32(omega)), float(_f32(damp)), float(_f32(dt))
    with np.errstate(all="ignore"):
        pr = float(np.float64(4.0 * math.asin(1.0)) / np.float64(omega))
    if use_straightline_interp and (dt == 0.0 or pr < 10.0 * dt):
        z = icmpmx(np.asarray(acc, dtype=float), dt, pr, omega, damp)
        return tuple(float(_f32(x)) for x in z)
    return rdrvaa(acc, omega, damp, dt, d0, v0)
