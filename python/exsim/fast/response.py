"""Peak pseudo-acceleration of damped oscillators for many frequencies (Nigam and Jennings recurrence, float64).

Each oscillator state (y, ydot) at sample i + 1 follows from the state at sample i by a fixed 2 x 2 matrix plus a term
linear in acc[i] and acc[i + 1] (the acceleration is a straight line inside each sample interval). The peak |y| over
the states after samples 1 ... n - 1 gives the peak relative displacement sd, and PSA = sd * omega**2.
With numba the loop runs compiled and in parallel over the frequencies. Without numba the same recurrence is solved
for y with two scipy lfilter calls per frequency.
"""

import numpy as np
from scipy.signal import lfilter

try:
    from numba import njit, prange

    HAVE_NUMBA = True
except ImportError:  # pragma: no cover
    HAVE_NUMBA = False

    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

    prange = range


def coefficients(omega, damp, dt):
    """Recurrence coefficients (a11, a12, a21, a22, b11, b12, b21, b22) as float64 arrays over the frequencies omega."""
    omega = np.asarray(omega, dtype=np.float64)
    with np.errstate(all="ignore"):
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
        return (s3, s1, -om2 * s1, cc - s2, s3 * c3 - s5, -c2 * s3 + s5 - c1, -s1 + s4, -s4)


@njit(parallel=True, cache=True)
def _peaks_numba(acc, a11, a12, a21, a22, b11, b12, b21, b22, out):
    n = acc.shape[0]
    for k in prange(a11.shape[0]):
        y = 0.0
        v = 0.0
        rd = 0.0
        p11 = a11[k]
        p12 = a12[k]
        p21 = a21[k]
        p22 = a22[k]
        q11 = b11[k]
        q12 = b12[k]
        q21 = b21[k]
        q22 = b22[k]
        for i in range(n - 1):
            x0 = acc[i]
            x1 = acc[i + 1]
            y1 = p11 * y + p12 * v + q11 * x0 + q12 * x1
            v = p21 * y + p22 * v + q21 * x0 + q22 * x1
            y = y1
            z = abs(y)
            if z > rd:
                rd = z
        out[k] = rd


def _peaks_lfilter(acc, c):
    """Fallback without numba: y = filter(pp, qq) with the two-pole denominator of the recurrence."""
    a11, a12, a21, a22, b11, b12, b21, b22 = c
    n = acc.shape[0]
    out = np.zeros(a11.shape[0])
    for k in range(a11.shape[0]):
        pp = np.zeros(n)
        qq = np.zeros(n)
        pp[1:] = b11[k] * acc[:-1] + b12[k] * acc[1:]
        qq[1:] = b21[k] * acc[:-1] + b22[k] * acc[1:]
        den = [1.0, -(a11[k] + a22[k]), a11[k] * a22[k] - a12[k] * a21[k]]
        with np.errstate(all="ignore"):
            y = lfilter([1.0, -a22[k]], den, pp) + lfilter([0.0, a12[k]], den, qq)
            out[k] = np.nanmax(np.abs(y[1:]), initial=0.0)
    return out


def peak_displacement(acc, omega, damp, dt, use_numba=True):
    """Peak |y| of oscillators with angular frequencies omega (rad/s), damping fraction damp, for the series acc sampled at dt."""
    c = coefficients(omega, damp, dt)
    acc = np.ascontiguousarray(acc, dtype=np.float64)
    if HAVE_NUMBA and use_numba:
        out = np.empty(c[0].shape[0])
        _peaks_numba(acc, *[np.ascontiguousarray(x) for x in c], out)
        return out
    return _peaks_lfilter(acc, c)
