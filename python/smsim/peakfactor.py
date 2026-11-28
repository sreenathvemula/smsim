"""Rms-to-peak factors of the random-vibration method (ports of cl68_*.for and PF_DK80eq2PDF.for).

Public API
    cl68_integrand(z, xi, an)            -> integrand of eq. 6.8 of Cartwright and Longuet-Higgins (1956)
    cl68_numrcl_int(an, xi, zup)         -> (peak factor, zup after reset): numerical integral of that eq.
    dk80eq2pdf(pf, q, anz)               -> pdf of the peak factor from eq. 2 of Der Kiureghian (1980)
    pf_dk80eq2pdf(anz, q, tol)           -> (na, pf): mean peak factor, integrating pf * pdf on a doubling grid

an is the number of extrema, anz the number of zero crossings, xi = m2/sqrt(m0 m4), q = deltay (bandwidth
measure, DK80 text under eq. 2). zup (10 in the params files) is the upper limit of the C&L integral.

Precision. cl68_integrand is evaluated in float32 as in Fortran. This matters for the zup reset, which
walks zup down while the REAL integrand underflows to exactly 0, and for the 1 - xi*exp(-z**2)
cancellation. dk80eq2pdf and its sums in pf_dk80eq2pdf are float32 for the same reason (convergence stops on a change
of about 1e-5, comparable to float32 round-off in A = 1 - exp(-a^2/2) at small a).
"""

import numpy as np

from .integrate import qromb

_F = np.float32


def _fexp(x):
    """expf: the float64 exponential rounded to float32 (numpy's float32 exp can be one unit in the last place off,
    and a difference there is amplified by 1 - exp(y) and by 1 - xi*exp(-z**2) when these are near 0 or 1)."""
    with np.errstate(all="ignore"):
        return np.exp(np.asarray(x, dtype=np.float64)).astype(_F)


def _flog(x):
    """logf: the float64 logarithm rounded to float32."""
    with np.errstate(all="ignore"):
        return np.log(np.asarray(x, dtype=np.float64)).astype(_F)


def _fpow(x, y):
    """powf with float32 numpy: this matches the C runtime on the tolerance-limited sums of pf_dk80eq2pdf better than the
    float64 power rounded to float32 does (the exponential and logarithm are better as float64 rounded)."""
    with np.errstate(all="ignore"):
        return np.power(np.asarray(x, dtype=_F), _F(y))


def cl68_integrand(z, xi, an):
    """2*(1 - (1 - xi*exp(-z**2))**an), computed as in the Mueller form (float32). Ports cl68_integrand."""
    z, xi, an = _F(z), _F(xi), _F(an)
    with np.errstate(all="ignore"):
        y = an * _flog(_F(1.0) - xi * _fexp(-(z * z)))
        return float(_F(2.0) * (_F(1.0) - _fexp(y)))


def cl68_numrcl_int(an, xi, zup):
    """Peak factor from numerical integration of C&L eq. 6.8. Returns (factor, zup_used). Ports cl68_numrcl_int.

    zup is lowered in steps of 0.1 until the integrand is non-zero, then raised one step, so that the
    integrand is not zero (by underflow) over most of the range. Fortran changes its argument in place,
    here the new value is returned.
    """
    step = _F(0.1)
    zup = _F(zup)

    def func(z):
        return cl68_integrand(z, xi, an)

    while func(float(zup)) == 0.0:
        zup = zup - step
    zup = zup + step
    result = qromb(func, 0.0, float(zup))
    return result / float(np.sqrt(_F(2.0))), float(zup)


def dk80eq2pdf(pf, q, anz):
    """pdf of the peak factor, from analytic derivatives of DK80 eq. 2, in float32. Ports DK80eq2PDF.

    pf may be an array. Float32 matters here: A = 1 - exp(-pf**2/2) loses digits for small pf, and the
    doubling loop of pf_dk80eq2pdf stops on a relative change of the order of 1e-5.
    """
    pf = np.asarray(pf, dtype=_F)
    q, anz = _F(q), _F(anz)
    with np.errstate(all="ignore"):
        sqrtpidiv2 = np.sqrt(_F(2.0) * np.arctan(_F(1.0)))
        qe = _fpow(q, 1.2)
        e1 = _fexp(-_F(0.5) * pf ** 2)
        e2 = _fexp(-sqrtpidiv2 * qe * pf)
        a = _F(1.0) - e1
        b = _F(1.0) - e2
        c = a / e1
        e = _fexp(-anz * b / c)
        dada = pf * e1
        dbda = sqrtpidiv2 * qe * e2
        dcda = pf / e1
        deda = -anz * e * (c * dbda - b * dcda) / c ** 2
        out = a * deda + e * dada
    return out if pf.ndim else float(out)


def _riemann(anz, q, na):
    """sum_{i=2}^{na-2} a_i pdf(a_i) * da with a_i = i*da, da = 6/na, accumulated in float32 like Fortran."""
    da = _F(6.0) / _F(na)
    a = np.arange(2, na - 1, dtype=_F) * da
    terms = a * dk80eq2pdf(a, q, anz)
    return np.cumsum(terms, dtype=_F)[-1] * da


def pf_dk80eq2pdf(anz, q, tol):
    """Mean peak factor of DK80 eq. 2 and the final number of grid points. Ports PF_DK80eq2PDF.

    Sums a*pdf(a)*da over a = i*da, i = 2..na-2, for amax = 6 and na = 10, 20, 40, ... until the
    relative change (pf - pf_previous)/pf_previous (signed, as in Fortran) is below tol.
    """
    na = 10
    pf1 = _riemann(anz, q, na)
    while True:
        na = 2 * na
        pf = _riemann(anz, q, na)
        if (pf - pf1) / pf1 < _F(tol):
            return na, float(pf)
        pf1 = pf
