"""Numerical Recipes integration routines used by the random-vibration path (smsim_subs_for_rv_programs.for).

Public API (func is a Python callable; scalars are float)
    qromb(func, a, b)                       -> integral by Romberg integration (EPS 1e-6, up to 20 halvings)
    trapzd(func, a, b, s, n)                -> n-th refinement of the extended trapezoidal rule
    polint(xa, ya, x)                       -> (y, dy), Neville polynomial interpolation
    qmidpnt(func, a, b)                     -> integral by the extended midpoint rule (EPS 1e-6, up to 12 triplings)
    midpnt(func, a, b, s, n)                -> n-th refinement of the midpoint rule
    odeint(derivs, ystart, x1, x2, eps, h1, hmin) -> (y, nok, nbad), Runge-Kutta 5(4) with adaptive step
    rkqs, rkck                              -> one quality-controlled step, one Cash-Karp step

The routines follow the Fortran line by line, with the same tolerances and step controls, in float32 (REAL)
arithmetic in the order of the Fortran statements (powf of the C runtime for errmax**PGROW), so that the adaptive
step sequences agree with Fortran when the integrand does. Where the Fortran stops with a message (error), these
raise RuntimeError. qromb, trapzd, polint and the midpoint routines are still float64.

derivs(x, y) returns the array dy/dx for the state array y (the Fortran subroutine fills dydx).
"""

import functools

import numpy as np

from .f32math import powf
from .fortran_io import error


def trapzd(func, a, b, s, n):
    """Refine the trapezoidal estimate s to level n (n = 1 is the two-point rule). Ports trapzd."""
    if n == 1:
        return 0.5 * (b - a) * (func(a) + func(b))
    it = 2 ** (n - 2)
    tnm = float(it)
    delta = (b - a) / tnm
    x = a + 0.5 * delta
    total = 0.0
    for _ in range(it):
        total += func(x)
        x += delta
    return 0.5 * (s + (b - a) * total / tnm)


def polint(xa, ya, x):
    """Value y at x of the polynomial through (xa, ya), with error estimate dy. Ports polint."""
    n = len(xa)
    c = [float(v) for v in ya]
    d = [float(v) for v in ya]
    ns = 1  # 1-based as in Fortran
    dif = abs(x - xa[0])
    for i in range(1, n + 1):
        dift = abs(x - xa[i - 1])
        if dift < dif:
            ns = i
            dif = dift
    y = ya[ns - 1]
    ns -= 1
    dy = 0.0
    for m in range(1, n):
        for i in range(1, n - m + 1):
            ho = xa[i - 1] - x
            hp = xa[i + m - 1] - x
            w = c[i] - d[i - 1]
            den = ho - hp
            if den == 0.0:
                error(" denominator = 0 in polint")
            den = w / den
            d[i - 1] = hp * den
            c[i - 1] = ho * den
        if 2 * ns < n - m:
            dy = c[ns]
        else:
            dy = d[ns - 1]
            ns -= 1
        y += dy
    return y, dy


def qromb(func, a, b):
    """Romberg integral of func from a to b. Ports qromb (EPS = 1e-6, JMAX = 20, K = 5)."""
    eps, jmax, k = 1.0e-6, 20, 5
    km = k - 1
    h = [0.0] * (jmax + 2)
    s = [0.0] * (jmax + 2)
    h[0] = 1.0
    for j in range(1, jmax + 1):
        s[j - 1] = trapzd(func, a, b, s[j - 1], j)
        if j >= k:
            ss, dss = polint(h[j - km - 1:j - km - 1 + k], s[j - km - 1:j - km - 1 + k], 0.0)
            if abs(dss) <= eps * abs(ss):
                return ss
        s[j] = s[j - 1]
        h[j] = 0.25 * h[j - 1]
    error(" Too many steps in qromb")


def midpnt(func, a, b, s, n):
    """Refine the midpoint estimate s to level n (n = 1 is one point). Ports midpnt."""
    if n == 1:
        return (b - a) * func(0.5 * (a + b))
    it = 3 ** (n - 2)
    tnm = float(it)
    delta = (b - a) / (3.0 * tnm)
    ddel = delta + delta
    x = a + 0.5 * delta
    total = 0.0
    for _ in range(it):
        total += func(x)
        x += ddel
        total += func(x)
        x += delta
    return (s + (b - a) * total / tnm) / 3.0


def qmidpnt(func, a, b):
    """Integral of func from a to b by repeated midpoint refinement. Ports qmidpnt (EPS = 1e-6, JMAX = 12)."""
    eps, jmax = 1.0e-6, 12
    olds = -1.0e30
    s = 0.0
    for j in range(1, jmax + 1):
        s = midpnt(func, a, b, s, j)
        if j > 5:
            if abs(s - olds) < eps * abs(olds) or (s == 0.0 and olds == 0.0):
                return s
        olds = s
    error(" too many steps in qmidpnt")


_F = np.float32
# Parameters of rkck and rkqs as the compiler folds them: each operation of a PARAMETER expression is a REAL operation.
_A2, _A3, _A4, _A5, _A6 = _F(0.2), _F(0.3), _F(0.6), _F(1.0), _F(0.875)
_B21 = _F(0.2)
_B31, _B32 = _F(3.0) / _F(40.0), _F(9.0) / _F(40.0)
_B41, _B42, _B43 = _F(0.3), _F(-0.9), _F(1.2)
_B51, _B52, _B53, _B54 = _F(-11.0) / _F(54.0), _F(2.5), _F(-70.0) / _F(27.0), _F(35.0) / _F(27.0)
_B61, _B62, _B63 = _F(1631.0) / _F(55296.0), _F(175.0) / _F(512.0), _F(575.0) / _F(13824.0)
_B64, _B65 = _F(44275.0) / _F(110592.0), _F(253.0) / _F(4096.0)
_C1, _C3, _C4, _C6 = _F(37.0) / _F(378.0), _F(250.0) / _F(621.0), _F(125.0) / _F(594.0), _F(512.0) / _F(1771.0)
_DC1 = _C1 - _F(2825.0) / _F(27648.0)
_DC3 = _C3 - _F(18575.0) / _F(48384.0)
_DC4 = _C4 - _F(13525.0) / _F(55296.0)
_DC5 = _F(-277.0) / _F(14336.0)
_DC6 = _C6 - _F(0.25)
_SAFETY, _PGROW, _PSHRNK, _ERRCON = _F(0.9), _F(-0.2), _F(-0.25), _F(1.89e-4)


def _arr(v):
    return np.atleast_1d(np.asarray(v, dtype=np.float32))


def _ieee(fn):
    """Run fn with IEEE arithmetic: overflow gives inf and 0/0 gives nan without a warning, as in Fortran REAL arithmetic."""
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        with np.errstate(all="ignore"):
            return fn(*args, **kwargs)
    return wrapper


@_ieee
def rkck(derivs, y, dydx, x, h):
    """One Cash-Karp Runge-Kutta step of size h. Returns (yout, yerr). Ports rkck.

    REAL (float32) arithmetic in the order of the Fortran statements, so that the result equals the Fortran value bit for
    bit when derivs does (the same sums of products, each rounded to float32).
    """
    y, dydx, x, h = _arr(y), _arr(dydx), _F(x), _F(h)
    ytemp = y + _B21 * h * dydx
    ak2 = _arr(derivs(x + _A2 * h, ytemp))
    ytemp = y + h * (_B31 * dydx + _B32 * ak2)
    ak3 = _arr(derivs(x + _A3 * h, ytemp))
    ytemp = y + h * (_B41 * dydx + _B42 * ak2 + _B43 * ak3)
    ak4 = _arr(derivs(x + _A4 * h, ytemp))
    ytemp = y + h * (_B51 * dydx + _B52 * ak2 + _B53 * ak3 + _B54 * ak4)
    ak5 = _arr(derivs(x + _A5 * h, ytemp))
    ytemp = y + h * (_B61 * dydx + _B62 * ak2 + _B63 * ak3 + _B64 * ak4 + _B65 * ak5)
    ak6 = _arr(derivs(x + _A6 * h, ytemp))
    yout = y + h * (_C1 * dydx + _C3 * ak3 + _C4 * ak4 + _C6 * ak6)
    yerr = h * (_DC1 * dydx + _DC3 * ak3 + _DC4 * ak4 + _DC5 * ak5 + _DC6 * ak6)
    return yout, yerr


@_ieee
def rkqs(derivs, y, dydx, x, htry, eps, yscal):
    """One step with error control. Returns (y_new, x_new, hdid, hnext). Ports rkqs (REAL arithmetic)."""
    y, dydx, yscal, x, eps = _arr(y), _arr(dydx), _arr(yscal), _F(x), _F(eps)
    h = _F(htry)
    while True:
        ytemp, yerr = rkck(derivs, y, dydx, x, h)
        errmax = _F(0.0)
        for v in np.abs(yerr / yscal):
            if v > errmax:  # MAX(errmax, v) as gfortran compiles it: NaN in v is ignored
                errmax = v
        errmax = errmax / eps  # eps = 0 gives inf or NaN, as in Fortran
        if errmax > 1.0:
            htemp = _SAFETY * h * powf(errmax, _PSHRNK)
            hn = abs(htemp)
            h01 = _F(0.1) * abs(h)
            h = _F(np.copysign(hn if hn > h01 else h01, h))  # sign(max(abs(htemp), 0.1*abs(h)), h)
            if x + h == x:
                error(" stepsize underflow in rkqs")
        else:
            hnext = _SAFETY * h * powf(errmax, _PGROW) if errmax > _ERRCON else _F(5.0) * h
            return ytemp, x + h, h, hnext


@_ieee
def odeint(derivs, ystart, x1, x2, eps, h1, hmin):
    """Integrate dy/dx = derivs(x, y) from x1 to x2. Returns (y(x2), nok, nbad). Ports odeint (REAL arithmetic)."""
    maxstp, tiny = 10000, _F(1.0e-30)
    x1, x2, eps, hmin = _F(x1), _F(x2), _F(eps), _F(hmin)
    x = x1
    h = _F(np.copysign(abs(_F(h1)), x2 - x1))
    nok = nbad = 0
    y = _arr(ystart).copy()
    for _ in range(maxstp):
        dydx = _arr(derivs(x, y))
        yscal = np.abs(y) + np.abs(h * dydx) + tiny
        if (x + h - x2) * (x + h - x1) > 0.0:
            h = x2 - x
        y, x, hdid, hnext = rkqs(derivs, y, dydx, x, h, eps, yscal)
        if hdid == h:
            nok += 1
        else:
            nbad += 1
        if (x - x2) * (x2 - x1) >= 0.0:
            return y, nok, nbad
        if abs(hnext) < hmin:
            error(" stepsize smaller than minimum in odeint")
        h = hnext
    error(" too many steps in odeint")
