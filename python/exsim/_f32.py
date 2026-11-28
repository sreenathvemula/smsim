"""Float32 elementwise math for scalars and arrays, repeating Fortran REAL arithmetic.

sin, cos, exp, log (alog), log10, atan and power (a REAL base to a REAL exponent) call the single-precision functions of the
C runtime that the Fortran executable calls (smsim.f32math: scalar sinf, expf ... through ctypes, array versions vsinf, vexpf ...
that call the library only for the elements near a rounding midpoint), so a last-bit error of that library is reproduced.
Without the library (SMSIM_NO_CRT set) they round a float64 result once to float32. sqrt is the correctly rounded float32 root.
cabs is the float32 modulus of a complex number (hypotf). fint is smsim.f32math.ifix (INT of a REAL, here named fint), wrap32
and get_npw2 come from smsim.f32math and smsim.tdfilter. They were compared with the former EXSIM copies on NaN, Infinity, the
REAL limits, integer overflow and wrap, and npts <= 0 (test_exsim_extreme_units.py). Only nint has no smsim counterpart.
"""

import numpy as np

from smsim import f32math as _m
from smsim.f32math import ifix as fint, wrap32  # noqa: F401
from smsim.tdfilter import get_npw2  # noqa: F401

F = np.float32


def _one(scalar, vec):
    def fn(x):
        if np.ndim(x) == 0:
            return scalar(x)
        return vec(x)
    fn.__name__ = scalar.__name__
    fn.__doc__ = f"{scalar.__name__} of a REAL scalar or array (float32)."
    return fn


sin = _one(_m.sinf, _m.vsinf)
cos = _one(_m.cosf, _m.vcosf)
exp = _one(_m.expf, _m.vexpf)
log = _one(_m.logf, _m.vlogf)
log10 = _one(_m.log10f, _m.vlog10f)
atan = _one(_m.atanf, _m.vatanf)


def power(x, y):
    """x**y of REALs (powf), scalar if both are scalars, else a float32 array."""
    if np.ndim(x) == 0 and np.ndim(y) == 0:
        return _m.powf(x, y)
    return _m.vpowf(x, y)


def sqrt(x):
    """sqrt of a REAL scalar or array, correctly rounded; NaN for a negative number."""
    with np.errstate(all="ignore"):
        y = np.sqrt(np.asarray(x, dtype=np.float64))
    return F(y) if np.ndim(y) == 0 else np.asarray(y, dtype=F)


def cabs(z):
    """Modulus of a complex number or array (cabs of a COMPLEX, hypotf of the parts), float32. Infinity if a part is infinite
    even when the other is NaN."""
    z = np.asarray(z)
    with np.errstate(all="ignore"):
        y = np.hypot(z.real.astype(np.float64), z.imag.astype(np.float64))
    return F(y) if np.ndim(y) == 0 else y.astype(F)


def pi():
    """4.0*atan(1.0) in REAL, as the Fortran programs compute it."""
    return F(4.0) * _m.atanf(F(1.0))


def nint(x):
    """NINT of a REAL: nearest integer, halves away from zero (exact on the float32 value)."""
    x = np.asarray(x, dtype=np.float64)
    out = np.where(x >= 0, np.floor(x + 0.5), -np.floor(-x + 0.5))
    return out.astype(int) if np.ndim(out) else int(out)
