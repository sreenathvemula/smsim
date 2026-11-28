"""Single-precision scalar math, for routines that must repeat Fortran REAL arithmetic.

Each function takes scalars (or arrays), evaluates in float64 with the C library and rounds once to float32.
The result is the float32 nearest the exact value except in rare ties, which is what the C
single-precision functions (sinf, cosf, powf ...) return. Basic operations (+ - * /) are done with
np.float32 operands by the callers, so each one rounds to float32 as Fortran does.
"""

import math

import numpy as np

F32 = np.float32


def _f64(x):
    return np.float64(float(x))


def _wrap(fn, *args):
    """Evaluate a numpy function in float64 without exceptions (domain errors give nan, overflow gives inf) and round to float32.

    Scalar arguments give a float32 scalar. If any argument is an array the result is a float32 array (EXSIM uses
    the same functions on whole series).
    """
    with np.errstate(all="ignore"):
        if all(np.ndim(a) == 0 for a in args):
            return F32(fn(*[_f64(a) for a in args]))
        return np.asarray(fn(*[np.asarray(a, dtype=np.float64) for a in args]), dtype=F32)


def sin(x):
    return _wrap(np.sin, x)


def cos(x):
    return _wrap(np.cos, x)


def tan(x):
    return _wrap(np.tan, x)


def atan(x):
    return _wrap(np.arctan, x)


def acos(x):
    return _wrap(np.arccos, x)


def atan2(y, x):
    return _wrap(np.arctan2, y, x)


def sqrt(x):
    return _wrap(np.sqrt, x)


def exp(x):
    return _wrap(np.exp, x)


def log10(x):
    return _wrap(np.log10, x)


def power(x, y):
    """x**y for REAL x and y (powf). Fortran uses this for a real exponent, including 2.0."""
    return _wrap(np.power, x, y)


def pi():
    """4.0*atan(1.0) in REAL, as the Fortran programs compute it."""
    return F32(4.0) * atan(F32(1.0))


INT_MIN = -2147483648


def ifix(x):
    """INT(x) of a REAL or double: truncation toward zero as Python int. NaN, infinity and values outside the
    32-bit range give -2147483648, which is what the x86 conversion instruction returns for gfortran."""
    x = float(x)
    if x != x or x in (float("inf"), float("-inf")) or x >= 2147483648.0 or x <= -2147483649.0:
        return INT_MIN
    return int(x)


def wrap32(n):
    """An integer as a 32-bit signed value (Fortran INTEGER arithmetic wraps around)."""
    return (int(n) + 2147483648) % 4294967296 - 2147483648


_FMAX32 = float(np.finfo(np.float32).max)
_FTINY32 = 1.0e-45  # below the smallest REAL denormal (1.4e-45) a value is 0


def real_range(x):
    """A float64 value limited to the REAL range: infinite above the largest REAL (3.4e38), 0 below the smallest
    denormal (1.4e-45), otherwise unchanged. NaN and the sign of zero are kept. Used where Fortran stores a result in
    a REAL, so that overflow and underflow behave as in Fortran while the float64 value is kept for normal numbers."""
    x = float(x)
    if x != x:
        return x
    ax = abs(x)
    if ax > _FMAX32:
        return math.copysign(math.inf, x)
    if ax < _FTINY32:
        return math.copysign(0.0, x)
    return x


def pick_real(out32, out64):
    """Elementwise: the float64 value where the float32 result is a normal finite number, else the float32 result
    (inf, nan, 0 or a denormal). Float32 arithmetic decides overflow, underflow and 0*inf, and the float64 value
    keeps the digits wherever REAL arithmetic would not have left its range."""
    out32 = np.asarray(out32)
    return np.where(np.isfinite(out32) & (np.abs(out32) >= np.finfo(np.float32).tiny), out64, out32.astype(float))


def real_range_vec(x):
    """real_range for an array (or scalar): infinite above the largest REAL, 0 below the smallest denormal."""
    x = np.asarray(x, dtype=float)
    out = np.where(np.abs(x) > _FMAX32, np.copysign(np.inf, x), x)
    out = np.where(np.abs(out) < _FTINY32, np.copysign(0.0, x), out)  # NaN: abs < tiny is False, so NaN is kept
    return out


def choose32(out32, out64, use32):
    """out32 where use32 is True or the REAL result is not a normal finite number, else out64."""
    out32 = np.asarray(out32)
    bad = ~np.isfinite(out32) | (np.abs(out32) < np.finfo(np.float32).tiny)
    return np.where(use32 | bad, out32.astype(float), out64)


# ---------------------------------------------------------------------------------------------------------------
# Single-precision C runtime functions called as the Fortran executable calls them.
#
# gfortran compiles EXP, ** with a REAL exponent, LOG10 and so on of REAL arguments to expf, powf, log10f in the C runtime
# of the platform (ucrtbase.dll on Windows, libm elsewhere). Those functions are not always correctly rounded: on Windows
# powf and expf return a value one float32 ulp from the correctly rounded one for about one argument in 1e3. The
# adaptive integrals of the random-vibration code are sensitive to such a ulp, so the scalar functions below call the
# same C library through ctypes. If the library cannot be loaded (or SMSIM_NO_CRT is set) they round a float64 result
# once to float32 instead, which differs from the C runtime in those rare cases only.

import ctypes
import ctypes.util
import os
import sys


def _load_crt():
    if os.environ.get("SMSIM_NO_CRT"):
        return None
    try:
        lib = ctypes.CDLL("ucrtbase") if sys.platform == "win32" else ctypes.CDLL(ctypes.util.find_library("m"))
        fl = ctypes.c_float
        for name, nargs in (("expf", 1), ("logf", 1), ("log10f", 1), ("cosf", 1), ("sinf", 1), ("tanf", 1),
                            ("tanhf", 1), ("coshf", 1), ("atanf", 1), ("acosf", 1), ("atan2f", 2), ("powf", 2)):
            fn = getattr(lib, name)
            fn.restype = fl
            fn.argtypes = [fl] * nargs
        return lib
    except (OSError, AttributeError, TypeError):
        return None


_CRT = _load_crt()
CRT_AVAILABLE = _CRT is not None


def _crt1(name, npfn):
    if _CRT is None:
        def fn(x):
            with np.errstate(all="ignore"):
                return F32(npfn(np.float64(x)))
    else:
        cfn = getattr(_CRT, name)

        def fn(x):
            return F32(cfn(float(x)))
    fn.__name__ = name
    fn.__doc__ = f"{name} of a REAL, as the C runtime returns it (float32 scalar)."
    return fn


expf = _crt1("expf", np.exp)
logf = _crt1("logf", np.log)
log10f = _crt1("log10f", np.log10)
cosf = _crt1("cosf", np.cos)
sinf = _crt1("sinf", np.sin)
tanf = _crt1("tanf", np.tan)
tanhf = _crt1("tanhf", np.tanh)
coshf = _crt1("coshf", np.cosh)
atanf = _crt1("atanf", np.arctan)
acosf = _crt1("acosf", np.arccos)


def powf(x, y):
    """x**y of two REALs, as the C runtime powf returns it (float32 scalar)."""
    if _CRT is None:
        with np.errstate(all="ignore"):
            return F32(np.power(np.float64(x), np.float64(y)))
    return F32(_CRT.powf(float(x), float(y)))


def atan2f(y, x):
    """atan2 of two REALs, as the C runtime returns it (float32 scalar)."""
    if _CRT is None:
        with np.errstate(all="ignore"):
            return F32(np.arctan2(np.float64(y), np.float64(x)))
    return F32(_CRT.atan2f(float(y), float(x)))


def sqrtf(x):
    """sqrt of a REAL (the correctly rounded result, as in the C runtime and in the SSE instruction)."""
    with np.errstate(all="ignore"):
        return F32(np.sqrt(np.float64(x)))


# ---------------------------------------------------------------------------------------------------------------
# The same C runtime functions on arrays.
#
# Calling the C library once per element costs about a microsecond, which is too slow for the series of the time-domain
# code (10^5 to 10^6 elements). The C functions above err by at most 0.5005 ulp (powf, expf) or 0.57 ulp (logf, log10f,
# cosf, sinf) from the exact value, so they return the correctly rounded float32 of a float64 result unless that result lies
# within a small margin (in ulp) of the midpoint between two float32 numbers. The array functions compute the float64
# result with numpy, round it, and call the C library only for the elements near a midpoint and for results that are not
# normal float32 numbers (zero, denormal, infinite, NaN). The result equals the scalar function element by element
# (tests/test_f32_exact.py compares them on large random samples).

_TINY32 = float(np.finfo(np.float32).tiny)


def _vec(scalar_fn, np_fn, margin, *args):
    arrs = np.broadcast_arrays(*[np.asarray(a, dtype=np.float32) for a in args])
    shape = arrs[0].shape
    flat = [np.ascontiguousarray(a).ravel() for a in arrs]
    with np.errstate(all="ignore"):
        z = np_fn(*[a.astype(np.float64) for a in flat])
        z32 = z.astype(np.float32)
        zd = z32.astype(np.float64)
        lo = np.nextafter(z32, np.float32(-np.inf)).astype(np.float64)
        hi = np.nextafter(z32, np.float32(np.inf)).astype(np.float64)
        dist = np.minimum(np.abs(z - (zd + lo) / 2.0), np.abs((zd + hi) / 2.0 - z))
        spacing = np.minimum(zd - lo, hi - zd)
        bad = ~(np.isfinite(z) & (np.abs(z) >= _TINY32)) | ~(dist >= margin * spacing)
    for i in np.nonzero(bad)[0]:
        z32[i] = scalar_fn(*[a[i] for a in flat])
    return z32.reshape(shape)


def vpowf(x, y):
    """powf of the C runtime on arrays (broadcast), float32 result."""
    return _vec(powf, np.power, 0.02, x, y)


def vexpf(x):
    return _vec(expf, np.exp, 0.02, x)


def vlogf(x):
    return _vec(logf, np.log, 0.2, x)


def vlog10f(x):
    return _vec(log10f, np.log10, 0.2, x)


def vcosf(x):
    return _vec(cosf, np.cos, 0.2, x)


def vsinf(x):
    return _vec(sinf, np.sin, 0.2, x)


def vatanf(x):
    """atanf of the C runtime on arrays (error at most 0.5003 ulp, so the margin of powf is enough)."""
    return _vec(atanf, np.arctan, 0.02, x)
