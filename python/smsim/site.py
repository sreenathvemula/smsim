"""Site terms: crustal amplification and diminution (kappa, anelastic Q, fmax).

Public API (f in Hz, scalar or array)
    crustal_amp_factor(f, famp, amp, interp_type=2) -> amplification
    kappa_f(mag, params)                            -> kappa (s) for magnitude mag
    dimin(f, params, amag, rmod, rrup)              -> exp(-pi*(kappa + rmod/(c_q*Q))*f) / fmax filter
    bjfv1v2f(per, v1, v2)                           -> factor from Vs30 = v1 to v2 (Boore, Joyner and Fumal)
    cubic(per)                                      -> cubic in log10(per/0.1) that gives its period dependence

crustal_amp_factor interpolation types: 1 linear f and A,
2 linear f and log A (the type spect_amp uses), 3 log f and linear A, 4 log f and log A.
Amplification is constant outside the table range.
"""

import numpy as np

from .constants import PI
from .f32math import choose32, real_range_vec
from .path import q
from .util import locate

F32 = np.float32


def crustal_amp_factor(f, famp, amp, interp_type=2):
    """Crustal (site) amplification at f by interpolation in the (famp, amp) table. Ports crustal_amp_factor."""
    f = np.asarray(f, dtype=float)
    famp = np.asarray(famp, dtype=float)
    amp = np.asarray(amp, dtype=float)
    n = len(famp)
    scalar = f.ndim == 0
    f = np.atleast_1d(f)
    out = np.where(f <= famp[0], amp[0], amp[-1])  # ends; interior filled below
    inside = (f > famp[0]) & (f < famp[-1])
    if inside.any():
        fi = f[inside]
        j = locate(famp, fi)
        f0, f1, a0, a1 = famp[j], famp[j + 1], amp[j], amp[j + 1]
        if interp_type == 1:
            val = a0 + (a1 - a0) / (f1 - f0) * (fi - f0)
        elif interp_type == 2:
            val = a0 * 10.0 ** (np.log10(a1 / a0) / (f1 - f0) * (fi - f0))
        elif interp_type == 3:
            val = a0 + (a1 - a0) / np.log10(f1 / f0) * np.log10(fi / f0)
        elif interp_type == 4:
            val = a0 * (fi / f0) ** (np.log10(a1 / a0) / np.log10(f1 / f0))
        else:
            raise ValueError(f"interp_type = {interp_type} is not 1 to 4")
        out[inside] = val
    return float(out[0]) if scalar else out


def kappa_f(mag, p):
    """Kappa (s): akappa + dkappadmag*(mag - amagkref). Ports kappa_f."""
    return p.akappa + p.dkappadmag * (mag - p.amagkref)


def dimin(f, p, amag, rmod, rrup):
    """Diminution of high frequencies: exp(-pi*(kappa + akappaq)*f), divided by sqrt(1 + (f/fm)**8) if fm /= 0.

    akappaq = rmod/(c_q*Q(f)), or rrup/(c_q*Q(f)) when p.fr1 == -1 (Stafford). Ports dimin.
    """
    f = np.asarray(f, dtype=float)
    dist = rrup if p.fr1 == -1.0 else rmod
    with np.errstate(all="ignore"):
        akappaq = np.divide(dist, p.c_q * q(f, p, amag))
        out = np.exp(-PI * (kappa_f(amag, p) + akappaq) * f)
        if p.fm != 0.0:
            out = out / np.sqrt(1.0 + (f / p.fm) ** 8.0)
        # The same statements in REAL. Where the exponent is large (|arg| >= 30, a value below 1e-13), the rounding
        # of the REAL exponent (6e-8 of its size) matters for the result, so the REAL value is used there.
        r = F32
        f32 = f.astype(r)
        akq32 = r(dist) / (r(p.c_q) * np.asarray(q(f, p, amag), dtype=float).astype(r))
        kap32 = r(p.akappa) + r(p.dkappadmag) * (r(amag) - r(p.amagkref))
        arg32 = (-r(PI)) * (kap32 + akq32) * f32
        out32 = np.exp(arg32.astype(float)).astype(r)
        if p.fm != 0.0:
            out32 = out32 / np.sqrt(r(1.0) + np.power(f32 / r(p.fm), r(8.0)))
        out = choose32(out32, out, np.abs(arg32) >= 30.0)
    return out


def cubic(per):
    """c0 + c1 x + c2 x^2 + c3 x^3 with x = log10(per/0.1). Ports cubic."""
    per = F32(per)
    c0, c1, c2, c3 = F32(-0.21172), F32(0.06619), F32(-1.35085), F32(0.79809)
    x = F32(np.log10(per / F32(0.1)))
    return float(c0 + c1 * x + c2 * (x * x) + c3 * (x * x * x))


def bjfv1v2f(per, v1, v2):
    """Factor that converts response spectra for Vs30 = v1 to Vs30 = v2 (PRV(v2)/PRV(v1)). Ports BJFV1V2F.

    The value for per = 0.1 s holds for shorter periods and the value for 2 s for longer ones; per = 0
    (PGA) has its own coefficient. v1 or v2 equal to 0 gives 1.
    """
    per, v1, v2 = F32(per), F32(v1), F32(v2)
    if v1 == 0.0 or v2 == 0.0:
        return 1.0
    velfact = F32(np.log10(v2 / v1))
    if per < 0.1:
        if per == 0.0:
            ex = velfact * F32(-0.371)
        else:
            ex = velfact * F32(cubic(0.1))
    elif per > 2.0:
        ex = velfact * F32(cubic(2.0))
    else:
        ex = velfact * F32(cubic(per))
    return float(F32(10.0) ** ex)

