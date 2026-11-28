"""Effective distance program reff and its subprograms (reff.for, reff_included_subprograms.for).

reff computes, for a rectangular fault and a list of sites, the Joyner-Boore distance, the closest
distance to the fault plane and the effective distance Reff. Reff is the distance at which the
geometrical spreading times anelastic attenuation of a point source equals the root mean square of
that product over the subfaults (zbrent finds the root).

Public API (REAL arguments are float32, angles in degrees, distances in km)
    run_reff(ctl_file, outdir=".")  the program: writes <stem>_parameters.out and <stem>_distances.out
    get_input_parameters(rec)       -> ReffInput, reads a control file (Records), ports getInputParameters
    write_par(inp)                  -> list of lines of the parameters file (ports writePar)
    compute_distances(...)          -> Distances (site_lat_degrees, site_lon_degrees, d_jb, d_cd2f, reff)
    find_distance_and_azimuth, find_subfault_distance, site_coords_in_degrees
    dist_3df(...), find_h(...)      distance measures to a fault (Spudich et al., Kaklamanos et al. cases)
    km2deg_f, deg2km_f              conversion between km north and east and latitude and longitude
    yintrf(x, xin, yin)             straight line interpolation
    zbrent(func, x1, x2, tol)       Brent root finder (Numerical Recipes)
    locate_nr(xx, x), locate_d      1-based Numerical Recipes locate, REAL and double precision
    q_f_setup(...), gsprd_f_setup(...), gsprd_q_f_setup(...), gsprd_q_avg_f_setup(...)
                                    the Fortran functions with entry points, as callables
    ReffInput, Distances

Fortran keeps the state of q_f, gsprd_f, gsprd_q_f and gsprd_q_avg_f in SAVE variables set by an
entry point. Here each setup function returns an object that holds the values and is called with r
(or f). Its deallocate method does nothing (Python frees the arrays).

Everything is evaluated in float32 with the operation order of the Fortran. A real exponent
(x**2., x**slope) is a powf call and sin, cos, acos, atan2, exp and log10 are the single-precision C
runtime functions, called through smsim.f32math (powf, sinf, cosf, acosf, atan2f, expf, log10f), so the
results equal the gfortran results bit for bit. An integer exponent (x**2) is a product. km2deg_f is the exception in Fortran too: it works in double
precision, but its table constants are REAL literals (rounded to float32) and b, a, dphi, dlambda
are implicit REAL, so they are rounded to float32 as well.

Fortran behaviour that cannot be reproduced and raises an exception:
  - stop (wrong control file version, move_site with a fault strike other than 0, an unknown
    case in dist_3df): ValueError.
  - pause (zbrent root not bracketed or too many iterations): RuntimeError.
  - latitudes outside 0 to 70 degrees (reference latitude in km2deg_f, absolute reference latitude
    in deg2km_f): the Fortran table index is out of range, ValueError.
Spreading segments, sites and subfaults are not limited to the 10, 300 and 200 of the Fortran arrays.
find_h prints its message and returns the values it was given when no region matches (as Fortran
leaves h and icase unset), which only happens for NaN input.
"""

import math
import os
from dataclasses import dataclass, field

import numpy as np

from . import f32math as fm
from .fortran_io import Records, f_, fpause, i_, ld_line, strtof
from .util import locate, trim_c, upstr

F = np.float32

# Tables of km2deg_f and deg2km_f (identical in both): arc length of one minute of latitude (b) and
# of longitude (adcoslat) at latitudes 0, 1 ... 70 degrees. Stored as the REAL literals of the source.
_B_TBL = (
    '1.842808', '1.842813', '1.842830', '1.842858', '1.842898', '1.842950',
    '1.843011', '1.843085', '1.843170', '1.843265', '1.843372', '1.843488',
    '1.843617', '1.843755', '1.843903', '1.844062', '1.844230', '1.844408',
    '1.844595', '1.844792', '1.844998', '1.845213', '1.845437', '1.845668',
    '1.845907', '1.846153', '1.846408', '1.846670', '1.846938', '1.847213',
    '1.847495', '1.847781', '1.848073', '1.848372', '1.848673', '1.848980',
    '1.849290', '1.849605', '1.849992', '1.850242', '1.850565', '1.850890',
    '1.851217', '1.851543', '1.851873', '1.852202', '1.852531', '1.852860',
    '1.853188', '1.853515', '1.853842', '1.854165', '1.854487', '1.854805',
    '1.855122', '1.855433', '1.855742', '1.856045', '1.856345', '1.856640',
    '1.856928', '1.857212', '1.857490', '1.857762', '1.858025', '1.858283',
    '1.858533', '1.858775', '1.859008', '1.859235', '1.859452',
)
_ADCOSLAT_TBL = (
    '1.855365', '1.855369', '1.855374', '1.855383', '1.855396', '1.855414',
    '1.855434', '1.855458', '1.855487', '1.855520', '1.855555', '1.855595',
    '1.855638', '1.855683', '1.855733', '1.855786', '1.855842', '1.855902',
    '1.855966', '1.856031', '1.856100', '1.856173', '1.856248', '1.856325',
    '1.856404', '1.856488', '1.856573', '1.856661', '1.856750', '1.856843',
    '1.856937', '1.857033', '1.857132', '1.857231', '1.857331', '1.857435',
    '1.857538', '1.857643', '1.857750', '1.857858', '1.857964', '1.858074',
    '1.858184', '1.858294', '1.858403', '1.858512', '1.858623', '1.858734',
    '1.858842', '1.858951', '1.859061', '1.859170', '1.859276', '1.859384',
    '1.859488', '1.859592', '1.859695', '1.859798', '1.859896', '1.859995',
    '1.860094', '1.860187', '1.860279', '1.860369', '1.860459', '1.860544',
    '1.860627', '1.860709', '1.860787', '1.860861', '1.860934',
)
_B32 = np.array([strtof(s) for s in _B_TBL], dtype=np.float32)
_ADCOS32 = np.array([strtof(s) for s in _ADCOSLAT_TBL], dtype=np.float32)
_B64 = _B32.astype(float)  # the double precision routine assigns REAL literals to double variables
_ADCOS64 = _ADCOS32.astype(float)
_ALAT32 = np.arange(71, dtype=np.float32)
_ALAT64 = np.arange(71, dtype=float)
CASE_VERSION = "02/17/09"


# ----------------------------------------------------------------------------- locate, zbrent


def locate_nr(xx, x):
    """Numerical Recipes locate with the 1-based result of the Fortran: xx(j) <= x < xx(j+1) for ascending or
    descending xx. Ports locate and locate_d (the same code, REAL and double precision). x equal to xx(1)
    gives 1 and x equal to xx(n) gives n - 1. A value outside the table gives 0 or n."""
    return locate(xx, x) + 1


locate_d = locate_nr


def zbrent(func, x1, x2, tol):
    """Root of func between x1 and x2 by Brent's method (Numerical Recipes zbrent), in float32.

    func takes and returns a float32. Fortran pauses when the root is not bracketed or after 100
    iterations. Here RuntimeError.
    """
    ITMAX = 100
    EPS = F(3.0e-8)
    a, b = F(x1), F(x2)
    tol = F(tol)
    fa, fb = F(func(a)), F(func(b))
    if (fa > 0 and fb > 0) or (fa < 0 and fb < 0):
        fpause("root must be bracketed for zbrent")
    c, fc = b, fb
    d = e = F(0.0)
    for _ in range(ITMAX):
        if (fb > 0 and fc > 0) or (fb < 0 and fc < 0):
            c, fc = a, fa
            d = b - a
            e = d
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        tol1 = F(2.0) * EPS * abs(b) + F(0.5) * tol
        xm = F(0.5) * (c - b)
        if abs(xm) <= tol1 or fb == 0:
            return b
        if abs(e) >= tol1 and abs(fa) > abs(fb):
            s = fb / fa
            if a == c:
                p = F(2.0) * xm * s
                q = F(1.0) - s
            else:
                q = fa / fc
                r = fb / fc
                p = s * (F(2.0) * xm * q * (q - r) - (b - a) * (r - F(1.0)))
                q = (q - F(1.0)) * (r - F(1.0)) * (s - F(1.0))
            if p > 0:
                q = -q
            p = abs(p)
            if F(2.0) * p < min(F(3.0) * xm * q - abs(tol1 * q), abs(e * q)):
                e = d
                d = p / q
            else:
                d = xm
                e = d
        else:
            d = xm
            e = d
        a = b
        fa = fb
        if abs(d) > tol1:
            b = b + d
        else:
            b = b + F(math.copysign(float(tol1), float(xm)))
        fb = F(func(b))
    fpause("zbrent exceeding maximum iterations")


def yintrf(x, xin, yin):
    """Value at x of the straight-line interpolation of (xin, yin); xin ascending or descending.

    Constant outside the range of xin. Ports yintrf (n = len(xin)).
    """
    xin = np.asarray(xin, dtype=F)
    yin = np.asarray(yin, dtype=F)
    x = F(x)
    n = len(xin)
    if not (xin[n - 1] < xin[0]):  # Fortran: if (.not. (xin(n) < xin(1))); differs from >= for NaN
        if x <= xin[0]:
            return yin[0]
        if x >= xin[n - 1]:
            return yin[n - 1]
    else:
        if x >= xin[0]:
            return yin[0]
        if x <= xin[n - 1]:
            return yin[n - 1]
    j = locate_nr(xin, x) - 1
    return F(yin[j] + (x - xin[j]) * (yin[j + 1] - yin[j]) / (xin[j + 1] - xin[j]))


# ----------------------------------------------------------------------------- q and spreading


class _QF:
    """q_f with its setup entry: Q(f) = qr1 (f/fr1)**s1 below ft1, qr2 (f/fr2)**s2 above ft2."""

    def __init__(self, fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q):
        (self.fr1, self.qr1, self.s1, self.ft1, self.ft2, self.fr2, self.qr2, self.s2,
         self.c_q) = (F(v) for v in (fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q))
        self.qt1 = self.qr1 * fm.powf(self.ft1 / self.fr1, self.s1)
        self.qt2 = self.qr2 * fm.powf(self.ft2 / self.fr2, self.s2)
        self.st = F(0.0)
        if self.ft1 != self.ft2:
            self.st = fm.log10f(self.qt2 / self.qt1) / fm.log10f(self.ft2 / self.ft1)

    def __call__(self, f):
        f = F(f)
        if f == 0.0:
            return F(9999.0)
        if f <= self.ft1:
            return self.qr1 * fm.powf(f / self.fr1, self.s1)
        if f >= self.ft2:
            return self.qr2 * fm.powf(f / self.fr2, self.s2)
        return self.qt1 * fm.powf(f / self.ft1, self.st)

    def deallocate(self):
        return F(1.0)


def q_f_setup(fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q):
    """Entry q_f_setup of q_f. Returns a callable q(f) (Q is 9999 for f = 0)."""
    return _QF(fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q)


class _Gsprd:
    """gsprd_f, gsprd_q_f and gsprd_q_avg_f: piecewise power law spreading, times anelastic factor
    exp(-pi rmod fq / (c_q q_fq)) for the q variants, minus gsprdq_avg for the avg variant."""

    def __init__(self, r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq=None, c_q=None, fq=None,
                 gsprdq_avg=None):
        n = int(nsprd_segs)
        self.r_ref = F(r_ref)
        self.n = n
        self.rlow = np.array(rlow[:n], dtype=F)
        self.a_s = np.array(a_s[:n], dtype=F)
        self.b_s = np.array(b_s[:n], dtype=F)
        self.m_s = np.array(m_s[:n], dtype=F)
        self.amag = F(amag)
        self.q_fq = None if q_fq is None else F(q_fq)
        self.c_q = None if c_q is None else F(c_q)
        self.fq = None if fq is None else F(fq)
        self.gsprdq_avg = None if gsprdq_avg is None else F(gsprdq_avg)
        self.pi = fm.pi()

    def _gsprd(self, rmod):
        rlow, a_s, b_s, m_s, amag = self.rlow, self.a_s, self.b_s, self.m_s, self.amag
        geff = [None] * self.n
        geff[0] = self.r_ref / rlow[0]
        for i in range(1, self.n):
            slope = a_s[i - 1] + b_s[i - 1] * (amag - m_s[i - 1])
            geff[i] = geff[i - 1] * fm.powf(rlow[i] / rlow[i - 1], slope)
        if rmod <= rlow[0]:
            j = 0
        elif rmod >= rlow[self.n - 1]:
            j = self.n - 1
        else:
            j = locate_nr(rlow, rmod) - 1
        slope = a_s[j] + b_s[j] * (amag - m_s[j])
        return geff[j] * fm.powf(rmod / rlow[j], slope)

    def _gsprd_q(self, rmod):
        gsprd = self._gsprd(rmod)
        akappaq = rmod / (self.c_q * self.q_fq)
        dimin = fm.expf(-self.pi * akappaq * self.fq)
        return gsprd * dimin

    def deallocate(self):
        return F(1.0)


class _GsprdF(_Gsprd):
    def __call__(self, r):
        return F(self._gsprd(F(r)))


class _GsprdQF(_Gsprd):
    def __call__(self, r):
        return F(self._gsprd_q(F(r)))


class _GsprdQAvgF(_Gsprd):
    def __call__(self, r):
        return F(self._gsprd_q(F(r)) - self.gsprdq_avg)


def gsprd_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag):
    """Entry gsprd_f_setup. Returns a callable gsprd(r): the spreading function of r (km)."""
    return _GsprdF(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag)


def gsprd_q_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq):
    """Entry gsprd_q_f_setup. Returns a callable of r: spreading times exp(-pi rmod fq/(c_q q_fq))."""
    return _GsprdQF(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq)


def gsprd_q_avg_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq, gsprdq_avg):
    """Entry gsprd_q_avg_f_setup. Returns a callable of r: gsprd_q_f(r) - gsprdq_avg."""
    return _GsprdQAvgF(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq, gsprdq_avg)


# ----------------------------------------------------------------------------- lat, lon and km


def km2deg_f(vn_in, ve_in, alat_ref_in, along_ref_in):
    """Latitude and longitude (degrees) of the point vn km north and ve km east of a reference.

    Valid for reference latitudes 0 to 70 degrees (ValueError outside). Returns float32
    (vlat_out, vlong_out). Mixed precision as in Fortran (see the module note).
    """
    vn, ve = float(F(vn_in)), float(F(ve_in))
    alat_ref, along_ref = float(F(alat_ref_in)), float(F(along_ref_in))
    if not 0.0 <= alat_ref <= 70.0:
        raise ValueError("km2deg_f: reference latitude outside 0 to 70 degrees")
    d2r = fm.pi() / F(180.0)
    j = locate_nr(_ALAT64, alat_ref) - 1
    dl = _ALAT64[j + 1] - _ALAT64[j]
    b = F(_B64[j] + (alat_ref - _ALAT64[j]) * (_B64[j + 1] - _B64[j]) / dl)
    adcoslat = F(_ADCOS64[j] + (alat_ref - _ALAT64[j]) * (_ADCOS64[j + 1] - _ADCOS64[j]) / dl)
    a = F(float(adcoslat) * math.cos(float(d2r) * alat_ref))
    dlambda = F(+ve / float(a))
    dphi = F(vn / float(b))
    dlambda = dlambda / F(60.0)
    dphi = dphi / F(60.0)
    vlat = alat_ref + float(dphi)
    vlong = along_ref + float(dlambda)
    return F(vlat), F(vlong)


def deg2km_f(alat_sta, along_sta, alat_ref, along_ref):
    """Kilometres north and east of the reference point (alat_ref, along_ref) of a station.

    Valid for absolute reference latitudes up to 70 degrees (ValueError beyond). float32.
    Returns (d_sta_n, d_sta_e).
    """
    alat_sta, along_sta, alat_ref, along_ref = F(alat_sta), F(along_sta), F(alat_ref), F(along_ref)
    d2r = fm.pi() / F(180.0)
    alat_abs = abs(alat_ref)
    if alat_abs > 70.0:
        raise ValueError("deg2km_f: reference latitude beyond 70 degrees")
    j = locate_nr(_ALAT32, alat_abs) - 1
    dl = _ALAT32[j + 1] - _ALAT32[j]
    b = _B32[j] + (alat_abs - _ALAT32[j]) * (_B32[j + 1] - _B32[j]) / dl
    adcoslat = _ADCOS32[j] + (alat_abs - _ALAT32[j]) * (_ADCOS32[j + 1] - _ADCOS32[j]) / dl
    a = adcoslat * fm.cosf(d2r * alat_abs)
    dphi = alat_sta - alat_ref
    dlambda = along_sta - along_ref
    dlambda = dlambda * F(60.0)
    dphi = dphi * F(60.0)
    return F(b * dphi), F(a * dlambda)


# ----------------------------------------------------------------------------- distances to a fault


def find_h(rx, rz, w1, w2, s1, s2, h=0.0, icase=0):
    """Distance in the fault plane from (rx, rz) to the rectangle s1 <= x <= s2, w1 <= z <= w2.

    Returns (h, icase) with icase the Kaklamanos et al. case 1 to 9. If no region matches (NaN
    input) Fortran prints a message and leaves h and icase unchanged: here the values passed in
    are returned.
    """
    rx, rz, w1, w2, s1, s2 = (F(v) for v in (rx, rz, w1, w2, s1, s2))
    if rx <= s1 and rz <= w1:
        return fm.sqrtf((s1 - rx) * (s1 - rx) + (w1 - rz) * (w1 - rz)), 7
    if rz <= w1 and rx >= s1 and rx <= s2:
        return w1 - rz, 4
    if rx >= s2 and rz <= w1:
        return fm.sqrtf((rx - s2) * (rx - s2) + (w1 - rz) * (w1 - rz)), 1
    if rx >= s2 and rz >= w1 and rz <= w2:
        return rx - s2, 2
    if rx >= s2 and rz >= w2:
        return fm.sqrtf((rx - s2) * (rx - s2) + (rz - w2) * (rz - w2)), 3
    if rz >= w2 and rx >= s1 and rx <= s2:
        return rz - w2, 6
    if rz >= w2 and rx <= s1:
        return fm.sqrtf((s1 - rx) * (s1 - rx) + (rz - w2) * (rz - w2)), 9
    if rx <= s1 and rz >= w1 and rz <= w2:
        return s1 - rx, 8
    if rx >= s1 and rx <= s2 and rz >= w1 and rz <= w2:
        return F(0.0), 5
    print(" ERROR: Region not found in find_h")
    return h, icase


@dataclass
class Dist3df:
    """Outputs of dist_3df (names as in Fortran)."""

    d_jb: float
    az_jb: float
    d_cd2f: float
    az_cd2f: float
    d_c: float
    az_c: float
    d_sta_n: float
    d_sta_e: float
    icase_cd2f: int
    icase_c: int
    icase_jb: int


def dist_3df(alat_sta, along_sta, alat_ref, along_ref, h_ref, strike_f, dip_f, w1, w2, s1, s2,
             h_min_c):
    """Joyner-Boore, closest (cd2f) and Campbell distances from a station to a rectangular fault.

    The fault has its reference point at (alat_ref, along_ref) at depth h_ref (km), strike and dip
    in degrees, and edges at w1, w2 (km along dip from the reference point) and s1, s2 (along strike).
    h_min_c is Campbell's minimum depth (3 km). Returns Dist3df. az_cd2f and az_c are 999.9 (not
    implemented in Fortran). Raises ValueError where Fortran stops (icase_jb outside 1 to 9).
    """
    alat_sta, along_sta, alat_ref, along_ref = F(alat_sta), F(along_sta), F(alat_ref), F(along_ref)
    h_ref, strike_f, dip_f = F(h_ref), F(strike_f), F(dip_f)
    w1, w2, s1, s2, h_min_c = F(w1), F(w2), F(s1), F(s2), F(h_min_c)
    pi = fm.pi()
    dtor = pi / F(180.0)
    fstrike = dtor * strike_f
    fdip = dtor * dip_f
    ix = [fm.cosf(fstrike), fm.sinf(fstrike), F(0.0)]
    iy = [-fm.sinf(fstrike) * fm.sinf(fdip), fm.cosf(fstrike) * fm.sinf(fdip), -fm.cosf(fdip)]
    iz = [-fm.sinf(fstrike) * fm.cosf(fdip), fm.cosf(fstrike) * fm.cosf(fdip), fm.sinf(fdip)]
    dn, de = deg2km_f(alat_sta, along_sta, alat_ref, along_ref)
    dist_sta = [dn, de, -h_ref]
    rx = ry = rz = F(0.0)
    for i in range(3):
        rx = rx + dist_sta[i] * ix[i]
        ry = ry + dist_sta[i] * iy[i]
        rz = rz + dist_sta[i] * iz[i]
    h_cd2f, icase_cd2f = find_h(rx, rz, w1, w2, s1, s2)
    d2top_c = h_min_c
    d2top = h_ref + w1 * iz[2]
    if d2top < d2top_c and iz[2] != 0.0:
        w1_c = (d2top_c - h_ref) / iz[2]
    else:
        w1_c = w1
    h_c, icase_c = find_h(rx, rz, w1_c, w2, s1, s2)
    az_cd2f = F(999.9)
    az_c = F(999.9)
    s1_jb, s2_jb = s1, s2
    w1_jb = w1 * fm.cosf(fdip)
    w2_jb = w2 * fm.cosf(fdip)
    rx_jb = rx
    rz_jb = -fm.sinf(fstrike) * dist_sta[0] + fm.cosf(fstrike) * dist_sta[1]
    h_jb, icase_jb = find_h(rx_jb, rz_jb, w1_jb, w2_jb, s1_jb, s2_jb)
    d_cd2f = fm.sqrtf(h_cd2f * h_cd2f + ry * ry)
    d_c = fm.sqrtf(h_c * h_c + ry * ry)
    d_jb = h_jb
    if icase_jb in (1, 2, 3):
        az_jb = fm.atan2f(rz_jb - w1_jb, rx_jb - s2_jb) / dtor
    elif icase_jb == 4:
        az_jb = F(-90.0)
    elif icase_jb in (5, 6):
        az_jb = F(90.0)
    elif icase_jb in (7, 8, 9):
        az_jb = fm.atan2f(rz_jb - w1_jb, rx_jb - s1_jb) / dtor
    else:
        raise ValueError(" Computing az_jb in dist_3df, icase_jb /= 1-9; QUIT!")
    return Dist3df(d_jb, az_jb, d_cd2f, az_cd2f, d_c, az_c, dn, de, icase_cd2f, icase_c, icase_jb)


# ----------------------------------------------------------------------------- reff subprograms


def find_distance_and_azimuth(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag):
    """Distance (km) and azimuth (degrees) of the site from the fault origin.

    isitecoordflag 1: site given as latitude and longitude, 2: as distance and azimuth (returned as
    is), anything else: north and east kilometres. Ports findDistanceAndAzimuth. Returns (epi, azi).
    """
    fault_lat, fault_lon, site_lat, site_lon = F(fault_lat), F(fault_lon), F(site_lat), F(site_lon)
    pi = fm.pi()
    d2r = pi / F(180.0)
    if isitecoordflag == 1:
        re = F(6371.0)
        alat = (fault_lat + site_lat) / F(2.0)
        alat_radians = d2r * alat
        dlat = site_lat - fault_lat
        dlon = site_lon - fault_lon
        r1 = d2r * re * (site_lat - fault_lat)
        two = F(2.0)
        epi = d2r * re * fm.sqrtf(fm.powf(dlat, two)
                                 + fm.powf(fm.cosf(alat_radians), two) * fm.powf(dlon, two))
        if r1 >= epi:
            azi_radians = pi
        else:
            azi_radians = fm.acosf(r1 / epi)
        if dlon <= 0.0:
            azi_radians = F(2.0) * pi - azi_radians
        azi = azi_radians / d2r
    elif isitecoordflag == 2:
        epi = site_lat
        azi = site_lon
    else:
        xn, xe = site_lat, site_lon
        epi = fm.sqrtf(xn * xn + xe * xe)
        azi = F(180.0) * fm.atan2f(xe, xn) / pi
        if azi < 0.0:
            azi = F(360.0) + azi
    return F(epi), F(azi)


def find_subfault_distance(R, h, fault_strike, fi2, fault_dip, dl, dw, i, j):
    """Distance from the centre of subfault (i, j) (1-based) to the site. Ports findSubfaultDistance."""
    R, h, fault_strike, fi2, fault_dip = F(R), F(h), F(fault_strike), F(fi2), F(fault_dip)
    dl, dw = F(dl), F(dw)
    pi = fm.pi()
    d2r = pi / F(180.0)
    a90_faultdip_radians = d2r * (F(90.0) - fault_dip)
    phi2_strike_radians = d2r * (fi2 - fault_strike)
    two = F(2.0)
    t1 = R * fm.cosf(phi2_strike_radians) - (two * F(i) - F(1)) * dl / two
    t2 = R * fm.sinf(phi2_strike_radians) - (two * F(j) - F(1)) * dw / two * fm.sinf(a90_faultdip_radians)
    t3 = -h - (two * F(j) - F(1)) * dw / two * fm.cosf(a90_faultdip_radians)
    return fm.sqrtf(fm.powf(t1, two) + fm.powf(t2, two) + fm.powf(t3, two))  # t**2. is powf


def site_coords_in_degrees(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag):
    """Site latitude and longitude in degrees from the coordinates of the control file.

    Flag 1: already degrees. Flag 2: distance and azimuth. Otherwise north and east km. Returns
    float32 (site_lat_degrees, site_lon_degrees).
    """
    site_lat, site_lon = F(site_lat), F(site_lon)
    dtor = fm.pi() / F(180.0)
    if isitecoordflag == 1:
        return site_lat, site_lon
    if isitecoordflag == 2:
        xn = site_lat * fm.cosf(dtor * site_lon)
        xe = site_lat * fm.sinf(dtor * site_lon)
    else:
        xn, xe = site_lat, site_lon
    return km2deg_f(xn, xe, fault_lat, fault_lon)


@dataclass
class Distances:
    site_lat_degrees: float
    site_lon_degrees: float
    d_jb: float
    d_cd2f: float
    reff: float


def compute_distances(fault_lat, fault_lon, fault_length, fault_width, fault_strike, fault_dip, h,
                      site_lat, site_lon, isitecoordflag, dl, dw, nl, nw, fr1, qr1, s1, ft1, ft2,
                      fr2, qr2, s2, c_q, fq, r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag):
    """Jb distance, closest distance and effective distance of one site. Ports compute_distances.

    Reff solves gsprd_q(Reff) = rms over the nl x nw subfaults of gsprd_q(distance to subfault),
    where gsprd_q = spreading times exp(-pi rmod fq/(c_q Q(fq))). The root is searched between 1
    and 2000 km with tolerance 0.001 km. Returns Distances.
    """
    qf = q_f_setup(fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q)
    q_fq = qf(fq)
    gq = gsprd_q_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq)
    lat_deg, lon_deg = site_coords_in_degrees(fault_lat, fault_lon, site_lat, site_lon,
                                              isitecoordflag)
    h_min_c = F(3.0)
    d3 = dist_3df(lat_deg, lon_deg, fault_lat, fault_lon, h, fault_strike, fault_dip,
                  F(0.0), fault_width, F(0.0), fault_length, h_min_c)
    # Fortran sets fi2 = 0 and then passes it as the azimuth output of findDistanceAndAzimuth, so fi2
    # is the azimuth of the site from the fault origin
    R, fi2 = find_distance_and_azimuth(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag)
    cum_gsprdq = F(0.0)
    nsubfaults = 0
    two = F(2.0)
    for i in range(1, nl + 1):
        for j in range(1, nw + 1):
            nsubfaults += 1
            dist = find_subfault_distance(R, h, fault_strike, fi2, fault_dip, dl, dw, i, j)
            g = gq(dist)
            cum_gsprdq = cum_gsprdq + fm.powf(g, two)
    gsprdq_avg = fm.sqrtf(cum_gsprdq / F(nsubfaults))
    avg = gsprd_q_avg_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq,
                              gsprdq_avg)
    reff = zbrent(avg, F(1.0), F(2000.0), F(0.001))
    avg.deallocate()
    gq.deallocate()
    return Distances(lat_deg, lon_deg, d3.d_jb, d3.d_cd2f, reff)


# ----------------------------------------------------------------------------- control file


@dataclass
class ReffInput:
    """Values returned by getInputParameters (Fortran names)."""

    FaultStrike: float = 0.0
    FaultDip: float = 0.0
    h: float = 0.0
    FaultLat: float = 0.0
    FaultLon: float = 0.0
    move_site: bool = False
    siteLocation: list = field(default_factory=list)  # [[coord1, coord2], ...] per site
    numberOfSites: int = 0
    isitecoordflag: int = 0
    fault_type: str = ""
    FaultLength: float = 0.0
    FaultWidth: float = 0.0
    dl: float = 0.0
    dw: float = 0.0
    nl: int = 0
    nw: int = 0
    nsubs: int = 0
    specify_length: bool = True
    specify_width: bool = True
    stress_ref: float = 0.0
    amag: float = 0.0
    stress: float = 0.0
    fr1: float = 0.0
    qr1: float = 0.0
    s1: float = 0.0
    ft1: float = 0.0
    ft2: float = 0.0
    fr2: float = 0.0
    qr2: float = 0.0
    s2: float = 0.0
    c_q: float = 0.0
    fq: float = 0.0
    r_ref: float = 0.0
    nsprd_segs: int = 0
    rlow: list = field(default_factory=list)
    a_s: list = field(default_factory=list)
    b_s: list = field(default_factory=list)
    m_s: list = field(default_factory=list)
    f_stem: str = ""


# Wells and Coppersmith (1994) regressions: log10 of length and width against magnitude.
_WC_LENGTH = {"S": (-2.57, 0.62), "R": (-2.42, 0.58), "N": (-1.88, 0.50), "U": (-2.44, 0.59)}
_WC_WIDTH = {"S": (-0.76, 0.27), "R": (-1.61, 0.41), "N": (-1.14, 0.35), "U": (-1.01, 0.32)}


def _wc(table, ftype, amag):
    a, b = table.get(ftype, table["U"])
    return fm.powf(F(10.0), F(a) + F(b) * amag)


def get_input_parameters(rec, echo=True):
    """Read the reff control file from rec (a Records). Ports getInputParameters.

    Raises ValueError where Fortran stops: wrong control file date, or move_site requested with a
    fault strike other than zero. echo prints the lines Fortran prints to the screen.
    """
    d2r = fm.pi() / F(180.0)
    p = ReffInput()
    rec.skipcmnt()
    version_in, _ = trim_c(rec.read_a(30).ljust(30))
    if version_in.strip(" ") != CASE_VERSION:
        print(" The control file has the wrong version number; STOP!")
        raise ValueError("The control file has the wrong version number")
    rec.skipcmnt()
    p.amag, p.stress = rec.read_list("ff")
    rec.skipcmnt()
    p.FaultLat, p.FaultLon = rec.read_list("ff")
    rec.skipcmnt()
    p.FaultStrike, p.FaultDip, p.h = rec.read_list("fff")
    rec.skipcmnt()
    ft = rec.read_a(10).ljust(10)
    ft, _ = trim_c(ft)
    p.fault_type = upstr(ft[:1]) + ft[1:]
    rec.skipcmnt()
    p.FaultLength, p.FaultWidth, p.dl, p.dw, p.stress_ref = rec.read_list("fffff")
    stress_factor = fm.powf(p.stress_ref / p.stress, F(1.0) / F(3.0))
    p.specify_length = True
    p.specify_width = True
    ftype = p.fault_type[:1]
    if p.FaultLength == 0.0:
        p.specify_length = False
        p.FaultLength = stress_factor * _wc(_WC_LENGTH, ftype, p.amag)
    if p.FaultWidth == 0.0:
        p.specify_width = False
        p.FaultWidth = stress_factor * _wc(_WC_WIDTH, ftype, p.amag)
    p.nl = int(p.FaultLength / p.dl)
    if p.nl < 1:
        p.nl = 1
    p.nw = int(p.FaultWidth / p.dw)
    if p.nw < 1:
        p.nw = 1
    p.nsubs = p.nl * p.nw
    p.dl = p.FaultLength / F(p.nl)
    p.dw = p.FaultWidth / F(p.nw)
    rec.skipcmnt()
    (p.r_ref,) = rec.read_list("f")
    (p.nsprd_segs,) = rec.read_list("i")
    for _ in range(p.nsprd_segs):
        r, a, b, m = rec.read_list("ffff")
        p.rlow.append(r)
        p.a_s.append(a)
        p.b_s.append(b)
        p.m_s.append(m)
    rec.skipcmnt()
    (p.fr1, p.qr1, p.s1, p.ft1, p.ft2, p.fr2, p.qr2, p.s2, p.c_q) = rec.read_list("f" * 9)
    rec.skipcmnt()
    (p.fq,) = rec.read_list("f")
    rec.skipcmnt()
    p.f_stem, _ = trim_c(rec.read_a(120).ljust(120))
    p.f_stem = p.f_stem.rstrip(" ")
    rec.skipcmnt()
    p.numberOfSites, p.isitecoordflag = rec.read_list("ii")
    if echo:
        print(ld_line(" Type of coordinates (1=lat,long; 2=R,Az; 3=N,E):", p.isitecoordflag))
    rec.skipcmnt()
    for i in range(p.numberOfSites):
        c1, c2 = rec.read_list("ff")
        p.siteLocation.append([c1, c2])
        if echo:
            print(ld_line(" SiteLat,SiteLon for Site #", i + 1, " = ", c1, c2))
    rec.skipcmnt()
    buf_in = upstr(rec.read_a(10).ljust(10))
    buf_in, _ = trim_c(buf_in)
    p.move_site = buf_in[:1] == "Y"
    if p.move_site and p.FaultStrike != 0.0:
        print(" ERROR: Cannot request move site if the fault strike .ne. 0.0; QUITTING")
        raise ValueError("Cannot request move site if the fault strike is not 0.0")
    flag_in = p.isitecoordflag
    for loc in p.siteLocation:
        if p.move_site and flag_in == 1:
            pass  # Fortran: "eventually might do something with this case"
        elif p.move_site and flag_in == 2:
            p.isitecoordflag = 3
            r, az = loc
            xn = r * fm.cosf(d2r * az)
            xe = r * fm.sinf(d2r * az)
            loc[0] = p.FaultLength / F(2.0) + xn
            loc[1] = xe
        elif p.move_site and flag_in == 3:
            if loc[0] == 0.0:
                loc[0] = p.FaultLength / F(2.0)
            if loc[1] == 0.0:
                loc[0] = p.FaultLength + loc[0]
    return p


def write_par(p):
    """Lines of the parameters file. Ports writePar; p is a ReffInput (after the move of the sites)."""
    out = []
    out.append("         modeling parameters     ")
    out.append("Fault Strike              = " + f_(8, 2, p.FaultStrike))
    out.append("Fault dip                 = " + f_(8, 2, p.FaultDip))
    out.append("Fault depth to upper edge = " + f_(8, 2, p.h))
    ft = p.fault_type[:1]
    if not p.specify_length:
        out.append(" Fault length from Wells and Coppersmith for fault type " + ft
                   + ", using a reference stress of " + " " + f_(6, 1, p.stress_ref))
    out.append("Fault Length              = " + f_(8, 2, p.FaultLength))
    if not p.specify_width:
        out.append(" Fault width from Wells and Coppersmith for fault type " + ft
                   + ", using a reference stress of " + " " + f_(6, 1, p.stress_ref))
    out.append("Fault Width               = " + f_(8, 2, p.FaultWidth))
    out.append("FaultLat                  = " + f_(8, 2, p.FaultLat))
    out.append("FaultLon                  = " + f_(8, 2, p.FaultLon))
    for i, (c1, c2) in enumerate(p.siteLocation, 1):
        out.append("For site " + i_(3, i) + " siteLocation coordinates 1&2 = "
                   + " " + f_(8, 2, c1) + " " + f_(8, 2, c2))
    if p.move_site:
        out.append("Site was moved to midpoint or end of surface projection of upper edge of fault")
    out.append("No.of subs along strike   = " + i_(8, p.nl))
    out.append("No.of subs along dip      = " + i_(8, p.nw))
    out.append("subfault length           = " + f_(8, 2, p.dl))
    out.append("subfault width            = " + f_(8, 2, p.dw))
    dash = "-----------------------------------------------"
    out.append(dash)
    out.append("Mag.                      = " + f_(8, 2, p.amag))
    out.append(dash)
    out.append("stress parameter (bars)   = " + f_(8, 2, p.stress))
    out.append(dash)
    out.append(" qr1, s1, ft1, ft2, fr2, qr2, s2, c_q = ")
    out.append(ld_line(p.qr1, p.s1, p.ft1, p.ft2, p.fr2, p.qr2, p.s2, p.c_q))
    out.append(" fq = ")
    out.append(ld_line(p.fq))
    out.append(dash)
    out.append(" i, nsprd_segs, r_ref, rlow, a_s, b_s, m_s")
    for i in range(p.nsprd_segs):
        out.append(ld_line(i + 1, p.nsprd_segs, p.r_ref, p.rlow[i], p.a_s[i], p.b_s[i], p.m_s[i]))
    return out


_DIST_HEADER_ITEMS = [
    (4, "m"), (1, "stress"), (7, "fl"), (7, "fw"), (3, "dip"), (5, "h"), (2, "nl"), (2, "nw"),
    (1, "isite"), (1, "sitecoord(1)"), (1, "sitecoord(2)"), (1, "isitecoordflag"),
    (1, "site_lat_degrees"), (1, "site_lon_degrees"), (5, "d_jb"), (3, "d_cd2f"), (5, "reff"),
]


def distances_header():
    """The header line of the distances file."""
    return "".join(" " * n + s for n, s in _DIST_HEADER_ITEMS)


def distances_row(p, isite, d):
    """One data line of the distances file for site number isite (1-based) with Distances d."""
    loc = p.siteLocation[isite - 1]
    return (" " + f_(4, 2, p.amag) + " " + f_(6, 1, p.stress) + " " + f_(8, 2, p.FaultLength)
            + " " + f_(8, 2, p.FaultWidth) + " " + f_(5, 1, p.FaultDip) + " " + f_(5, 2, p.h)
            + " " + i_(3, p.nl) + " " + i_(3, p.nw) + " " + i_(5, isite)
            + " " * 4 + f_(9, 3, loc[0]) + " " * 4 + f_(9, 3, loc[1])
            + " " * 14 + i_(1, p.isitecoordflag)
            + " " * 8 + f_(9, 3, d.site_lat_degrees) + " " * 8 + f_(9, 3, d.site_lon_degrees)
            + " " + f_(8, 2, d.d_jb) + " " + f_(8, 2, d.d_cd2f) + " " + f_(8, 2, d.reff))


def run_reff(ctl_file, outdir=".", echo=True):
    """The program Compute_Reff: read ctl_file and write the two output files into outdir.

    Output files are <f_stem>_parameters.out and <f_stem>_distances.out, f_stem from the control
    file. Returns (ReffInput, list of Distances). The Fortran program prompts for the control
    file name, which is the argument here.
    """
    rec = Records.from_file(ctl_file)
    p = get_input_parameters(rec, echo=echo)
    stem = os.path.join(outdir, p.f_stem)
    with open(stem + "_parameters.out", "w") as fh:
        for ln in write_par(p):
            fh.write(ln + "\n")
    results = []
    with open(stem + "_distances.out", "w") as fh:
        fh.write(distances_header() + "\n")
        for isite in range(1, p.numberOfSites + 1):
            loc = p.siteLocation[isite - 1]
            if echo:
                print(ld_line("Working on Site #", isite, loc[0], loc[1]))
            d = compute_distances(p.FaultLat, p.FaultLon, p.FaultLength, p.FaultWidth,
                                  p.FaultStrike, p.FaultDip, p.h, loc[0], loc[1], p.isitecoordflag,
                                  p.dl, p.dw, p.nl, p.nw, p.fr1, p.qr1, p.s1, p.ft1, p.ft2, p.fr2,
                                  p.qr2, p.s2, p.c_q, p.fq, p.r_ref, p.nsprd_segs, p.rlow, p.a_s,
                                  p.b_s, p.m_s, p.amag)
            fh.write(distances_row(p, isite, d) + "\n")
            results.append(d)
    return p, results
