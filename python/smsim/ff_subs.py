"""Routines of ff_subprograms.for that differ from the copies in reff_included_subprograms.for.

ff_subprograms.for is the file of finite-fault subprograms (dated 04/28/15 to 12/20/19). No SMSIM program
includes it. The routines in it that are textually the same as the main-library versions (km2deg_f,
deg2km_f, yintrf, locate_d, gsprd_f, gsprd_q_f, gsprd_q_avg_f, with their entry points) are ported once
in smsim.reff, and tests/test_ff_subs.py checks those functions against the ff_subprograms.for build
too. This module holds the versions of the four routines that the diff reports as different, with Boore's
names:

    zbrent(func, x1, x2, tol)   the main-library zbrent (reff) PAUSEs when the root is not bracketed and
                                after 100 iterations. This version writes a message and STOPs in the first
                                case (FortranRuntimeError) and writes a message and returns b in the
                                second (04/28/15 change). Same arithmetic otherwise.
    dist_3df(cartesian_coordinates, N_sta, E_sta, N_ref, E_ref, h_ref, ...)
                                the main-library dist_3df takes latitude and longitude. This version takes
                                a flag: station and reference as km north and east (Cartesian) or as
                                latitude and longitude, and returns two more quantities, rx_nga (distance
                                perpendicular to strike, positive on the hanging wall) and ry0_nga (the
                                distance along strike beyond the fault ends, Abrahamson et al. 2014).
                                It also writes two DEBUG lines to the screen at every call, which the
                                port prints too.
    find_h(rx, rz, w1, w2, s1, s2)
                                the code is the same as in the main library. Only the declarations differ
                                (implicit none, explicit REAL and INTEGER), which does not change the
                                result. It calls smsim.reff.find_h.
    q_f_setup(...)              the code is the same as in the main library. Only blanks, tabs and the end
                                of file character differ. It is smsim.reff.q_f_setup.

Everything is float32 with the operation order of the Fortran, as in smsim.reff.
"""

import math
from dataclasses import dataclass

import numpy as np

from . import f32math as fm
from . import reff
from .fortran_io import FortranRuntimeError, FortranValueError, fstop, ld_line

F = np.float32

q_f_setup = reff.q_f_setup


def zbrent(func, x1, x2, tol):
    """Root of func between x1 and x2 by Brent's method (Numerical Recipes zbrent, ff_subprograms.for), float32.

    func takes and returns a float32. If the root is not bracketed the Fortran writes
    ' root must be bracketed for zbrent; STOPPING EXECUTION' and stops (FortranRuntimeError here, after
    printing the message). After 100 iterations it writes ' zbrent exceeding maximum iterations' and returns
    the current b.
    """
    ITMAX = 100
    EPS = F(3.0e-8)
    a, b = F(x1), F(x2)
    tol = F(tol)
    fa, fb = F(func(a)), F(func(b))
    if (fa > 0 and fb > 0) or (fa < 0 and fb < 0):
        fstop(ld_line(" root must be bracketed for zbrent; STOPPING EXECUTION"), kind=FortranRuntimeError)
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
    print(ld_line(" zbrent exceeding maximum iterations"))
    return b


def find_h(rx, rz, w1, w2, s1, s2, h=0.0, icase=0):
    """Distance in the fault plane from (rx, rz) to the rectangle s1 <= x <= s2, w1 <= z <= w2 (ff_subprograms.for).

    Returns (h, icase) with icase the Kaklamanos et al. case 1 to 9. Same code as smsim.reff.find_h. With NaN
    input no region matches: the message is printed and the h and icase passed in are returned (Fortran
    leaves them unset).
    """
    return reff.find_h(rx, rz, w1, w2, s1, s2, h, icase)


@dataclass
class Dist3df:
    """Outputs of dist_3df (names as in Fortran)."""

    d_jb: float
    az_jb: float
    rx_nga: float
    ry0_nga: float
    d_cd2f: float
    az_cd2f: float
    d_c: float
    az_c: float
    d_sta_n: float
    d_sta_e: float
    icase_cd2f: int
    icase_c: int
    icase_jb: int


def dist_3df(cartesian_coordinates, N_sta, E_sta, N_ref, E_ref, h_ref, strike_f, dip_f, w1, w2, s1, s2,
             h_min_c):
    """Joyner-Boore, closest (cd2f) and Campbell distances, rx_nga and ry0_nga from a station to a rectangular fault.

    Ports dist_3df of ff_subprograms.for. N_sta, E_sta, N_ref, E_ref are km north and east when
    cartesian_coordinates is True, latitude and longitude in degrees otherwise. The reference point is at depth
    h_ref (km) in the fault plane, strike_f and dip_f are in degrees, w1, w2 (along dip) and s1, s2 (along
    strike) are km from the reference point, h_min_c is Campbell's minimum depth (3 km). Returns Dist3df.
    az_cd2f and az_c are 999.9 (not implemented in Fortran). Prints the two DEBUG lines of the Fortran.
    Raises FortranValueError where Fortran stops (icase_jb outside 1 to 9, reachable only through the
    message of find_h, where Fortran icase is unset).
    """
    N_sta, E_sta, N_ref, E_ref = F(N_sta), F(E_sta), F(N_ref), F(E_ref)
    h_ref, strike_f, dip_f = F(h_ref), F(strike_f), F(dip_f)
    w1, w2, s1, s2, h_min_c = F(w1), F(w2), F(s1), F(s2), F(h_min_c)
    pi = fm.pi()
    dtor = pi / F(180.0)
    fstrike = dtor * strike_f
    fdip = dtor * dip_f
    ix = [fm.cosf(fstrike), fm.sinf(fstrike), F(0.0)]
    iy = [-fm.sinf(fstrike) * fm.sinf(fdip), fm.cosf(fstrike) * fm.sinf(fdip), -fm.cosf(fdip)]
    iz = [-fm.sinf(fstrike) * fm.cosf(fdip), fm.cosf(fstrike) * fm.cosf(fdip), fm.sinf(fdip)]
    if cartesian_coordinates:
        dn = N_sta - N_ref
        de = E_sta - E_ref
    else:
        dn, de = reff.deg2km_f(N_sta, E_sta, N_ref, E_ref)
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
    rx_nga = rz_jb - w1_jb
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
        fstop(ld_line(" Computing az_jb in dist_3df, icase_jb /= 1-9; QUIT!"), kind=FortranValueError)
    if icase_jb in (2, 3):
        ry0_nga = rx_jb - s2_jb
    elif icase_jb in (8, 9):
        ry0_nga = abs(rx_jb - s1_jb)
    else:
        ry0_nga = F(0.0)
    print(" In dist_3df, icase_jb, rx_jb, s2_jb, s1_jb, ry0_nga, rx_nga = ")
    print(ld_line(icase_jb, rx_jb, s2_jb, s1_jb, ry0_nga, rx_nga))
    return Dist3df(d_jb, az_jb, rx_nga, ry0_nga, d_cd2f, az_cd2f, d_c, az_c, dn, de, icase_cd2f, icase_c,
                   icase_jb)
