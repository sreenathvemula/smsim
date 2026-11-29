"""Fast effective distance (counterpart of `smsim.reff.compute_distances`).

The program reff finds, for each site, the distance Reff at which the point-source spreading and anelastic factor equals the
rms of that factor over the subfaults of the fault. The reference does this with float32 scalar operations and one Python call
per subfault and per evaluation of the root finder. Here the factor is evaluated for all subfaults with numpy (float64) and
the root is found with Brent's method (the algorithm of `smsim.reff.zbrent`, Numerical Recipes zbrent) on Python floats.

Same arguments and result as the reference. The site coordinates, the Joyner-Boore and closest distances and the azimuth come from
the reference functions. The root agrees with the reference to the tolerance of the root finder (0.001 km, see the test).
"""

import math

import numpy as np

from .. import f32math as fm
from ..fortran_io import fpause
from ..reff import (Distances, dist_3df, find_distance_and_azimuth, q_f_setup, site_coords_in_degrees)

F = np.float32


def _gsprd_arrays(r_ref, nseg, rlow, a_s, b_s, m_s, amag):
    """Segment tables of gsprd_f: rlow, slope, effective amplitude at the start of each segment (float64)."""
    n = int(nseg)
    rl = np.array(rlow[:n], dtype=float)
    a = np.array(a_s[:n], dtype=float)
    b = np.array(b_s[:n], dtype=float)
    m = np.array(m_s[:n], dtype=float)
    slope = a + b * (amag - m)
    geff = np.empty(n)
    geff[0] = r_ref / rl[0]
    for i in range(1, n):
        geff[i] = geff[i - 1] * (rl[i] / rl[i - 1]) ** slope[i - 1]
    return rl, slope, geff


def _gsprd_q(r, rl, slope, geff, c_q, q_fq, fq, pi):
    """gsprd_q_f for an array r (km): piecewise power-law spreading times exp(-pi r fq / (c_q Q(fq)))."""
    n = rl.size
    j = np.where(r <= rl[0], 0, np.where(r >= rl[n - 1], n - 1, np.searchsorted(rl, r, side="right") - 1))
    g = geff[j] * (r / rl[j]) ** slope[j]
    return g * np.exp(-pi * (r / (c_q * q_fq)) * fq)


def _zbrent(func, x1, x2, tol):
    """Brent's method on Python floats (the algorithm of smsim.reff.zbrent)."""
    itmax, eps = 100, 3.0e-8
    a, b = x1, x2
    fa, fb = func(a), func(b)
    if (fa > 0 and fb > 0) or (fa < 0 and fb < 0):
        fpause("root must be bracketed for zbrent")
    c, fc = b, fb
    d = e = 0.0
    for _ in range(itmax):
        if (fb > 0 and fc > 0) or (fb < 0 and fc < 0):
            c, fc = a, fa
            d = b - a
            e = d
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        tol1 = 2.0 * eps * abs(b) + 0.5 * tol
        xm = 0.5 * (c - b)
        if abs(xm) <= tol1 or fb == 0:
            return b
        if abs(e) >= tol1 and abs(fa) > abs(fb):
            s = fb / fa
            if a == c:
                p = 2.0 * xm * s
                q = 1.0 - s
            else:
                q = fa / fc
                r = fb / fc
                p = s * (2.0 * xm * q * (q - r) - (b - a) * (r - 1.0))
                q = (q - 1.0) * (r - 1.0) * (s - 1.0)
            if p > 0:
                q = -q
            p = abs(p)
            if 2.0 * p < min(3.0 * xm * q - abs(tol1 * q), abs(e * q)):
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
        b = b + d if abs(d) > tol1 else b + math.copysign(tol1, xm)
        fb = func(b)
    fpause("zbrent exceeding maximum iterations")


def compute_distances_fast(fault_lat, fault_lon, fault_length, fault_width, fault_strike, fault_dip, h, site_lat, site_lon,
                           isitecoordflag, dl, dw, nl, nw, fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q, fq, r_ref, nsprd_segs,
                           rlow, a_s, b_s, m_s, amag):
    """Drop-in for `smsim.reff.compute_distances` (see the module docstring)."""
    qf = q_f_setup(fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q)
    q_fq = float(qf(fq))
    lat_deg, lon_deg = site_coords_in_degrees(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag)
    d3 = dist_3df(lat_deg, lon_deg, fault_lat, fault_lon, h, fault_strike, fault_dip, F(0.0), fault_width, F(0.0), fault_length,
                  F(3.0))
    R, fi2 = find_distance_and_azimuth(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag)
    # distance from the centre of every subfault (i, j) to the site: the formula of find_subfault_distance, for arrays
    pi = float(fm.pi())
    d2r = float(F(pi) / F(180.0))
    a90 = d2r * (90.0 - float(fault_dip))
    phi2 = d2r * (float(fi2) - float(fault_strike))
    i = np.arange(1, nl + 1, dtype=float)[:, None]
    j = np.arange(1, nw + 1, dtype=float)[None, :]
    t1 = float(R) * math.cos(phi2) - (2.0 * i - 1.0) * float(dl) / 2.0
    t2 = float(R) * math.sin(phi2) - (2.0 * j - 1.0) * float(dw) / 2.0 * math.sin(a90)
    t3 = -float(h) - (2.0 * j - 1.0) * float(dw) / 2.0 * math.cos(a90)
    dist = np.sqrt(t1 * t1 + t2 * t2 + t3 * t3)
    rl, slope, geff = _gsprd_arrays(float(r_ref), nsprd_segs, rlow, a_s, b_s, m_s, float(amag))
    cq = float(c_q)
    with np.errstate(all="ignore"):
        g = _gsprd_q(dist.ravel(), rl, slope, geff, cq, q_fq, float(fq), pi)
        avg_sq = float(np.sqrt(np.sum(g * g) / g.size))
    n = rl.size

    def func(r):
        k = 0 if r <= rl[0] else (n - 1 if r >= rl[n - 1] else int(np.searchsorted(rl, r, side="right")) - 1)
        gs = geff[k] * (r / rl[k]) ** slope[k]
        return gs * math.exp(-pi * (r / (cq * q_fq)) * float(fq)) - avg_sq

    reff = _zbrent(func, 1.0, 2000.0, 0.001)
    return Distances(lat_deg, lon_deg, d3.d_jb, d3.d_cd2f, F(reff))
