"""Path terms: finite-fault distance, geometrical spreading and anelastic attenuation Q.

Public API (f in Hz may be a scalar or an array, distances in km)
    h4rjb2rrup_f(rjb, amag, case, mech, m1, h1, m2, h2, c1, c2, c3) -> h (km), for Rrup = sqrt(Rjb^2 + h^2)
    rmod_calc(r, amag, params)          -> (rmod, f_ff)   finite-fault factor and point-source distance
    gsprd_sub(rmod, r_ref, rlow, a_s, b_s, m_s, amag) -> (slope, gsprd)   piecewise power law
    gsprd_func(rmod, r_ref, rlow, a_s, b_s, m_s, amag) -> gsprd
    gsprd_generalized_stafford(rmod, r_ref, g1, rt, g2, xi) -> gsprd
    gsprd_optimal_stafford(rmod, rrup, r_ref, g1, rt, g2)   -> gsprd
    gsprd_freq(f, r, r_ref, i_gsprd_option, r1, pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf,
               pgsprd_r_gt_r1, ft1, ft2)  -> frequency-dependent spreading (options 1 to 5)
    gsprd_pwr_dmb(f, r, r1, eta_lf, eta_hf, eta_gt, ft1, ft2) -> exponent used by option 2
    delta_gma_nov2011(f, r)             -> term of option 1
    q(f, params, amag)                  -> quality factor Q(f)
    const_am0_gsprd(params, am0, amag, rmod, rrup) -> GsprdConst  (frequency-independent factor)

Fortran behaviour that is not a plain function of the arguments:
  - gsprd_freq overwrites r_ref (option 2) and r1_dmb_gsprd (option 1), which are COMMON variables of
    spect_amp. gsprd_freq itself takes r_ref as an argument and hardwires 1.0 for option 2;
    spectrum.gsprd_freq_side_effects applies the overwrite to the Params.
  - q keeps qt1, qt2 and st from its first call (SAVE). q recomputes them on every call unless it is given
    a QCache, which reproduces the Fortran cache.
  - Fortran stops with a message for an invalid option. Here fstop prints the message and raises a ValueError.
"""

from dataclasses import dataclass

import numpy as np

from .fortran_io import fstop, ld_int, ld_str

from .constants import PI
from .f32math import expf, log10f, logf, powf, real_range_vec, sqrtf
from .util import fmax, locate

_f32 = np.float32


# ---------------------------------------------------------------- finite-fault distance
def h4rjb2rrup_f(rjb, amag, case_h4rjb2rrup, mech, m1, h1, m2, h2, c1, c2, c3):
    """Pseudodepth h (km) for converting Rjb to Rrup, Rrup = sqrt(Rjb**2 + h**2).

    Ports h4rjb2rrup_f. case 0: no conversion (h = 0). Case 1: h = h1 for M <= m1, h2 for
    M >= m2, else h1 + c1*(M-m1) + c2*(M-m1)**2 + c3*(M-m1)**3. Case 2: CY14 Ztor(M), with the
    reverse-slip equation if mech == 3. rjb is unused (kept for the Fortran signature). REAL arithmetic.
    """
    F = _f32
    if case_h4rjb2rrup == 0:
        return 0.0
    with np.errstate(all="ignore"):
        if case_h4rjb2rrup == 1:
            amag, m1, h1, m2, h2, c1, c2, c3 = (F(v) for v in (amag, m1, h1, m2, h2, c1, c2, c3))
            if amag <= m1:
                return float(h1)
            if amag >= m2:
                return float(h2)
            d = amag - m1  # REAL arithmetic in the Fortran order: **2 and **3 are products
            return float(h1 + c1 * d + c2 * (d * d) + c3 * (d * d * d))
        if case_h4rjb2rrup == 2:
            amag = F(amag)
            if mech == 3:
                t = fmax(F(2.704) - F(1.226) * fmax(amag - F(5.849), F(0.0)), F(0.0))
            else:
                t = fmax(F(2.673) - F(1.136) * fmax(amag - F(4.970), F(0.0)), F(0.0))
            return float(t * t)
    fstop(ld_str(" Could not find case for iflag; QUITTING"))


def rmod_calc(r, amag, p):
    """Point-source distance rmod (= Rps, km) and finite-fault factor f_ff (km). Ports rmod_calc.

    r is the distance the params file expects (usually Rrup). p is a Params. iflag_f_ff = 0 gives
    f_ff = 0 and rmod = r. iflag 1: rmod = sqrt(r^2 + f_ff^2). iflag 2: rmod = r + f_ff.
    nlines_f_ff selects log10 f_ff = c1 + c2*M (1), two lines (2), two lines joined by a cubic
    over DeltaM (3), the one-equation form of case 3 (999) or Stafford's ln h(M) (1000).
    Returns (rmod, f_ff).

    REAL arithmetic in the order of the Fortran statements, with powf, expf, logf and log10f of the C runtime, so that
    f_ff and rmod equal the Fortran values bit for bit.
    """
    F = _f32
    if p.iflag_f_ff == 0:
        return float(F(r)), 0.0
    with np.errstate(all="ignore"):  # IEEE arithmetic: overflow gives inf instead of raising
        r, m = F(r), F(amag)
        c1, c2, c3, c4 = (F(x) for x in (p.c1_log10_f_ff, p.c2_log10_f_ff, p.c3_log10_f_ff, p.c4_log10_f_ff))
        mh, n, ten = F(p.mh_f_ff), p.nlines_f_ff, F(10.0)
        if n == 1:
            f_ff = powf(ten, c1 + c2 * m)
        elif n == 2:
            f_ff = powf(ten, c1 + c2 * m) if m <= mh else powf(ten, c3 + c4 * m)
        elif n == 3:
            m1t, m2t = F(p.m1t_f_ff), F(p.m2t_f_ff)
            if m <= m1t:
                f_ff = powf(ten, c1 + c2 * m)
            elif m >= m2t:
                f_ff = powf(ten, c3 + c4 * m)
            else:
                m4calc = m - m1t
                # m4calc**2.0 and m4calc**3.0 have a REAL exponent: both are powf calls (gfortran -O0 does not
                # fold m4calc**2.0 to a product: checked in its assembly, and powf and the product differ for some values)
                f_ff = powf(ten, F(p.c0t_f_ff) + F(p.c1t_f_ff) * m4calc + F(p.c2t_f_ff) * powf(m4calc, F(2.0))
                            + F(p.c3t_f_ff) * powf(m4calc, F(3.0)))
        elif n == 999:
            mt = (c1 - c3) / (c4 - c2)
            hx = powf(ten, c1 + c2 * mt)
            hrat = F(p.m1t_f_ff)  # get_params stores hrat (read as dm_f_ff) here for nlines = 999
            ht = hrat * hx
            xi = (c4 - c2) * log10f(F(2.0)) / log10f(hrat)
            f_ff = powf(ten, log10f(ht) + c2 * (m - mt)
                        + (c4 - c2) * (F(1.0) / xi) * log10f((powf(ten, xi * (m - mt)) + F(1.0)) / F(2.0)))
        elif n == 1000:  # Stafford: h_a = c1, h_b = c2, h_e = mh, h_g = c3, h_d = c4
            lnh = c1 + c2 * m + ((c2 - c3) / c4) * logf(F(1.0) + expf(-(c4 * (m - mh))))
            f_ff = expf(lnh)
        else:
            fstop(ld_str(" within rmod_calc, nlines has an invalid value; nlines = ") + ld_int(n),
                  ld_str(" STOP the program!"))
        if p.iflag_f_ff == 1:
            return float(sqrtf(r * r + f_ff * f_ff)), float(f_ff)
        if p.iflag_f_ff == 2:
            return float(r + f_ff), float(f_ff)
    fstop(ld_str(" In rmod_calc, iflag = ") + ld_int(p.iflag_f_ff) + ld_str(" is not valid; QUITTING"))


# ---------------------------------------------------------------- geometrical spreading
def gsprd_sub(rmod, r_ref, rlow, a_s, b_s, m_s, amag):
    """Piecewise power-law spreading. Ports gsprd_sub (gsprd_func is identical).

    Segment i starts at rlow[i] and has slope a_s[i] + b_s[i]*(amag - m_s[i]). The first segment
    also covers rmod below rlow[0] and the last also covers rmod above rlow[-1]. The amplitude is
    1/rlow[0] * r_ref at rlow[0] and continuous across segments. Returns (slope, gsprd) for the
    segment that holds rmod. REAL arithmetic in the Fortran order (powf of the C runtime).
    """
    F = _f32
    rlow, a_s, b_s, m_s = ([F(v) for v in x] for x in (rlow, a_s, b_s, m_s))
    rmod, amag, r_ref = F(rmod), F(amag), F(r_ref)
    nseg = len(rlow)
    with np.errstate(all="ignore"):
        geff = [F(0.0)] * nseg
        geff[0] = r_ref / rlow[0]
        for i in range(1, nseg):
            slope = a_s[i - 1] + b_s[i - 1] * (amag - m_s[i - 1])
            geff[i] = geff[i - 1] * powf(rlow[i] / rlow[i - 1], slope)
        if rmod <= rlow[0]:
            j = 0
        elif rmod >= rlow[-1]:
            j = nseg - 1
        else:
            j = locate(np.asarray(rlow, dtype=float), float(rmod))
        slope = a_s[j] + b_s[j] * (amag - m_s[j])
        return float(slope), float(geff[j] * powf(rmod / rlow[j], slope))


def gsprd_func(rmod, r_ref, rlow, a_s, b_s, m_s, amag):
    """Piecewise power-law spreading (gsprd only). Ports gsprd_func."""
    return gsprd_sub(rmod, r_ref, rlow, a_s, b_s, m_s, amag)[1]


def gsprd_generalized_stafford(rmod, r_ref, g1_gsprd, rt_gsprd, g2_gsprd, xi_gsprd):
    """Generalized Stafford spreading (i_gsprd_option 6). Ports gsprd_generalized_stafford (REAL arithmetic)."""
    F = _f32
    rmod, r_ref, g1, rt, g2, xi = (F(v) for v in (rmod, r_ref, g1_gsprd, rt_gsprd, g2_gsprd, xi_gsprd))
    with np.errstate(all="ignore"):
        x = rmod / r_ref
        xt = rt / r_ref
        return float(expf(g1 * logf(x)
                          + (g2 - g1) * (F(1.0) / xi) * logf((powf(x, xi) + powf(xt, xi)) / (F(1.0) + powf(xt, xi)))))


def gsprd_optimal_stafford(rmod, rrup, r_ref, g1_gsprd, rt_gsprd, g2_gsprd):
    """Optimal Stafford spreading (i_gsprd_option 7). Uses rrup and rmod. Ports gsprd_optimal_stafford (REAL arithmetic)."""
    F = _f32
    rmod, rrup, r_ref, g1, rt, g2 = (F(v) for v in (rmod, rrup, r_ref, g1_gsprd, rt_gsprd, g2_gsprd))
    with np.errstate(all="ignore"):
        # rrup**2.0 is folded to rrup*rrup by the compiler
        return float(expf(g1 * logf(rmod)
                          + F(0.5) * (g2 - g1) * logf((rrup * rrup + rt * rt) / (r_ref * r_ref + rt * rt))))


def gsprd_pwr_dmb(f, r, r1, eta_r_le_r1_lf, eta_r_le_r1_hf, eta_r_gt_r1, ft1, ft2):
    """Distance exponent of DMB frequency-dependent spreading (option 2). Ports gsprd_pwr_dmb.

    Constant eta_r_gt_r1 for r > r1. For r <= r1 it is eta_lf below ft1, eta_hf above ft2 and
    linear in log f between.
    """
    f = np.asarray(f, dtype=float)
    if r > r1:
        return np.full(f.shape, eta_r_gt_r1) if f.ndim else eta_r_gt_r1
    with np.errstate(all="ignore"):
        mid = eta_r_le_r1_lf - ((eta_r_le_r1_lf - eta_r_le_r1_hf) / np.log(ft2 / ft1)) * np.log(f / ft1)
    out = np.where(f <= ft1, eta_r_le_r1_lf, np.where(f <= ft2, mid, eta_r_le_r1_hf))
    return out if f.ndim else float(out)


def delta_gma_nov2011(f, r):
    """Correction term of Atkinson's November 2011 spreading (option 1). Ports delta_gma_nov2011."""
    f = np.asarray(f, dtype=float)
    with np.errstate(all="ignore"):
        b = np.where(f <= 1.0, -0.6, np.where(f >= 3.162, -0.1, -0.6 + np.log10(f)))
    out = 0.7 - np.minimum(0.7, 0.7 * np.exp(b * (r - 1.0)))
    return out if f.ndim else float(out)


_PIDIV2_GSPRD = float(_f32(1.570796))  # literal in gsprd_freq


def gsprd_freq(f, r, r_ref, i_gsprd_option, r1, pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf,
               pgsprd_r_gt_r1, ft1, ft2):
    """Frequency-dependent geometrical spreading for i_gsprd_option 1 to 5. Ports gsprd_freq.

    f (Hz) scalar or array, r = rmod (km). r1 is the DMB hinge distance (option 2) or the
    near-source depth h4gspread (options 4 and 5). Returns an array shaped like f.
    """
    f = np.asarray(f, dtype=float)
    opt = i_gsprd_option
    with np.errstate(all="ignore"):
        if opt == 1:  # GMA, November 2011
            rr1 = min(r, 60.0)
            rr2 = max(r / 60.0, 1.0)
            g = -1.6 * np.log10(rr1) - 0.5 * np.log10(rr2) + delta_gma_nov2011(f, r)
            out = 10.0 ** g
        elif opt == 2:  # DMB, January 2012
            r_ref = 1.0  # hardwired in Fortran
            args = (pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf, pgsprd_r_gt_r1, ft1, ft2)
            if r <= r_ref:
                out = np.full(f.shape, 1.0 / r)
            elif r <= r1:
                out = (r / r_ref) ** gsprd_pwr_dmb(f, r, r1, *args)
            else:
                out = ((r1 / r_ref) ** gsprd_pwr_dmb(f, r1, r1, *args)
                       * (r / r1) ** gsprd_pwr_dmb(f, r, r1, *args))
        elif opt == 3:  # GMA, September 2012
            rt = np.minimum(70.0, 70.0 - np.minimum(57.2 * np.log10(f / 2), 40.0))
            out = np.where(r < rt, (r_ref / r) ** 1.3, (r_ref / rt) ** 1.3 * (rt / r) ** 0.5)
        elif opt in (4, 5):  # Atkinson and Boore (2014), option 5 with 1/R inside 10 km
            h4gspread = r1
            r_hinge = 50.0
            tc = np.maximum(1.0 - 1.429 * np.log10(np.maximum(f, 1.0)), 0.0)
            if r <= r_hinge:
                if r <= h4gspread:
                    clf = 0.2 * np.cos(_PIDIV2_GSPRD * (r - h4gspread) / (1.0 - h4gspread))
                else:
                    clf = 0.2 * np.cos(_PIDIV2_GSPRD * (min(r, r_hinge) - h4gspread)
                                       / (r_hinge - h4gspread))
                if opt == 4:
                    out = 10.0 ** (tc * clf) * (r_ref / r) ** 1.3
                elif r < 10.0:
                    out = 10.0 ** (tc * clf) * (r_ref / r) ** 1.0
                else:
                    out = 10.0 ** (1.3 - 1.0) * 10.0 ** (tc * clf) * (r_ref / r) ** 1.3
            else:
                if opt == 4:
                    g = (r_ref / r_hinge) ** 1.3 * (r_hinge / r) ** 0.5
                else:
                    g = 10.0 ** (1.3 - 1.0) * (r_ref / r_hinge) ** 1.3 * (r_hinge / r) ** 0.5
                out = np.full(f.shape, g)
        elif opt == 0:
            fstop(ld_str(" i_gsprd_option = 0 in call to gsprd_freq, which is not supposed to occur; QUITTING!"))
        else:
            fstop(ld_str(" i_gsprd_option = ") + ld_int(opt)
                  + ld_str(" in call to gsprd_freq, for which there is no CASE; QUITTING!"))
    out = np.asarray(out, dtype=float)
    return out if f.ndim else float(out)


@dataclass
class GsprdConst:
    """Results of const_am0_gsprd (the values it stores in smsim.fi)."""

    const: float  # prtitn*rtp*fs*1e-20/(4 pi rho beta^3 r_ref)
    freq_indep_factor: float  # const*am0*gsprd (gsprd = 1 for options 1 to 5)
    gsprd: float
    slope: float


def const_am0_gsprd(p, am0, amag, rmod, rrup):
    """Frequency-independent amplitude factor: const*am0*gsprd. Ports const_am0_gsprd.

    p is a Params, am0 comes from spect_scale. i_gsprd_option 0 uses gsprd_sub, 6 and 7 use the
    Stafford forms (7 uses rrup), 1 to 5 set gsprd = 1 because spect_amp applies gsprd_freq.
    REAL arithmetic in the order of the Fortran statements.
    """
    F = _f32
    with np.errstate(all="ignore"):  # rho, beta or r_ref = 0 give an infinite const, as in Fortran
        pi, beta = F(PI), F(p.beta)
        const = (F(p.prtitn) * F(p.rtp) * F(p.fs) * F(1.0e-20)
                 / (F(4.0) * pi * F(p.rho) * (beta * beta * beta) * F(p.r_ref)))
        opt = p.i_gsprd_option
        if opt == 0:
            slope, gsprd = gsprd_sub(rmod, p.r_ref, p.rlow, p.a_s, p.b_s, p.m_s, amag)
        elif opt == 6:
            gsprd = gsprd_generalized_stafford(rmod, p.r_ref, p.g1_gsprd, p.rt_gsprd, p.g2_gsprd, p.xi_gsprd)
            slope = 0.0  # Fortran leaves slope unchanged here
        elif opt == 7:
            gsprd = gsprd_optimal_stafford(rmod, rrup, p.r_ref, p.g1_gsprd, p.rt_gsprd, p.g2_gsprd)
            slope = 0.0
        else:
            gsprd, slope = 1.0, 0.0
        return GsprdConst(float(const), float(const * F(am0) * F(gsprd)), float(gsprd), float(slope))


# ---------------------------------------------------------------- anelastic attenuation
class QCache:
    """The SAVE variables of Fortran q: qt1, qt2 and st, computed on the first call with f /= 0 and never again."""

    def __init__(self):
        self.done = False
        self.qt1 = self.qt2 = self.st = None


def q(f, p, amag, cache=None):
    """Quality factor Q(f). Ports q.

    p.fr1 >= 0: Q = qr1*(f/fr1)**s1 below ft1, qr2*(f/fr2)**s2 above ft2, and a power law
    joining the two between. p.fr1 < 0 (Stafford): Q = qr1*f**eta with
    eta = s1 + ft1*tanh(amag - ft2). Q = 9999 at f = 0.

    cache: None recomputes qt1, qt2, st on every call, which agrees with Fortran for one params file per
    process (all uses in the two main drivers). A QCache reproduces the Fortran SAVE: the values from
    the first call are kept, so a second params file read in the same process uses the first file's
    transition values.
    """
    f = np.asarray(f, dtype=float)
    with np.errstate(all="ignore"):
        if p.fr1 < 0:
            eta = p.s1 + p.ft1 * np.tanh(amag - p.ft2)
            out = p.qr1 * f ** eta
        else:
            if cache is None or not cache.done:
                qt1 = p.qr1 * (p.ft1 / p.fr1) ** p.s1
                qt2 = p.qr2 * (p.ft2 / p.fr2) ** p.s2
                st = 0.0
                if p.ft1 != p.ft2:
                    st = np.log10(qt2 / qt1) / np.log10(p.ft2 / p.ft1)
                if cache is not None and np.any(f != 0.0):
                    cache.qt1, cache.qt2, cache.st, cache.done = qt1, qt2, st, True
            else:
                qt1, st = cache.qt1, cache.st
            out = np.where(f <= p.ft1, p.qr1 * (f / p.fr1) ** p.s1,
                           np.where(f >= p.ft2, p.qr2 * (f / p.fr2) ** p.s2,
                                    qt1 * (f / p.ft1) ** st))
    out = np.where(f == 0.0, 9999.0, real_range_vec(out))  # REAL: overflow gives inf
    return out if f.ndim else float(out)
