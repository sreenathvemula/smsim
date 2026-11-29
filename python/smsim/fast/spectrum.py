"""Fourier amplitude spectrum of ground motion in float64, vectorised over frequency.

`spect_amp_fast(f, run)` returns what `smsim.spectrum.spect_amp` returns (the same RunState, the same units), but it
evaluates the factor functions on the whole frequency array in float64 and multiplies them in one expression chain,
without the float32 operation-by-operation evaluation and the C-runtime calls of `smsim.spect32`. It differs from the
bit-exact value by float32 rounding (a few 1e-7 relative).

`disp_chain(f, run)` is the part of the spectrum that does not depend on the instrument or oscillator (const * am0 *
gsprd * low-cut * high-cut * source shape * crustal amplification * diminution * frequency-dependent spreading).
The random-vibration code evaluates it once and combines it with the response of every oscillator.

`break_frequencies(run, fup)` lists the frequencies at which the spectrum or a factor of it has a kink (table knots of
the crustal amplification, corner frequencies of the high-cut filter, transition frequencies of the spreading and of
Q). Quadrature panels end at these frequencies.
"""

import numpy as np

from ..constants import PI, TWOPI
from ..filters import buttrlcf
from ..path import gsprd_freq
from ..source import spect_shape
from ..response import instrument_response
from ..spectrum import _spect_amp64

_KEYS = ("buttrlcf", "high_cut_filter", "spect_shape", "crustal_amp_factor", "dimin", "gsprd_freq")


def supported(run):
    """True if the run uses options that Fortran evaluates (valid numsource, itype_hcfilt and i_gsprd_option)."""
    p = run.params
    return run.scale.numsource in range(1, 14) and p.itype_hcfilt in (0, 1, 2) and 0 <= p.i_gsprd_option <= 7


def q_fast(f, p, amag):
    """Quality factor Q(f) in float64 (smsim.path.q without the float32 overflow handling)."""
    with np.errstate(all="ignore"):
        if p.fr1 < 0:
            out = p.qr1 * f ** (p.s1 + p.ft1 * np.tanh(amag - p.ft2))
        else:
            qt1 = p.qr1 * (p.ft1 / p.fr1) ** p.s1
            qt2 = p.qr2 * (p.ft2 / p.fr2) ** p.s2
            st = np.log10(qt2 / qt1) / np.log10(p.ft2 / p.ft1) if p.ft1 != p.ft2 else 0.0
            out = np.where(f <= p.ft1, p.qr1 * (f / p.fr1) ** p.s1,
                           np.where(f >= p.ft2, p.qr2 * (f / p.fr2) ** p.s2, qt1 * (f / p.ft1) ** st))
    return np.where(f == 0.0, 9999.0, out)


def dimin_fast(f, p, amag, rmod, rrup):
    """exp(-pi (kappa + dist / (c_q Q(f))) f) / sqrt(1 + (f/fm)**8), float64 (smsim.site.dimin)."""
    dist = rrup if p.fr1 == -1.0 else rmod
    kappa = p.akappa + p.dkappadmag * (amag - p.amagkref)
    with np.errstate(all="ignore"):
        out = np.exp(-PI * (kappa + dist / (p.c_q * q_fast(f, p, amag))) * f)
        if p.fm != 0.0:
            out = out / np.sqrt(1.0 + (f / p.fm) ** 8.0)
    return out


def crustal_fast(f, famp, amp):
    """Crustal amplification: linear in f, log-linear in amplitude between the table points (interp_type 2), constant outside."""
    return 10.0 ** np.interp(f, famp, np.log10(amp))


def high_cut_fast(f, p):
    """High-cut taper in float64 (smsim.filters.high_cut_filter) with the taper argument clipped to [0, 1].

    PI is the float32 value of pi, so cos(PI / 2) is -4.4e-8 and the power eta of it is NaN. A frequency one ulp below
    fhc2 reaches that value, and a quadrature node of a panel that ends at fhc2 can fall there (tbl_rv_drvr c03).
    The cosine is clipped at 0, as is x at [0, 1].
    """
    f = np.asarray(f, dtype=float)
    if p.itype_hcfilt == 0:
        return np.ones(f.shape)
    x = np.clip((f - p.fhc1) / (p.fhc2 - p.fhc1), 0.0, 1.0)
    with np.errstate(all="ignore"):
        if p.itype_hcfilt == 1:
            mid = np.maximum(0.5 * (1.0 + np.cos(PI * x)), 0.0) ** p.eta_hcfilt
        else:
            mid = np.maximum(np.cos(0.5 * PI * x), 0.0) ** p.eta_hcfilt
    return np.where(f <= p.fhc1, 1.0, np.where(f >= p.fhc2, 0.0, mid))


def disp_chain(f, run):
    """const * am0 * gsprd times the frequency factors of spect_amp (float64, shape of f). No instrument, no (2 pi f)**idva."""
    f = np.asarray(f, dtype=float)
    p = run.params
    out = buttrlcf(f, p.fcut, p.norder) * high_cut_fast(f, p)
    out *= spect_shape(f, run.scale)
    out *= crustal_fast(f, p.famp, p.amp)
    out *= dimin_fast(f, p, run.amag, run.rmod, run.rrup)
    if 0 < p.i_gsprd_option < 6:
        out *= gsprd_freq(f, run.rmod, p.r_ref, p.i_gsprd_option, p.r1_dmb_gsprd, p.pgsprd_r_le_r1_lf,
                          p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1, p.ft1_dmb_gsprd, p.ft2_dmb_gsprd)
    out *= run.gs.freq_indep_factor
    return out


def oscillator_factor(f, fosc, damp, idva=0):
    """h = 2 pi fosc * harmoscf(f, fosc, damp, idva) of spect_amp for iaorins 2 (idva 0 or 2), float64.

    fosc and damp may be arrays that broadcast with f, for example fosc of shape (nper, 1) and f of shape (n,).
    """
    f = np.asarray(f, dtype=float)
    with np.errstate(all="ignore"):
        den = np.sqrt((fosc * fosc - f * f) ** 2 + (2.0 * f * fosc * damp) ** 2)
        num = f * f if idva == 0 else 1.0 / TWOPI ** 2
        return TWOPI * fosc * num / den


def spinsf_fast(f, pp, pg, s, hp, hg):
    """Frequency response of the WWSSN short-period instrument (`smsim.response.spinsf`) on an array f, in float64."""
    r1, r2, r3, ell = 152.5, 170.0, 18.0, 6.8
    twopi = float(np.float32(6.28318531))
    fn1, fn2 = twopi / pp, twopi / pg
    fk1, fk2 = hp * fn1, hg * fn2
    w = twopi * np.asarray(f, dtype=float)
    w2 = w * w
    q2 = r1 * r2 + r2 * r3 + r3 * r1
    u = ell * (r2 + r3) * w / q2
    fa = 1.0 / np.sqrt(1.0 + u * u)
    fa2 = fa * fa
    fa4 = fa2 * fa2
    cplr2 = s * fa4 * (1.0 - u * u)
    cpli2 = s * fa4 * 2.0 * u
    es = fk1 * fa2
    eg = fk2 * fa2 * (1.0 + (ell * w * u) / (r1 + r3))
    ws2 = fn1 * fn1 + 2.0 * fk1 * w * u * fa2
    wg2 = fn2 * fn2 + 2.0 * fk2 * w * fa2 * w * ell * (r3 * r3) / (q2 * (r1 + r3))
    aim = (ws2 - w2) * (wg2 - w2) + (cplr2 - 4.0 * es * eg) * w2
    are = 2.0 * es * w * (wg2 - w2) + 2.0 * eg * w * (ws2 - w2) - cpli2 * w2
    return (w * w * w) * fa / np.sqrt(are * are + aim * aim)


def instrument_factor(f, run, spinsf_branch=False):
    """(h, idva) of spect_amp for run.iaorins and run.idva in float64 (the Fortran sets idva = 0 for iaorins 3 and 4).

    spinsf_branch=True enables the WWSSN-SP branch iaorins = 5 that is commented out in the Fortran: h = 17.1 spinsf(f, ...).
    """
    f = np.asarray(f, dtype=float)
    if run.iaorins == 2 and run.idva in (0, 2):
        return oscillator_factor(f, run.fosc, run.damp, run.idva), run.idva
    if run.iaorins == 5 and spinsf_branch:
        return 17.1 * spinsf_fast(f, 1.0, 0.75, 0.0, 0.49, 1.0), run.idva
    return instrument_response(f, run.iaorins, run.idva, run.fosc, run.damp)


def spect_amp_fast(f, run, spinsf_branch=False):
    """Fourier amplitude spectrum at f (Hz, scalar or array) for the RunState run, in float64. Replaces spect_amp.

    A run whose options stop the Fortran program (numsource, itype_hcfilt or i_gsprd_option out of range) takes the
    reference code, which raises the stop. spinsf_branch=True runs the WWSSN-SP branch iaorins = 5 (h = 17.1 spinsf), which
    is commented out in the Fortran. Without it iaorins = 5 gives h = 1, as the shipped program does.
    """
    if not supported(run):
        return _spect_amp64(f, run, spinsf_branch)
    f = np.asarray(f, dtype=float)
    scalar = f.ndim == 0
    f = np.atleast_1d(f)
    h, idva = instrument_factor(f, run, spinsf_branch)
    out = disp_chain(f, run) * h
    if idva == 2:
        w = TWOPI * f
        out = out * (w * w)
    elif idva == 1:
        out = out * (TWOPI * f)
    elif idva != 0:
        out = out * (TWOPI * f) ** float(idva)
    return float(out[0]) if scalar else out


def break_frequencies(run, fup=None):
    """Sorted frequencies (Hz, > 0) at which a factor of the spectrum has a kink. fup limits the list from above."""
    p = run.params
    fk = [float(x) for x in np.asarray(p.famp, dtype=float)]
    if p.itype_hcfilt in (1, 2):
        fk += [p.fhc1, p.fhc2]
    opt = p.i_gsprd_option
    if opt == 2:
        fk += [p.ft1_dmb_gsprd, p.ft2_dmb_gsprd]
    elif opt == 1:
        fk += [1.0, 3.162]
    elif opt == 3:
        # rt = min(70, 70 - min(57.2 log10(f/2), 40)) has kinks at f = 2 and f = 2 10**(40/57.2). The spreading changes
        # branch where rt = r.
        fk += [2.0, 2.0 * 10.0 ** (40.0 / 57.2)]
        r = run.rmod
        if 30.0 < r < 70.0:
            fk.append(2.0 * 10.0 ** ((70.0 - r) / 57.2))
    elif opt in (4, 5):
        fk += [1.0, 10.0 ** (1.0 / 1.429)]
    if p.fr1 >= 0.0:
        fk += [p.ft1, p.ft2]
    if p.fcut != 0.0:
        fk.append(p.fcut)
    fk = np.array(sorted(x for x in fk if np.isfinite(x) and x > 0.0))
    if fup is not None:
        fk = fk[fk < fup]
    return np.unique(fk)
