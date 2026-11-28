"""Source scaling and shape (ports of spect_scale and spect_shape, td_subs_from_make_file.for).

Public API
    SourceScale                      per-run source results (am0, stress, fa, fb, am0b_m0, ...)
    spect_scale(params, amag)        -> SourceScale   (Fortran subroutine spect_scale)
    spect_shape(f, scale)            -> shape array   (Fortran function spect_shape)

Units follow SMSIM: moment in dyne-cm, stress in bars, corner frequencies in Hz, beta in km/s.
Fortran behaviour kept on purpose:
  - istress_model is forced to 4 for numsource 13.
  - Sources 2, 11 and 12 recompute stress from stressc, dlsdm and amagc. After stress models 3
    and 4 Fortran has overwritten stressc with the new stress, so stressc is that stress here too.
    After stress model 2 stressc is the params-file value (zero, since get_params sets it only
    for model 1), which gives zero stress and meaningless corner frequencies for those three
    sources, as in Fortran.
  - istress_model outside 1 to 4 leaves stress at its previous value (argument prev_stress).
  - Source 13 sets pf_a, pd_a, pf_b, pd_b to 4, 0.25, 4, 0.25 inside spect_shape.
"""

from dataclasses import dataclass

import numpy as np

from .f32math import coshf, expf, log10f, powf, real_range_vec, sqrtf
from .fortran_io import fstop, i_, ld_real, ld_str

_f32 = np.float32
_THIRD = _f32(1.0) / _f32(3.0)  # REAL 1.0/3.0
_C4906 = 4.906e6  # exactly representable in REAL
_rr = real_range_vec  # a REAL power that overflows is infinite, so 1/(1 + x) is 0


def fmin(a, b):
    """Fortran MIN(a, b) as gfortran compiles it: a if a < b else b."""
    return a if a < b else b


def fmax(a, b):
    """Fortran MAX(a, b) as gfortran compiles it: a if a > b else b."""
    return a if a > b else b


def _p10(a, b, m):
    """10.0**(a + b*m) in REAL, with a + b*m a REAL sum, each operation rounded to float32 (powf of the C runtime)."""
    return powf(_f32(10.0), _f32(a) + _f32(b) * m)


@dataclass
class SourceScale:
    """Results of spect_scale for one magnitude (the /source_scale_params/ values it sets)."""

    amag: float
    am0: float  # seismic moment (dyne-cm)
    stress: float  # stress parameter (bars)
    fa: float  # corner frequency a (Hz)
    fb: float  # corner frequency b (Hz)
    am0b_m0: float  # moment ratio (epsilon) of the additive two-corner sources
    numsource: int
    pf_a: float
    pd_a: float
    pf_b: float
    pd_b: float


def spect_scale(p, amag, prev_stress=0.0):
    """Source moment, stress and corner frequencies for magnitude amag. Ports spect_scale.

    p is a Params (from read_params). Raises ValueError where Fortran stops (illegal numsource,
    source 12 with stress below the minimum for a defined fb). An istress_model other than 1 to 4 has no
    branch in Fortran: stress keeps the value it had in COMMON, which is prev_stress (the stress of the
    previous call, 0 at program start), and the corner frequencies follow from it.

    Every quantity is REAL in Fortran and is evaluated here with float32 operations in the order of the Fortran
    statements, with powf, expf, log10f and coshf of the C runtime (f32math). am0, stress and the corner frequencies
    then equal the Fortran values bit for bit (tests/test_f32_exact.py). This matters because fa sets the source
    duration, and ifix(tw/dt) in get_npts_for_td_calcs turns a one-ulp difference in fa into a difference of one
    sample in the noise length (M 10 at dt = 1e-4: 5365087 samples, not 5365088), and because fa and fb set the
    step sequence of the adaptive integrals in the random-vibration code.
    """
    with np.errstate(all="ignore"):  # IEEE arithmetic: overflow gives inf, 0/0 gives nan
        return _spect_scale32(p, amag, prev_stress)


def _spect_scale32(p, amag_in, prev_stress):
    F = _f32
    ten = F(10.0)
    m = F(amag_in)
    am0 = powf(ten, F(1.5) * m + F(16.05))
    am0b_m0 = F(0.0)
    beta = F(p.beta)
    c4906b = F(_C4906) * beta
    istress_model = 4 if p.numsource == 13 else p.istress_model
    stressc, dlsdm, amagc = F(p.stressc), F(p.dlsdm), F(p.amagc)

    if istress_model == 1:
        stress = stressc * powf(ten, dlsdm * (m - amagc))
    elif istress_model == 2:
        stress = F(p.scoeff01) * powf(m, F(p.scoeff02)) * expf(F(p.scoeff03) * m)
    elif istress_model == 3:
        dztor = F(0.0)  # as in Fortran ("for now")
        lnds = (F(p.scoeff01) + F(p.scoeff02) * fmin(m - F(5.0), F(0.0))
                + (F(p.scoeff03) + F(p.scoeff04) / coshf(F(2.0) * fmax(m - F(4.5), F(0.0)))) * dztor)
        stress = expf(lnds)
        stressc = stress
    elif istress_model == 4:
        alogxi = log10f(c4906b) - F(16.05) / F(3.0) - F(0.5) * m
        if m <= F(5.3):
            fc1c2a, fc1c2b = F(1.474) + F(3.250), F(-0.415) + F(-0.500)
        else:
            fc1c2a, fc1c2b = F(2.375) + F(3.250), F(-0.585) + F(-0.500)
        stress = powf(ten, F(-3.0) * alogxi + F(1.5) * (fc1c2a + fc1c2b * m))
        stressc = stress
    else:
        stress = F(prev_stress)  # no CASE in Fortran: stress is unchanged

    n = p.numsource
    if n == 1:
        fa = c4906b * powf(stress / am0, _THIRD)
        fb = fa
    elif n == 2:  # Joyner
        am0c = powf(ten, F(1.5) * amagc + F(16.05))
        stress = stressc * powf(ten, dlsdm * (m - amagc))
        rat = stress / am0
        dum = F(_C4906)
        if am0 > am0c:
            rat = stress / am0c
        fbdfa = F(p.fbdfa)
        fb = (dum * beta) * powf(fbdfa, F(0.75)) * powf(rat, _THIRD)
        fa = ((dum * beta) * powf(stress, _THIRD) * powf(am0c, F(1.0) / F(6.0))
              * powf(fbdfa, F(-0.25)) * powf(am0, F(-0.5)))
        if am0 < am0c:
            fa = fb / fbdfa
    elif n == 3:  # Atkinson 1993
        if m > F(4.0):
            fa = _p10(2.41, -0.533, m)
            fb = _p10(1.43, -0.188, m)
            am0b_m0 = _p10(2.52, -0.637, m)
        else:
            fb = _p10(2.678, -0.5, m)
            fa = fb
            am0b_m0 = F(1.0)
    elif n == 4:  # Atkinson and Silva 1996
        if m > F(4.6):
            fa = _p10(2.181, -0.496, m)
            fb = _p10(1.778, -0.302, m)
            am0b_m0 = _p10(3.440, -0.746, m)
        else:
            fb = _p10(2.689, -0.5, m)
            fa = fb
            am0b_m0 = F(1.0)
    elif n == 5:  # Haddon
        fa = powf(ten, F(0.3) - F(0.5) * (m - F(4.0)))
        fb = powf(ten, F(1.4) - F(0.5) * (m - F(4.0)))
    elif n == 6:  # AB98-Ca
        if m > F(4.8):
            fa = _p10(2.181, -0.496, m)
            fb = _p10(1.308, -0.227, m)
            am0b_m0 = _p10(3.223, -0.670, m)
        else:
            fb = _p10(2.617, -0.5, m)
            fa = fb
            am0b_m0 = F(1.0)
    elif n == 7:  # Boatwright and Choy
        fa = _p10(3.409, -0.681, m)
        fb = _p10(1.495, -0.319, m)
        if m <= F(5.3):
            fa = F(0.634) * powf(ten, F(0.5) * (F(5.3) - m))
            fb = fa
    elif n == 8:  # Joyner ENA
        fa = _p10(2.312, -0.5, m)
        fb = _p10(3.609, -0.5, m)
    elif n == 9:  # Atkinson and Silva 2000
        if m > F(2.4):
            fa = _p10(2.181, -0.496, m)
            fb = _p10(2.41, -0.408, m)
            am0b_m0 = _p10(0.605, -0.255, m)
        else:
            fb = powf(ten, F(1.431) - F(0.5) * (m - F(2.4)))
            fa = fb
            am0b_m0 = F(1.0)
    elif n == 10:  # Atkinson 2005
        fa = _p10(2.41, -0.533, m)
        fb = _p10(2.06, -0.345, m)
        am0b_m0 = _p10(1.2, -0.3, m)
    elif n == 11:  # general multiplicative two-corner
        stress = stressc * powf(ten, dlsdm * (m - amagc))
        fc = c4906b * powf(stress / am0, _THIRD)
        fa = powf(ten, F(p.c1_fa) + F(p.c2_fa) * (m - F(p.amagc4fa)))
        fb = powf(fc * fc / powf(fa, F(p.pf_a) * F(p.pd_a)), F(1.0) / (F(p.pf_b) * F(p.pd_b)))
    elif n == 12:  # general additive two-corner
        stress = stressc * powf(ten, dlsdm * (m - amagc))
        fc = c4906b * powf(stress / am0, _THIRD)
        if m < F(p.mag4eps1):
            fa = fc
            fb = fc
            am0b_m0 = F(1.0)
        else:
            fa = powf(ten, F(p.c1_fa) + F(p.c2_fa) * (m - F(p.amagc4fa)))
            eps = powf(ten, F(p.c1_eps) + F(p.c2_eps) * (m - F(p.amagc4eps)))
            am0b_m0 = eps
            if eps < F(1.0):
                t = sqrtf(F(1.0) - eps) / c4906b * fa
                ds_min = t * t * t * am0
                if stress < ds_min:
                    fstop(ld_str(" WARNING: for source 12, stress = ") + ld_real(float(stress)),
                          ld_str(" is less than the minimum stress of ") + ld_real(float(ds_min)),
                          ld_str(" for fa and eps = ") + ld_real(float(fa)) + ld_real(float(eps)),
                          ld_str(" QUITTING because fb is undefined!!!"))
            fb = sqrtf((fc * fc - (F(1.0) - eps) * (fa * fa)) / eps)
    elif n == 13:  # Ji and Archuleta (2020) JA19_2S
        if m <= F(5.3):
            fa = _p10(1.474, -0.415, m)
        else:
            fa = _p10(2.375, -0.585, m)
        fb = _p10(3.250, -0.500, m)
    else:
        fstop(" !!!!!! numsource = " + i_(5, n) + ", .ne. legal value; quitting !!!!!!")

    if n == 13:
        pf_a, pd_a, pf_b, pd_b = 4.0, 0.25, 4.0, 0.25
    else:
        pf_a, pd_a, pf_b, pd_b = p.pf_a, p.pd_a, p.pf_b, p.pd_b
    return SourceScale(amag_in, float(am0), float(stress), float(fa), float(fb), float(am0b_m0), n,
                       pf_a, pd_a, pf_b, pd_b)


def spect_shape(f, scale):
    """Source displacement spectrum shape at frequency f (Hz, scalar or array). Ports spect_shape.

    scale is the SourceScale from spect_scale (it supplies fa, fb, am0b_m0, numsource and the
    pf/pd exponents). Returns sa*sb.
    """
    f = np.asarray(f, dtype=float)
    fa, fb, am = scale.fa, scale.fb, scale.am0b_m0
    pf_a, pd_a, pf_b, pd_b = scale.pf_a, scale.pd_a, scale.pf_b, scale.pd_b
    n = scale.numsource
    with np.errstate(all="ignore"):  # keep IEEE inf/nan as in Fortran
        if n == 1:
            sb = 1.0
            sa = 1.0 / (1.0 + _rr((f / fa) ** pf_a)) ** pd_a
        elif n in (2, 8):  # Joyner
            sb = 1.0 / (1.0 + _rr((f / fb) ** 2)) ** 0.25
            sa = 1.0 / (1.0 + _rr((f / fa) ** 2)) ** 0.75
        elif n in (3, 4, 6, 9, 10):  # Atkinson-type additive two-corner
            sb = 1.0
            sa = (1.0 - am) / (1.0 + _rr((f / fa) ** 2)) + am / (1.0 + _rr((f / fb) ** 2))
        elif n == 5:  # Haddon
            pda = pdb = 1.0 / 8.0
            pfa = pfb = 1 / pda
            sa = 1.0 / (1.0 + _rr((f / fa) ** pfa)) ** pda
            sb = 1.0 / (1.0 + _rr((f / fb) ** pfb)) ** pdb
        elif n == 7:  # Boatwright and Choy
            sa = np.where(f >= fa, fa / f, 1.0)
            sb = 1.0 / np.sqrt(1.0 + _rr((f / fb) ** 2))
        elif n in (11, 13):  # multiplicative two-corner (13 uses 4, 0.25, 4, 0.25)
            sa = 1.0 / (1.0 + _rr((f / fa) ** pf_a)) ** pd_a
            sb = 1.0 / (1.0 + _rr((f / fb) ** pf_b)) ** pd_b
        elif n == 12:  # general additive two-corner
            sb = 1.0
            sa = ((1.0 - am) / (1.0 + _rr((f / fa) ** pf_a)) ** pd_a
                  + am / (1.0 + _rr((f / fb) ** pf_b)) ** pd_b)
        else:
            fstop(" !!!!!! numsource = " + i_(5, n) + ", .ne. legal value; quitting !!!!!!")
    return real_range_vec(sa * sb)
