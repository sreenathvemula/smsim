"""Instrument and oscillator responses used by spect_amp (iaorins 2, 3, 4).

Public API (f in Hz, scalar or array)
    harmoscf(f, fosc, damp, idva)                            -> oscillator displacement response
    poles_zeros_values(instr_type)                           -> (gain, fgain, nz, np, sp) of WA, WWSSN-SP, USGS-SP, PIDC-SP
    poles_zeros_response(f, gain, nz, sp, idva)              -> (amplitude, phase) of a poles/zeros response
    spinsf(f, pp, pg, s, hp, hg)                             -> amplitude response of the WWSSN short-period seismometer
    instrument_response(f, iaorins, idva, fosc, damp, spinsf_branch=False)  -> h as computed inside spect_amp

Ports harmoscf, poles_zeros_values and poles_zeros_response (smsim_util_subs.for), spinsf and the iaorins
branch of spect_amp.
Any iaorins other than 1 to 4 gives h = 1, as in Fortran. The branch iaorins = 5 (WWSSN-SP from spinsf,
h = 17.1 * spinsf(f, 1.0, 0.75, 0.0, 0.49, 1.0)) is commented out in the Fortran source; spinsf_branch=True
runs it (tested against a copy of the Fortran source in which those lines are uncommented).
"""

import numpy as np

from .constants import TWOPI
from .f32math import pick_real
from .util import upstr


F32 = np.float32


def harmoscf(f, fosc, damp, idva):
    """Displacement response of a damped oscillator to acceleration (idva 2) or displacement (idva 0).

    Returns 0 for idva = 1. Ports harmoscf. Multiplying by the acceleration spectrum gives the
    oscillator displacement spectrum.
    """
    f = np.asarray(f, dtype=float)
    if idva == 0:
        dum = (TWOPI * f) ** 2 / TWOPI ** 2
    elif idva == 2:
        dum = 1.0 / TWOPI ** 2
    else:
        dum = 0.0
    with np.errstate(all="ignore"):
        out64 = dum / np.sqrt((fosc * fosc - f * f) ** 2 + (2.0 * f * fosc * damp) ** 2)
        # the same expression in REAL: f*f overflows above 1.8e19 Hz, and inf/inf is NaN
        r, f32, fo, dm = F32, f.astype(F32), F32(fosc), F32(damp)
        tp = r(TWOPI)
        if idva == 0:
            d32 = (tp * f32) * (tp * f32) / (tp * tp)
        elif idva == 2:
            d32 = r(1.0) / (tp * tp)
        else:
            d32 = r(0.0)
        a = fo * fo - f32 * f32
        b = ((r(2.0) * f32) * fo) * dm
        out32 = d32 / np.sqrt(a * a + b * b)
    return pick_real(out32, out64)


def poles_zeros_response(f, gain, nz, sp, idva):
    """Amplitude and phase of gain * s**(nz-idva) / prod(s - sp_i), s = i*2*pi*f. Ports poles_zeros_response.

    sp is the list of poles (complex). idva is 0, 1 or 2 for displacement, velocity or acceleration.
    """
    f = np.asarray(f, dtype=float)
    s = 1j * TWOPI * f
    with np.errstate(all="ignore"):
        work = s ** (nz - idva)
        for pole in sp:
            work = work / (s - pole)
        amp64 = gain * np.abs(work)
        # the same chain in REAL (complex64): overflow above 1e38 gives inf, inf/inf gives NaN
        s32 = np.zeros(f.shape, dtype=np.complex64)  # cmplx(0.0, twopi*f)
        s32.imag = F32(TWOPI) * f.astype(F32)
        w32 = np.ones(s32.shape, dtype=np.complex64)
        for _ in range(nz - idva):
            w32 = w32 * s32
        for pole in sp:
            w32 = w32 / (s32 - np.complex64(pole))
        amp32 = F32(gain) * np.abs(w32)
        amp = pick_real(amp32, amp64)
    phase = np.where((work.imag == 0.0) & (work.real == 0.0), 0.0, np.arctan2(work.imag, work.real))
    return amp, phase


def instrument_response(f, iaorins, idva, fosc=0.0, damp=0.0, spinsf_branch=False):
    """The factor h of spect_amp and the idva it uses, as (h, idva).

    iaorins 1: h = 1. 2: oscillator, h = 2*pi*fosc*harmoscf (uses idva, fosc, damp). 3: Wood-Anderson
    (gain 2080 at 100 Hz for displacement). 4: WWSSN-SP (unit gain at 1 Hz). Fortran sets idva = 0
    inside spect_amp for iaorins 3 and 4, so the returned idva is 0 there. Any other iaorins gives h = 1.
    """
    f = np.asarray(f, dtype=float)
    if iaorins == 2:
        h = TWOPI * fosc * harmoscf(f, fosc, damp, idva)
    elif iaorins == 3:
        idva = 0
        sp = [complex(-5.41925, -5.68479), complex(-5.41925, +5.68479)]
        ampnorm, _ = poles_zeros_response(100.0, 1.0, 2, sp, idva)  # fgain = 100 Hz for idva = 0
        h, _ = poles_zeros_response(f, 2080.0 / ampnorm, 2, sp, idva)
    elif iaorins == 4:
        idva = 0
        sp = [complex(-3.72500, -6.22000), complex(-3.72500, +6.22000), complex(-5.61200, 0.0),
              complex(-13.24000, 0.0), complex(-21.08000, 0.0)]
        ampnorm, _ = poles_zeros_response(1.0, 1.0, 3, sp, idva)
        h, _ = poles_zeros_response(f, 1.0 / ampnorm, 3, sp, idva)
    elif iaorins == 5 and spinsf_branch:  # commented out in Fortran
        h = 17.1 * np.vectorize(lambda x: spinsf(x, 1.0, 0.75, 0.0, 0.49, 1.0), otypes=[float])(f)
    else:
        h = np.ones(f.shape)
    return h, idva


def poles_zeros_values(instr_type):
    """Poles and zeros of a common seismometer, for displacement response. Ports poles_zeros_values.

    instr_type (case insensitive, blanks trimmed): 'WA', 'WWSSN-SP', 'USGS-SP' or 'PIDC-SP'.
    Returns (gain, fgain, nz, np, sp) with sp a complex64 array of np poles. For velocity and
    acceleration response reduce nz by 1 and 2. Any other name raises ValueError (Fortran: stop).
    """
    key = upstr(instr_type).strip(" \t")
    c = lambda re_, im: np.complex64(complex(F32(re_), F32(im)))  # noqa: E731
    if key == "WA":
        gain, fgain, nz, npl = 2080.0, 0.01, 2, 2
        sp = [c(-5.41925, -5.68479), c(-5.41925, +5.68479)]
    elif key == "WWSSN-SP":
        gain, fgain, nz, npl = 1.0, 1.0, 3, 5
        sp = [c(-3.72500, -6.22000), c(-3.72500, +6.22000), c(-5.61200, 0.0), c(-13.24000, 0.0),
              c(-21.08000, 0.0)]
    elif key == "USGS-SP":
        gain, fgain, nz, npl = 1.0, 1.0, 5, 8
        sp = [c(-2.22144, +2.22144), c(-2.22144, -2.22144), c(-4.66503, +4.66503),
              c(-4.66503, -4.66503), c(-11.7736, +11.7736), c(-11.7736, -11.7736),
              c(-28.8787, +28.8787), c(-28.8787, -28.8787)]
    elif key == "PIDC-SP":
        gain, fgain, nz, npl = 1.0, 1.0, 7, 12
        one = [c(-5.02655, 0.0), c(-2.51327, +4.35312), c(-2.51327, -4.35312),
               c(-28.2743, 0.0), c(-14.1372, -24.4863), c(-14.1372, +24.4863)]
        sp = one + one  # the response is acausal (filtered twice), so the poles repeat
    else:
        raise ValueError(f" ERROR: instr_type = {key} not recognized; QUITTING!")
    return F32(gain), F32(fgain), nz, npl, np.array(sp, dtype=np.complex64)


def spinsf(f, pp, pg, s, hp, hg):
    """Frequency response of the WWSSN short-period instrument, which the transducer inductance shapes.

    f: frequency (Hz); pp, pg: free periods (s) of transducer and galvanometer; s: squared coupling
    factor; hp, hg: damping. Circuit values are those of the WWSSN short-period instrument (r1 = 152.5,
    r2 = 170, r3 = 18 ohm, l = 6.8 henry). Ports spinsf (Burdick and Mellmann).
    """
    f, pp, pg, s, hp, hg = (F32(x) for x in (f, pp, pg, s, hp, hg))
    r1, r2, r3, ell = F32(152.5), F32(170.0), F32(18.0), F32(6.8)
    twopi = F32(6.28318531)
    fn1 = twopi / pp
    fn2 = twopi / pg
    fk1 = hp * fn1
    fk2 = hg * fn2
    w = twopi * f
    w2 = w * w
    q2 = r1 * r2 + r2 * r3 + r3 * r1
    u = ell * (r2 + r3) * w / q2
    fa = F32(1.0) / np.sqrt(F32(1.0) + u * u)
    fa2 = fa * fa
    fa4 = fa2 * fa2
    cplr2 = s * fa4 * (F32(1.0) - u * u)
    cpli2 = s * fa4 * F32(2.0) * u
    es = fk1 * fa2
    eg = fk2 * fa2 * (F32(1.0) + (ell * w * u) / (r1 + r3))
    ws2 = fn1 * fn1 + F32(2.0) * fk1 * w * u * fa2
    wg2 = fn2 * fn2 + F32(2.0) * fk2 * w * fa2 * w * ell * (r3 * r3) / (q2 * (r1 + r3))
    aim = (ws2 - w2) * (wg2 - w2) + (cplr2 - F32(4.0) * es * eg) * w2
    are = F32(2.0) * es * w * (wg2 - w2) + F32(2.0) * eg * w * (ws2 - w2) - cpli2 * w2
    return float((w * w * w) * fa / np.sqrt(are * are + aim * aim))

