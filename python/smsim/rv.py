"""Random-vibration ground motion: PGD, PGV, PGA and oscillator response (ports of gm_rv, get_motion,
amom_rv, derivs and get_fup from smsim_subs_for_rv_programs.for).

Typical use, as in gm_rv_drvr:

    p = read_params("ena.params", tdflag=False)
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    run = setup_run(p, amag, r, rrup=0.0, iaorins=1, idva=2)        # rrup = 0 as in gm_rv_drvr
    pga = gm_rv(run, fup).gmsim                                       # cm/s^2
    run = setup_run(p, amag, r, rrup=0.0, iaorins=2, idva=0, damp=0.05)
    psv = gm_rv(run, fup, perosc=1.0).gmsim                           # pseudo-velocity, cm/s

Public API
    get_fup(fm, akappa, amp_cutoff)          -> upper frequency (Hz) of the moment integrals
    amom_rv(i, run, fup, eps_int)            -> spectral moment of order i, 2 * integral of A(f)^2 w^i df
    derivs(x, y, run, imom)                  -> dy/df for odeint (integrand of the moment)
    get_motion(run, fup, perosc)             -> RvResult (all quantities Fortran leaves in COMMON /rv/)
    motion_from_moments(run, perosc, m0, m1, m2, m4) -> RvResult, get_motion after the moments
    gm_rv(run, fup, perosc=0.0)              -> RvResult, sets fosc and idva as Fortran gm_rv does

RvResult.gmsim is the Der Kiureghian (DK80 eq. 2) peak value times the BT TD/RV factor, the number gm_rv
returns. It is ynull (-9.99) when a BT table is out of range. Fields keep Fortran's names. Fields that the
Fortran leaves untouched on an early ynull return, or that depend on the oscillator (avib), are nan.
The "dur4n" outputs are ynull as shipped (iflag = 0); dur4n_block=True runs the block that iflag = 0 skips.

Units: A(f) is the spectrum of spect_amp for run.iaorins and run.idva. For an oscillator the moments are
those of 2*pi*fosc*SD, so gmsim is the pseudo-velocity psv (cm/s) and w*psv the pseudo-acceleration.
The Fortran works in float32. The four moments come from odeint, whose step sequence depends on the last bit of the
integrand, so the integrand (spect32.Spect32) and odeint, rkqs and rkck (integrate.py) are evaluated in float32 in
the order of the Fortran statements, with the C-runtime powf and expf. The moments then equal the Fortran values bit for
bit (tests/test_rv.py, tests/test_rv_trace.py), and so do deltay and the quantities that cancel digits (1 - m1^2/(m0 m2) loses
digits when the response is narrow band). The peak factors after the moments still use float64 in cl68_numrcl_int
(qromb) and pf_dk80eq2pdf, which gives gmsim and the peaks to about 7e-7. A run with an option that stops the Fortran
program (numsource, itype_hcfilt or i_gsprd_option out of range) takes the float64 spectrum, which raises the stop.
"""

from dataclasses import dataclass, fields, replace

import numpy as np

from .constants import PI, TWOPI
from .fortran_io import es_, f_, fstop
from .duration import dursource, durpath
from .integrate import odeint
from .duration import bt12_td_rv_for_pga_or_pgv_f, drms_dex_f, YNULL
from .peakfactor import cl68_numrcl_int, pf_dk80eq2pdf
from .spectrum import gsprd_freq_side_effects, spect_amp
from .util import fmax
from .f32math import logf, powf, real_range
from .spect32 import Spect32, powi

_NAN = float("nan")


def get_fup(fm, akappa, amp_cutoff, nu=None, ask=None):
    """Upper frequency (Hz) for the moment integrals from fmax, kappa and the amplitude cutoff. Ports get_fup.

    nu: open text file; as in Fortran the calculated value is written to it. ask: None runs the active
    Fortran code. A callable ask() that returns the next line typed by the user runs the override prompt that
    is commented out in the Fortran source: the prompts and values are printed to the screen as Fortran
    does, and a reply starting with Y asks for a new value (a number as text) and writes the override line to nu.
    """
    F = np.float32
    with np.errstate(all="ignore"):  # amp_cutoff = 0 gives infinity, as in Fortran REAL arithmetic
        fm, akappa, amp_cutoff, pi = F(fm), F(akappa), F(amp_cutoff), F(PI)
        if akappa == 0.0:
            fup = fm / powf(amp_cutoff, F(0.25))
        elif fm == 0.0:
            fup = -logf(amp_cutoff) / (pi * akappa)
        else:  # amin1(a, b) is b if a < b is false
            a, b = fm / powf(amp_cutoff, F(0.25)), -logf(amp_cutoff) / (pi * akappa)
            fup = a if a < b else b
        fup = float(fup)
    if nu is not None:
        nu.write(" fup calculated in driver = " + es_(10, 3, fup) + "\n")
    if ask is not None:
        print(" fup calculated in driver = " + es_(10, 3, fup))
        print('   Override this value? ("Enter"=no): ')
        reply = ask().strip().upper()
        if reply[:1] == "Y":
            print("     Enter new value for fup: ")
            fup = float(np.float32(float(ask())))
            print("     You entered fup = " + " " + f_(8, 3, fup))
            if nu is not None:
                nu.write(" calculated fup overridden; fup from user = " + es_(10, 3, fup) + chr(10))
    return fup


_real_range = real_range


def _derivs64(freq, y, run, imom):
    """derivs for the instruments that Spect32 does not cover (iaorins 3 and 4, complex poles and zeros): float64 products
    limited to the REAL range (a*a is infinite above 1.8e19 in Fortran)."""
    f = 0.001 if freq == 0.0 else float(freq)
    w = TWOPI * f
    a = spect_amp(f, run)
    with np.errstate(all="ignore"):
        aa = _real_range(a * a)
        val = aa if imom == 0 else _real_range(aa * w ** imom)
    return np.array([val], dtype=np.float32)


def derivs(freq, y, run, imom, spect=None):
    """Integrand of the moment of order imom at frequency freq: A^2 * w^imom. Ports derivs.

    REAL arithmetic in the order of the Fortran statements (spect32.Spect32 for the spectrum A, a*a*w**imom with w**imom
    as libgcc's __powisf2). spect is a Spect32 for run; it is built if not given. Returns a float32 array of one element.
    """
    if spect is None:
        if not Spect32.supported(run):
            return _derivs64(freq, y, run, imom)
        spect = Spect32(run)
    F = np.float32
    with np.errstate(all="ignore"):
        f = F(0.001) if freq == 0.0 else F(freq)
        w = F(TWOPI) * f
        a = spect(f)
        val = a * a if imom == 0 else a * a * powi(w, imom)
    return np.array([val], dtype=np.float32)


def amom_rv(i, run, fup, eps_int):
    """Spectral moment of order i: 2 * integral from 0 to fup of A(f)^2 (2 pi f)^i df. Ports amom_rv.

    odeint integrates in REAL arithmetic from 0 to fup with the starting step 0.1 and hmin = 0, as Fortran does.
    """
    if Spect32.supported(run):
        spect = Spect32(run)
        d = lambda x, yy: derivs(x, yy, run, i, spect)  # noqa: E731
    else:
        d = lambda x, yy: _derivs64(x, yy, run, i)  # noqa: E731
    y, _, _ = odeint(d, [0.0], 0.0, fup, eps_int, 0.1, 0.0)
    with np.errstate(all="ignore"):
        return float(np.float32(2.0) * y[0])


@dataclass
class RvResult:
    gmsim: float = _NAN
    amom0: float = _NAN
    amom1: float = _NAN
    amom2: float = _NAN
    amom4: float = _NAN
    deltay: float = _NAN
    eps_rv: float = _NAN
    xi: float = _NAN
    freq20: float = _NAN
    freq42: float = _NAN
    dursource_calc: float = _NAN
    durpath_calc: float = _NAN
    durex: float = _NAN
    trms: float = _NAN
    rms_from_get_motion: float = _NAN
    ane: float = _NAN
    anz: float = _NAN
    arias_rv: float = _NAN
    td_rv_mod: float = _NAN
    pk_rms_cl_1: float = _NAN
    pk_rms_cl_2: float = _NAN
    zup_used: float = _NAN
    pk_rms_cl_eq68: float = _NAN
    pk_cl_eq68: float = _NAN
    pk_cl_1: float = _NAN
    pk_cl_2: float = _NAN
    deltay_prime: float = _NAN
    anz_prime: float = _NAN
    pk_rms_dk_1: float = _NAN
    pk_rms_dk_2: float = _NAN
    pk_dk_2: float = _NAN
    pk_rms_dk80_eq2: float = _NAN
    pk_dk80_eq2: float = _NAN
    na_dk80_eq2: int = 0
    avib: float = _NAN
    avib_bj84: float = _NAN
    avib_lp99: float = _NAN
    ane_dur4n_trms: float = _NAN
    anz_dur4n_trms: float = _NAN
    anz_prime_dur4n_trms: float = _NAN
    pk_rms_dk_1_dur4n_trms: float = _NAN
    pk_rms_dk_2_dur4n_trms: float = _NAN
    pk_dk_2_dur4n_trms: float = _NAN
    zup_used_dur4n_trms: float = _NAN
    pk_rms_cl_eq68_dur4n_trms: float = _NAN
    pk_cl_eq68_dur4n_trms: float = _NAN


class RvCommon:
    """The part of COMMON /rv/ that persists from one gm_rv call to the next (Fortran keeps it between calls).

    Pass one object to every gm_rv call of a run. A field that a call leaves untouched (an early ynull
    return) keeps the value of the previous call, and trms and avib stay stale when osc_crrctn has no
    branch. Before the first call all values are 0 (COMMON is zero at program start).
    """

    def __init__(self):
        self.last = None

    def merge(self, res):
        """Fill the nan fields of res (not set by this call) from the previous call, or 0.0."""
        for f in fields(res):
            v = getattr(res, f.name)
            if v is _NAN:  # the object that marks a field this call did not set (a computed NaN is another object)
                prev = getattr(self.last, f.name) if self.last is not None else 0.0
                setattr(res, f.name, prev)
        self.last = res
        return res

    def stale(self, name):
        return 0.0 if self.last is None else getattr(self.last, name)


def _ynull_result(res):
    res.pk_dk80_eq2 = YNULL
    res.gmsim = YNULL
    return res


def _trms_osc(p, run, res, perosc, common=None):
    """Duration for the rms of an oscillator (iaorins >= 2) for each osc_crrctn. Returns trms or None on ynull.

    REAL (float32) arithmetic in the order of the Fortran statements, so that overflow gives inf and 0/0 gives nan.
    """
    F = np.float32
    fosc, damp, durex = F(run.fosc), F(run.damp), F(res.durex)
    k = p.osc_crrctn
    with np.errstate(all="ignore"):
        res.avib_bj84 = float(F(1.0) / F(3.0))
        res.avib_lp99 = float(F(res.deltay) * np.sqrt(F(TWOPI)))
        tosc = F(1.0) / (F(TWOPI) * damp * fosc)
        if k == 0:
            res.avib = 1.0
            return float(durex)
        if k == 1:
            res.avib = res.avib_bj84
            x = fosc * durex
            rf = x * x * x
            return float(durex + tosc * (rf / (rf + F(res.avib))))
        if k == 2:
            res.avib = res.avib_lp99
            x = fosc * durex
            rf = x * x
            return float(durex + tosc * (rf / (rf + F(res.avib))))
        if k in (3, 4, 5):
            res.avib = 1.0
            per_dex = F(perosc) / durex
            factors = []
            for bt in ((p.bt12wna,) if k == 3 else (p.bt12ena,) if k == 4 else (p.bt12ena, p.bt12wna)):
                d = drms_dex_f(float(per_dex), run.amag, run.rmod, float(damp), bt, YNULL, TWOPI)
                if d == YNULL:
                    return None
                factors.append(F(d))
            drms = factors[0] if len(factors) == 1 else F(0.5) * (factors[0] + factors[1])
            return float(durex * drms)
    # No branch in Fortran for any other value: avib and trms keep what the previous call left in COMMON.
    res.avib = common.stale("avib") if common is not None else 0.0
    return common.stale("trms") if common is not None else 0.0


def _td_rv_mod(p, run):
    """TD/RV factor for PGA and PGV (iaorins 1, osc_crrctn 3 to 5), 1.0 otherwise."""
    k = p.osc_crrctn
    if k not in (3, 4, 5) or run.idva == 0:
        return 1.0
    if run.idva not in (1, 2):
        fstop(" ERROR: iaorins=1, but idva != 0, 1, or 2; QUIT!")
    wna, ena = p.bt12wna, p.bt12ena
    pick = (lambda bt: bt.td_rv_pgv) if run.idva == 1 else (lambda bt: bt.td_rv_pga)
    if k == 3:
        return bt12_td_rv_for_pga_or_pgv_f(run.amag, run.rmod, pick(wna), wna, YNULL)
    if k == 4:
        return bt12_td_rv_for_pga_or_pgv_f(run.amag, run.rmod, pick(ena), ena, YNULL)
    w = bt12_td_rv_for_pga_or_pgv_f(run.amag, run.rmod, pick(wna), wna, YNULL)
    e = bt12_td_rv_for_pga_or_pgv_f(run.amag, run.rmod, pick(ena), ena, YNULL)
    return float(np.float32(0.5) * (np.float32(e) + np.float32(w)))  # as in Fortran, only a both-ynull average is caught


def get_motion(run, fup, perosc=0.0, common=None, dur4n_block=False):
    """Peak ground motion or oscillator response by random-vibration theory. Ports get_motion.

    run: RunState from setup_run with iaorins, idva, fosc, damp set. perosc is the oscillator period (s).
    common: RvCommon that keeps the values Fortran leaves in COMMON between calls (see RvCommon).
    dur4n_block: False runs the Fortran as shipped (iflag = 0, the dur4n fields are ynull). True runs the
    block that iflag = 0 switches off, which repeats the peak-factor calculation with the number of
    extrema and zero crossings taken over trms instead of durex.
    """
    p = run.params
    moments = [amom_rv(i, run, fup, p.eps_int) for i in (0, 1, 2, 4)]
    return motion_from_moments(run, perosc, *moments, common=common, dur4n_block=dur4n_block)


def motion_from_moments(run, perosc, amom0, amom1, amom2, amom4, common=None, dur4n_block=False):
    """Everything get_motion does after the four spectral moments: durations, number of extrema,
    rms, and the peak factors. Separate so that it can be tested with the moments Fortran computed."""
    res = _motion_from_moments(run, perosc, amom0, amom1, amom2, amom4, common, dur4n_block)
    return common.merge(res) if common is not None else res


def _anz_prime(dyp, anz):
    """Der Kiureghian and Asfura effective number of zero crossings (REAL arithmetic)."""
    F = np.float32
    if dyp <= F(0.10):
        return fmax(F(2.1), F(2.0) * dyp * anz)
    if dyp <= F(0.69):
        return (F(1.63) * np.power(dyp, F(0.45)) - F(0.38)) * anz
    return anz


def _motion_from_moments(run, perosc, amom0, amom1, amom2, amom4, common, dur4n_block):
    """get_motion after the moments, in REAL (float32) arithmetic in the order of the Fortran statements."""
    p = run.params
    F = np.float32
    res = RvResult()
    m0, m1, m2, m4 = F(amom0), F(amom1), F(amom2), F(amom4)
    res.amom0, res.amom1, res.amom2, res.amom4 = float(m0), float(m1), float(m2), float(m4)
    pi = F(PI)
    ynull = F(YNULL)

    with np.errstate(all="ignore"):
        arg1 = F(1.0) - m1 * m1 / m0 / m2
        if arg1 < 0.0:
            print(" !!! arg1 in deltay calc = " + " " + es_(10, 3, arg1) + "; .lt. 0, so setting = 0.0")
            arg1 = F(0.0)
        deltay = np.sqrt(arg1)  # "q" of Der Kiureghian (1980)
        xi = m2 / np.sqrt(m0 * m4)
        arg2 = F(1.0) - xi * xi
        if arg2 < 0.0:
            print(" !!! arg2 in eps_rv calc = " + " " + es_(10, 3, arg2) + "; .lt. 0, so setting = 0.0")
            arg2 = F(0.0)
        eps_rv = np.sqrt(arg2)
        freq20 = np.sqrt(m2 / m0) / (F(2.0) * pi)
        freq42 = np.sqrt(m4 / m2) / (F(2.0) * pi)
        res.deltay, res.xi, res.eps_rv = float(deltay), float(xi), float(eps_rv)
        res.freq20, res.freq42 = float(freq20), float(freq42)

        # Duration of excitation for the number of extrema, duration of rms for the amplitude.
        scale = run.scale
        res.dursource_calc = float(F(dursource(p, scale)))
        res.durpath_calc = float(F(durpath(run.rmod, p)))
        durex = F(res.dursource_calc) + F(res.durpath_calc)
        res.durex = float(durex)
        if run.iaorins >= 2:
            trms = _trms_osc(p, run, res, perosc, common)
            if trms is None:
                return _ynull_result(res)
        else:
            trms = float(durex)
        trms = F(trms)
        res.trms = float(trms)
        rms = np.sqrt(m0 / trms)
        res.rms_from_get_motion = float(rms)

        ane = F(2.0) * freq42 * durex
        anz = F(2.0) * freq20 * durex
        if ane <= 1.0:
            ane = F(1.002)
        if anz <= 1.33:
            anz = F(1.33)
        res.ane, res.anz = float(ane), float(anz)

        # Arias intensity (meaningful for PGA only): 0.0 * amom0 is NaN where amom0 is infinite
        if run.iaorins == 1 and run.idva == 2:
            res.arias_rv = float(pi / (F(2.0) * F(981.0)) * m0)
        else:
            res.arias_rv = float(F(0.0) * m0)

        td_rv_mod = F(_td_rv_mod(p, run)) if run.iaorins == 1 else F(1.0)
        res.td_rv_mod = float(td_rv_mod)
        if td_rv_mod == ynull:
            return _ynull_result(res)

        # Cartwright and Longuet-Higgins
        cl1 = np.sqrt(F(2.0) * np.log(anz))
        cl2 = cl1 + F(0.5772) / cl1
        res.pk_rms_cl_1, res.pk_rms_cl_2 = float(cl1), float(cl2)
        cl68, res.zup_used = cl68_numrcl_int(res.ane, res.xi, p.zup)
        res.pk_rms_cl_eq68 = float(F(cl68))
        res.pk_cl_eq68 = float(td_rv_mod * rms * F(cl68))
        res.pk_cl_1 = float(td_rv_mod * rms * cl1)
        res.pk_cl_2 = float(td_rv_mod * rms * cl2)

        # Der Kiureghian and Asfura asymptotic factors
        dyp = deltay if run.iaorins == 1 else fmax(deltay, F(run.damp))
        res.deltay_prime = float(dyp)
        anz_prime = _anz_prime(dyp, anz)
        res.anz_prime = float(anz_prime)
        if anz_prime > 1.0:
            dk1 = np.sqrt(F(2.0) * np.log(anz_prime))
            dk2 = dk1 + F(0.5772) / dk1
            res.pk_rms_dk_1, res.pk_rms_dk_2 = float(dk1), float(dk2)
            res.pk_dk_2 = float(td_rv_mod * rms * dk2)
        else:
            res.pk_rms_dk_1 = res.pk_rms_dk_2 = res.pk_dk_2 = YNULL

        # DK80 eq. 2 (the value gm_rv returns)
        res.na_dk80_eq2, pf = pf_dk80eq2pdf(res.anz, res.deltay, p.eps_int)
        res.pk_rms_dk80_eq2 = float(F(pf))
        gm = td_rv_mod * (rms * F(pf))
        res.pk_dk80_eq2 = res.gmsim = float(gm)

        # Block switched off in Fortran by iflag = 0: dur4n = trms instead of durex in the number of extrema.
        if not dur4n_block:
            res.ane_dur4n_trms = res.anz_dur4n_trms = res.anz_prime_dur4n_trms = YNULL
            res.pk_rms_dk_1_dur4n_trms = res.pk_rms_dk_2_dur4n_trms = res.pk_dk_2_dur4n_trms = YNULL
            res.zup_used_dur4n_trms = res.pk_rms_cl_eq68_dur4n_trms = res.pk_cl_eq68_dur4n_trms = YNULL
            return res
        ane4 = F(2.0) * freq42 * trms
        anz4 = F(2.0) * freq20 * trms
        if ane4 <= 1.0:
            ane4 = F(1.002)
        if anz4 <= 1.33:
            anz4 = F(1.33)
        res.ane_dur4n_trms, res.anz_dur4n_trms = float(ane4), float(anz4)
        anz_prime4 = _anz_prime(dyp, anz4)
        res.anz_prime_dur4n_trms = float(anz_prime4)
        dk1 = np.sqrt(F(2.0) * np.log(anz_prime4))
        res.pk_rms_dk_1_dur4n_trms = float(dk1)
        res.pk_rms_dk_2_dur4n_trms = float(dk1 + F(0.5772) / dk1)
        res.pk_dk_2_dur4n_trms = float(rms * F(res.pk_rms_dk_2_dur4n_trms))
        cl68_4, res.zup_used_dur4n_trms = cl68_numrcl_int(res.ane_dur4n_trms, res.xi, p.zup)
        res.pk_rms_cl_eq68_dur4n_trms = float(F(cl68_4))
        res.pk_cl_eq68_dur4n_trms = float(rms * F(cl68_4))
    return res


def gm_rv(run, fup, perosc=0.0, common=None, dur4n_block=False):
    """Motion measure set by run.iaorins and run.idva (1: PGD/PGV/PGA, 2: oscillator). Ports gm_rv.

    Sets fosc = 1/perosc for iaorins 2, the WWSSN value for iaorins 3, 1 otherwise, and idva = 0 for
    iaorins > 1, then calls get_motion. spect_scale and const_am0_gsprd are already done in setup_run.
    The spectrum calls inside get_motion overwrite r_ref (gsprd option 2) or r1_dmb_gsprd (option 1) in
    run.params, as gsprd_freq does to COMMON in Fortran (spectrum.gsprd_freq_side_effects).
    """
    fosc = 1.0
    if run.iaorins == 2:
        with np.errstate(all="ignore"):  # perosc = 0 gives an infinite frequency
            fosc = float(np.float32(1.0) / np.float32(perosc))
    elif run.iaorins == 3:
        fosc = 0.5 * (1.0 / 1.0 + 1.0 / 0.75)
    idva = 0 if run.iaorins > 1 else run.idva
    res = get_motion(replace(run, fosc=fosc, idva=idva), fup, perosc, common, dur4n_block)
    gsprd_freq_side_effects(run)
    return res


def gm_rv_many(run, fup, pers, common=None):
    """gm_rv for each period of pers with one RunState (an oscillator run): the list of RvResult, in order.

    The drivers that tabulate a spectrum call this once per magnitude and distance. smsim.fast replaces it with one
    vectorised call (`smsim.fast.drivers.use_fast`).
    """
    return [gm_rv(run, fup, per, common=common) for per in pers]
