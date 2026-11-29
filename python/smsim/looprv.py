"""Core of the random-vibration loop drivers: tmrsk_loop_rv_drvr, TSKfromLoop.MRfromFile.rv_drvr and
tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params (ports of tmrs_loop_rv_drvr_core and the column
file headings of those programs).

Public API
    RvLoop(p, damp, less_output, f_col, f_sum, samples=None)
        .point(perosc, amag, rjb, h4rjb2rrup)   computes one T, M, R point and writes its column line(s)
    write_case_h4(nu_col, case, m1, h1, c1, c2, c3, m2, h2)    the "!" line after "Parameter file:"
    write_col_header(nu_col, tag_out, less_output, samples)    the column headings
    get_fup_write(nu_sum, fm, akappa, amp_cutoff)              get_fup, with its line in the summary file
    stress_from_control(p, stress)   what the drivers do for a stress taken from the control file
    update_stressc(p, amag)          the stressc that spect_scale leaves in COMMON for stress models 3 and 4

The Fortran drivers pass everything through COMMON blocks. Here p (a copy of the Params) plays the part of
the COMMON values that the drivers overwrite (akappa, dkappadmag, amagkref, stressc, istress_model, dlsdm and,
in the Sea22 driver, fr1 ... s2), and RvLoop keeps the values that the previous call of gm_rv left in COMMON.
Those matter when gm_rv returns early (a magnitude or distance outside the BT table): the columns that it did
not set keep the values of the call before, as in Fortran. Before the first call they are zero.
"""

import math
from dataclasses import replace

import numpy as np

from .constants import TWOPI
from .fortran_io import F32, f32, ffmt, ld_line, StopRun
from .path import q, rmod_calc
from .rv import _NAN as _UNSET, get_fup, gm_rv
from .source import spect_scale
from .spectrum import setup_run

_TWOPI32 = F32(TWOPI)

# COMMON values of /rv/ and /misc/ that the core prints; zero until a call of gm_rv sets them.
_STALE_NAMES = ("dursource_calc", "durpath_calc", "durex", "trms", "avib", "avib_bj84", "avib_lp99",
                "rms_from_get_motion", "anz", "amom0", "amom1", "amom2", "amom4", "deltay",
                "pk_rms_dk80_eq2", "pk_rms_cl_eq68", "pk_dk80_eq2", "pk_dk_2", "pk_cl_eq68")

FMT_LESS_NEG = ("(1x,f5.3, 1x,es11.4, 1x,es11.4, 1x,f6.3, 1x,f7.2, 1x,f5.2, 1x,f7.2, 1x,f8.3, 1x,f7.2, 1x,f6.4,"
                " 8x,i2, 1x,f8.2, 11x,es13.6, 13x,es13.6)")
FMT_LESS_POS = ("(1x,f5.3, 1x,es11.5, 1x,es11.5, 1x,f6.3, 1x,f7.2, 1x,f5.2, 1x,f7.2, 1x,f8.3, 1x,f7.2, 1x,f6.4,"
                " 8x,i2, 1x,f8.2, 11x,es13.6, 13x,es13.6)")
_FULL_TAIL = (" 1x,f6.3, 1x,f7.2, 1x,f5.2, 1x,f7.2, 1x,f8.3, 1x,f7.2, 1x,f6.4, 8x,i2, 1x,f8.2, 15x,es10.3, 13x,es10.3,"
              " 15x,es10.3, 14x,es10.3, 11x,es13.6, 13x,es13.6, 1x,f7.3, 1x,f7.3, 5x,es10.3, 3x,es10.3, 1x,es10.3,"
              " 2x,es10.3, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es10.3,"
              " 20x,es10.3, 18x,es10.3, 13x,i6, 1x,f9.2, 1x,es11.4, 1x,es11.4, 1x,es11.4, 1x,es11.4, 1x,es11.4,"
              " 16x,f5.2, 19x,es10.3, 1x,es10.3, 50x,es10.3, 1x,f8.2)")
FMT_FULL_NEG = "(1x,f5.3, 1x,es11.4, 1x,es11.4," + _FULL_TAIL
FMT_FULL_POS = "(1x,f5.3, 1x,es11.5, 1x,es11.5," + _FULL_TAIL
# Sea22 driver: an isample column in front, and for the less output the Q parameters at the end
FMT_SEA_LESS_POS = FMT_LESS_POS[:-1] + ", 5(1x,es10.3))"
FMT_SEA_LESS_POS = "(2x,i5," + FMT_SEA_LESS_POS[1:]
FMT_SEA_FULL_POS = "(2x,i5," + FMT_FULL_POS[1:]

FMT_HEAD_LESS = ("(2x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 5x,a, 5x,a, 5x,a, 1x,a, 3x,a, 1x,a, 1x,a)")
FMT_HEAD_FULL = ("(2x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 5x,a, 5x,a, 5x,a, 1x,a, 3x,a, 1x,a, 1x,a, 1x,a, 1x,a,"
                 " 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 6x,a, 7x,a, 1x,a, 4x,a, 4x,a, 4x,a, 6x,a,"
                 " 1x,a, 1x,a, 1x,a, 7x,a, 7x,a, 7x,a, 7x,a, 7x,a, 4x,a, 1x,a, 1x,a, 6x,a, 1x,a, 8x,a)")
FMT_HEAD_SEA_LESS = "(1x,a," + FMT_HEAD_LESS[1:-1] + ", 9x,a, 6x,a, 6x,a, 6x,a, 8x,a)"
FMT_HEAD_SEA_FULL = "(1x,a," + FMT_HEAD_FULL[1:]


def stress_from_control(p, stress):
    """The driver's way of using a stress from the control file: stress model 1, no magnitude dependence."""
    p.istress_model = 1
    p.stressc = f32(stress)
    p.dlsdm = 0.0


def update_stressc(p, amag):
    """The stressc and dlsdm that spect_scale leaves in COMMON after a call, as the drivers print them. Updates p.

    Sources 3 to 10 set stressc = 0 and dlsdm = 0 in their CASE, after the stress model has run, so the stress of
    stress models 3 and 4 is not kept for them (Fortran prints stressc = 0.0 in the summary line of the loop programs).
    For the other sources the stress of stress models 3 and 4 (source 13 forces model 4) is stored in stressc."""
    if 3 <= p.numsource <= 10:
        p.stressc = f32(0.0)
        p.dlsdm = 0.0
        return
    model = 4 if p.numsource == 13 else p.istress_model
    if model in (3, 4):
        p.stressc = f32(spect_scale(replace(p, numsource=1, istress_model=model), amag).stress)


def get_fup_write(nu_sum, fm, akappa, amp_cutoff):
    """get_fup: the upper frequency of the moment integrals, also written to the summary file."""
    fup = f32(get_fup(F32(fm), F32(akappa), F32(amp_cutoff)))
    nu_sum.write(" fup calculated in driver = " + ffmt("(1pe10.3)", fup))
    return fup


def write_case_h4(nu_col, case, m1, h1, c1, c2, c3, m2, h2):
    """The line after "Parameter file:" in the column file (SELECT CASE (case_h4rjb2rrup))."""
    if case == 0:
        nu_col.write("! No Rjb to Rrup conversion")
    elif case == 1:
        nu_col.write("! Parameters for Rjb2Rrup conversion: m1, h1, c1, c2, c3, m2, h2 = "
                     + ffmt("(7(1x,es10.3))", m1, h1, c1, c2, c3, m2, h2))
    elif case == 2:
        nu_col.write("! Use CY14 Ztor as h4rjb2rrup in Rjb to Rrup conversion")
    else:
        raise StopRun("! Invalid value of case_h4rjb2rrup; QUITTING")


def write_col_header(nu_col, tag_out, less_output, samples=False):
    t = tag_out
    first = ("sample",) if samples else ()
    if less_output:
        spec = FMT_HEAD_SEA_LESS if samples else FMT_HEAD_LESS
        extra = ("Q0", "eta_a", "eta_b", "eta_g", "c_q") if samples else ()
        nu_col.write(ffmt(spec, *first, "damp", "T:" + t, "F:" + t, "M", "Rjb", "h", "Rrup", "F_FF", "Rps", "k0",
                         "numsource", "S:" + t, "gmim_V76(useDK80eq2)(g)", "gmim_V76(useDK80eq2)(cgs)", *extra))
    else:
        spec = FMT_HEAD_SEA_FULL if samples else FMT_HEAD_FULL
        nu_col.write(ffmt(
            spec, *first, "damp", "T:" + t, "F:" + t, "M", "Rjb", "h", "Rrup", "F_FF", "Rps", "k0", "numsource",
            "S:" + t, "psa(cgs)_V76(useDK80eq2)", "psa(g)_V76(useDK80eq2)", "psv(cgs)_V76(useDK80eq2)",
            "sd(cgs)_V76(useDK80eq2)", "gmim_V76(useDK80eq2)(g)", "gmim_V76(useDK80eq2)(cgs)", "fa:" + t,
            "fb:" + t, "DurSource:" + t, "DurPath:" + t, "DurEx:" + t, "DurRMS:" + t, "DurRMS/DurEx", "T/DurEx",
            "DurOsc", "DurOsc/DurEx", "avib_used", "avib_bj84", "avib_lp99", "y_rms",
            "log(psa_V76(useDK80eq2)(cgs))", "log(psa_V76(useDK80eq2)(g))", "na_V76(useDK80eq2)", "anz", "amom0",
            "amom1", "amom2", "amom4", "dk-delta", "R2PF:V76(useDK80eq2)", "slope(power_of_rps_in_gsprd)",
            "gsprd", "R2PF:CL_eq68_(special_purpose,_to_compare_with_R2PF:DKeq02)", "Q"))


class _StaleView:
    """What gm_rv needs from RvCommon: the values the previous call left in COMMON (trms and avib when osc_crrctn has no
    branch). RvLoop keeps those values itself, so merge leaves the result alone."""

    def __init__(self, stale):
        self.d = stale

    def stale(self, name):
        return self.d[name]

    def merge(self, res):
        return res


class RvLoop:
    """State of one run of a random-vibration loop driver. See the module docstring.

    p: Params copy that the driver edits (akappa, stress, ...). samples: None, or a list of
    (Q0, eta_a, eta_b, eta_g) for the Sea22 driver. mech is the CY14 mechanism code passed to the
    driver's h4rjb2rrup_f (the Sea22 driver never sets it, so it is 0 there).
    """

    def __init__(self, p, damp, less_output, nu_col, nu_sum, samples=None):
        self.p = p
        self.damp = f32(damp)
        self.less = less_output
        self.nu_col, self.nu_sum = nu_col, nu_sum
        self.samples = samples
        self.fup = 0.0
        self.stale = {k: 0.0 for k in _STALE_NAMES}
        self.stale["na_dk80_eq2"] = 0
        # current M, R point (set by point())
        self.amag = self.rjb = self.h = self.rrup = self.rmod = self.f_ff = 0.0

    # -- COMMON values left by the last gm_rv -------------------------------------------------------
    def _absorb(self, res, iaorins):
        """Keep the values gm_rv set. A field that gm_rv did not reach keeps its old value: after an early
        return (res.gmsim < 0, a BT table out of range) everything it had not yet set, and for PGA and PGV the
        oscillator-only avib values. RvResult marks an unset field with NaN, and a NaN that was computed (the
        BT table lookup with a negative period gives NaN in Fortran too) is kept as NaN."""
        early = res.gmsim < 0.0
        osc_only = ("avib", "avib_bj84", "avib_lp99")
        for k in _STALE_NAMES:
            v = getattr(res, k)
            unset = v is _UNSET  # the object RvResult uses for a field gm_rv did not set (a computed NaN is another object)
            if not unset:
                self.stale[k] = v
        if not (early and res.pk_rms_dk80_eq2 is _UNSET):
            self.stale["na_dk80_eq2"] = res.na_dk80_eq2

    def prepare(self, amag, rjb, h4rjb2rrup):
        """The driver statements before the core: rrup = sqrt(rjb**2 + h**2), r = rrup, rmod = rmod_calc(...).
        Sets amag, rjb, h, rrup, rmod and f_ff (the values the driver prints and the core uses)."""
        self.amag, self.rjb, self.h = F32(amag), F32(rjb), F32(h4rjb2rrup)
        self.rrup = f32(np.sqrt(F32(self.rjb * self.rjb) + F32(self.h * self.h)))
        self.rmod, self.f_ff = rmod_calc(self.rrup, float(self.amag), self.p)
        self.rmod, self.f_ff = f32(self.rmod), f32(self.f_ff)

    def point(self, perosc):
        """Core for one period perosc at the point set by prepare()."""
        p = self.p
        perosc = F32(perosc)
        damp = F32(self.damp)
        if perosc == -1.0:
            iaorins, idva = 1, 1
        elif perosc == 0.0:
            iaorins, idva = 1, 2
        elif perosc > 0.0:
            iaorins, idva = 2, 0
        elif perosc == -2.0:
            iaorins, idva = 3, 0
        elif perosc == -3.0:
            iaorins, idva = 4, 0
        else:
            raise StopRun(f" *** perosc = {ld_line(float(perosc)).strip()} is invalid; QUITTING ***")

        nsamp = 1 if self.samples is None else len(self.samples)
        for isample in range(1, nsamp + 1):
            if self.samples is not None:
                q0, ea, eb, eg = self.samples[isample - 1]
                p.fr1, p.qr1, p.s1, p.ft1, p.ft2, p.fr2, p.qr2, p.s2 = -1.0, q0, ea, eb, eg, 0.0, 0.0, 0.0
            run = setup_run(p, float(self.amag), self.rrup, rjb=float(self.rjb), rrup=self.rrup,
                            h4rjb2rrup=float(self.h), iaorins=iaorins, idva=idva, damp=float(damp))
            res = gm_rv(run, self.fup, float(perosc), common=_StaleView(self.stale))
            self._absorb(res, iaorins)
            update_stressc(p, float(self.amag))
            self._write(res, run, perosc, iaorins, isample)
        # the summary line follows the loop over samples (the loop is the whole body in the other drivers)
        self._sum_line(perosc, run)

    def _write(self, res, run, perosc, iaorins, isample):
        p, st = self.p, self.stale
        f_ = F32
        smsim_out = res.gmsim
        ynull = smsim_out < 0.0
        twopi = _TWOPI32
        psa = psag = psv = sd = -999.9
        gmim_g = gmim_cgs = -999.9
        if perosc == -1.0:
            pgv_dk80 = -999.9 if ynull else st["pk_dk80_eq2"]
            psv = pgv_dk80
            gmim_g = gmim_cgs = psv
            freqosc = -1.0
        elif perosc == 0.0:
            if ynull:
                psa, psag, gmim_g, gmim_cgs = -999.9, -9.99, -9.99, -999.9
            else:
                psa = st["pk_dk80_eq2"]
                psag = float(f_(psa) / f_(981.0))
                gmim_g, gmim_cgs = psag, psa
            freqosc = 999.99
        elif perosc > 0.0:
            if ynull:
                psa, psag, gmim_g, gmim_cgs = -999.9, -9.99, -9.99, -999.9
            else:
                psv = st["pk_dk80_eq2"]
                psa = float(f_(twopi / perosc) * f_(psv))
                psag = float(f_(psa) / f_(981.0))
                gmim_g, gmim_cgs = psag, psa
                sd = float(f_(perosc / twopi) * f_(psv))
            freqosc = float(f_(1.0) / perosc)
        elif perosc == -2.0:
            psv = st["pk_dk80_eq2"]
            gmim_g = gmim_cgs = psv
            freqosc = -2.0
        else:  # -3
            psv = st["pk_dk80_eq2"]
            gmim_g = gmim_cgs = psv
            freqosc = -3.0

        numsource = p.numsource
        sea = self.samples is not None
        stress_codes = (1, 2, 11, 12) if sea else (1, 2, 11, 12, 13)
        stress_out = run.scale.stress if numsource in stress_codes else 0.0
        damp = F32(self.damp)
        durosc = float(f_(perosc) / (twopi * damp))
        if psa <= 0.0:
            log_psa = log_psag = -999.9
        else:
            log_psa = float(np.log10(f_(psa)))
            log_psag = float(np.log10(f_(psag)))
        q4t = -999.0 if perosc <= 0 else q(float(f_(1.0) / perosc), p, float(self.amag))

        fa, fb = run.scale.fa, run.scale.fb
        durex, trms = f_(st["durex"]), f_(st["trms"])
        base = (float(damp), float(perosc), freqosc, float(self.amag), float(self.rjb), float(self.h), self.rrup,
                self.f_ff, self.rmod, p.akappa, numsource, stress_out)
        sea_pos = sea and perosc >= 0.0  # in the Sea22 driver only the perosc >= 0 lines have isample
        head = (isample,) if sea_pos else ()
        if self.less:
            if perosc < 0.0:
                spec = FMT_LESS_NEG
            else:
                spec = FMT_SEA_LESS_POS if sea else FMT_LESS_POS
            tail = (p.qr1, p.s1, p.ft1, p.ft2, p.c_q) if sea_pos else ()
            self.nu_col.write(ffmt(spec, *head, *base, gmim_g, gmim_cgs, *tail))
        else:
            if perosc < 0.0:
                spec = FMT_FULL_NEG
            else:
                spec = FMT_SEA_FULL_POS if sea else FMT_FULL_POS
            vals = (psa, psag, psv, sd, gmim_g, gmim_cgs, fa, fb, st["dursource_calc"], st["durpath_calc"], durex,
                    trms, float(f_(trms) / f_(durex)), float(f_(perosc) / f_(durex)), durosc,
                    float(f_(durosc) / f_(durex)), st["avib"], st["avib_bj84"], st["avib_lp99"],
                    st["rms_from_get_motion"], log_psa, log_psag, st["na_dk80_eq2"], st["anz"], st["amom0"],
                    st["amom1"], st["amom2"], st["amom4"], st["deltay"], st["pk_rms_dk80_eq2"], run.gs.slope,
                    run.gs.gsprd, st["pk_rms_cl_eq68"], q4t)
            self.nu_col.write(ffmt(spec, *head, *base, *vals))

    def _sum_line(self, perosc, run):
        nu = self.nu_sum
        nu.blank()
        nu.write(" damp, perosc, amag, rjb, rrup, r, f_ff, rmod, stress = ")
        nu.ld(self.damp, float(perosc), float(self.amag), float(self.rjb), self.rrup, self.rrup, self.f_ff,
              self.rmod, run.scale.stress)
