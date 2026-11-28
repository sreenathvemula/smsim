"""Fourier amplitude spectrum of ground motion for one magnitude and distance (port of spect_amp).

Typical use, equivalent to what a_ts_drvr and gm_rv_drvr do before calling spect_amp:

    p = read_params("ena.params")
    run = setup_run(p, amag=6.0, r=20.0)           # rmod_calc, spect_scale, const_am0_gsprd
    fas = spect_amp(freqs, run)                    # acceleration FAS, default iaorins=1, idva=2

Public API
    RunState                                  per-run state (replaces the COMMON values)
    setup_run(params, amag, r, rjb=None, rrup=None, h4rjb2rrup=0.0, iaorins=1, idva=2, fosc=0.0, damp=0.0)
        -> RunState
    spect_amp(f, run)                         -> spectral amplitude at f (Hz, scalar or array)
    smsimfas(freq, run)                       -> spect_amp on a frequency array (Fortran SMSIMFAS)
    components(f, run)                        -> dict of the factors multiplied in spect_amp

Related functions, importable from their modules:
    source.spect_scale, source.spect_shape, path.rmod_calc, path.h4rjb2rrup_f, path.const_am0_gsprd,
    path.gsprd_freq, path.q, site.crustal_amp_factor, site.dimin, site.kappa_f,
    filters.buttrlcf, filters.high_cut_filter, duration.dursource, duration.durpath, duration.durex.

Units: f in Hz, distances in km, moment in dyne-cm. The result for idva = 0, 1, 2 is the Fourier
amplitude of displacement (cm-s), velocity (cm) or acceleration (cm/s) in SMSIM's units.

Distances. Fortran drivers set r (the distance the params file expects, usually Rrup) and compute
rmod = rmod_calc(r, ...). a_ts_drvr and gm_rv_drvr never set rrup, so rrup is 0 in those programs.
The loop drivers (tmrsk_loop_*) set rjb, h4rjb2rrup, rrup = sqrt(rjb^2 + h^2), r = rrup. rrup only
matters for i_gsprd_option 7 and for fr1 = -1. Here rrup defaults to r.
"""

from dataclasses import dataclass

import numpy as np

from .constants import TWOPI
from .f32math import choose32
from .filters import buttrlcf, high_cut_filter
from .path import GsprdConst, const_am0_gsprd, gsprd_freq, rmod_calc
from .response import instrument_response
from .site import crustal_amp_factor, dimin
from .source import SourceScale, spect_scale, spect_shape
from .spect32 import Spect32


@dataclass
class RunState:
    """Everything spect_amp reads from COMMON for one magnitude and distance."""

    params: object  # Params
    amag: float
    r: float  # input distance (km), usually Rrup
    rjb: float
    h4rjb2rrup: float
    rrup: float
    f_ff: float  # finite-fault factor (km)
    rmod: float  # point-source distance Rps (km)
    scale: SourceScale  # am0, stress, fa, fb, am0b_m0
    gs: GsprdConst  # const, freq_indep_factor, gsprd, slope
    iaorins: int  # 1 ground motion, 2 oscillator (psv), 3 Wood-Anderson, 4 WWSSN-SP
    idva: int  # 0 displacement, 1 velocity, 2 acceleration
    fosc: float  # oscillator frequency (Hz), iaorins 2
    damp: float  # oscillator damping, iaorins 2


def setup_run(p, amag, r, rjb=None, rrup=None, h4rjb2rrup=0.0, iaorins=1, idva=2, fosc=0.0, damp=0.0,
              prev_stress=0.0):
    """Compute the per-run state: rmod and f_ff, source scaling and the frequency-independent factor.

    Follows the driver order: rmod_calc, spect_scale, const_am0_gsprd. rjb defaults to r and rrup
    to r (see the module docstring). Defaults iaorins = 1, idva = 2 are the a_ts_drvr values
    (acceleration of ground motion). gm_rv_drvr uses iaorins = 2 with idva = 0 for oscillator response.
    prev_stress is the stress left in COMMON by the previous run (only used when istress_model has no branch).
    """
    rjb = r if rjb is None else rjb
    rrup = r if rrup is None else rrup
    rmod, f_ff = rmod_calc(r, amag, p)
    scale = spect_scale(p, amag, prev_stress)
    gs = const_am0_gsprd(p, scale.am0, amag, rmod, rrup)
    return RunState(p, amag, r, rjb, h4rjb2rrup, rrup, f_ff, rmod, scale, gs, iaorins, idva, fosc, damp)


def components(f, run):
    """The factors that spect_amp multiplies, as a dict of arrays (before the instrument term).

    Keys: buttrlcf, high_cut_filter, spect_shape, crustal_amp_factor, dimin, gsprd_freq (1 if
    i_gsprd_option is 0, 6 or 7). spect_amp_displacement is their product times freq_indep_factor.
    """
    p = run.params
    f = np.asarray(f, dtype=float)
    out = {
        "buttrlcf": buttrlcf(f, p.fcut, p.norder),
        "high_cut_filter": high_cut_filter(f, p),
        "spect_shape": spect_shape(f, run.scale),
        "crustal_amp_factor": crustal_amp_factor(f, p.famp, p.amp, 2),  # interp_type 2: lin f, log A
        "dimin": dimin(f, p, run.amag, run.rmod, run.rrup),
    }
    if 0 < p.i_gsprd_option < 6:
        out["gsprd_freq"] = gsprd_freq(f, run.rmod, p.r_ref, p.i_gsprd_option, p.r1_dmb_gsprd,
                                       p.pgsprd_r_le_r1_lf, p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1,
                                       p.ft1_dmb_gsprd, p.ft2_dmb_gsprd)
    else:
        out["gsprd_freq"] = np.ones(f.shape)
    return out


def gsprd_freq_side_effects(run):
    """What gsprd_freq leaves in COMMON when spect_amp calls it (Fortran passes COMMON variables).

    Option 1 sets its argument r1 = min(rmod, 60), which overwrites r1_dmb_gsprd. Option 2 sets
    r_ref = 1.0, which overwrites r_ref and so changes const in the next const_am0_gsprd call (setup_run).
    Both are applied to run.params, the Python counterpart of COMMON. The first has no effect on a result.
    The second changes the output when the params file has gsprd option 2 with r_ref /= 1 and a driver
    computes more than one magnitude and distance per params file (gm_rv_drvr).
    """
    p = run.params
    if p.i_gsprd_option == 1:
        p.r1_dmb_gsprd = float(np.float32(min(run.rmod, 60.0)))
    elif p.i_gsprd_option == 2:
        p.r_ref = 1.0


def spect_amp(f, run, spinsf_branch=False):
    """Fourier spectral amplitude at f (Hz, scalar or array). Ports spect_amp.

    = h * (2*pi*f)**idva * freq_indep_factor * buttrlcf * high_cut_filter * spect_shape
      * crustal_amp_factor * dimin * gsprd_freq, with h the instrument or oscillator response.
    spinsf_branch=True enables iaorins = 5, the WWSSN-SP branch that is commented out in Fortran.

    The value is the float32 (REAL) result of the Fortran operations in their order, with the C-runtime powf, expf and
    so on (spect32.Spect32), returned as float64. A run with an option that stops the Fortran program (numsource,
    itype_hcfilt or i_gsprd_option out of range) takes the float64 code below, which raises the stop.
    """
    if not spinsf_branch and Spect32.supported(run):
        S = Spect32(run)
        farr = np.asarray(f, dtype=float)
        if farr.ndim == 0:
            return float(S(farr))
        return S.vec(farr.ravel()).astype(float).reshape(farr.shape)
    return _spect_amp64(f, run, spinsf_branch)


def _spect_amp64(f, run, spinsf_branch=False):
    """spect_amp in float64 (rounded to float32 only where overflow, underflow or NaN decide the result)."""
    f = np.asarray(f, dtype=float)
    c = components(f, run)
    r32 = np.float32
    h, idva = instrument_response(f, run.iaorins, run.idva, run.fosc, run.damp, spinsf_branch)
    with np.errstate(all="ignore"):
        # Fortran forms the product in REAL, in the order of its expression. Overflow gives inf, underflow gives
        # denormals or 0 and 0 * inf gives NaN. The float32 product decides those cases. Where the float32
        # result is a normal number the float64 product is used (float32 rounding of every spectrum value
        # would only add noise of 6e-8 to the adaptive integrals of the random-vibration code).
        tiny = np.finfo(r32).tiny
        d32 = r32(run.gs.freq_indep_factor)
        denorm = np.zeros(f.shape, dtype=bool)  # a denormal partial product has lost digits
        for key in ("buttrlcf", "high_cut_filter", "spect_shape", "crustal_amp_factor", "dimin"):
            d32 = d32 * np.asarray(c[key]).astype(r32)
            denorm |= (np.abs(d32) < tiny) & (d32 != 0)
        if 0 < run.params.i_gsprd_option < 6:
            d32 = np.asarray(c["gsprd_freq"]).astype(r32) * d32
            denorm |= (np.abs(d32) < tiny) & (d32 != 0)
        out32 = h.astype(r32) * np.power(r32(TWOPI) * f.astype(r32), r32(idva)) * d32
        denorm |= (np.abs(out32) < tiny) & (out32 != 0)
        disp = run.gs.freq_indep_factor
        for v in c.values():
            disp = disp * v
        out64 = h * (TWOPI * f) ** float(idva) * disp
        out = choose32(out32, out64, denorm)
    return out if f.ndim else float(out)


def smsimfas(freq, run):
    """Spectrum on a frequency array. Ports SMSIMFAS (spect_scale and const_am0_gsprd are in setup_run)."""
    return spect_amp(np.asarray(freq, dtype=float), run)
