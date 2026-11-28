"""gm_rv (get_motion, amom_rv, odeint, durations, oscillator corrections, peak factors) against Fortran.

reference/harness/test_rv.for reproduces gm_rv_drvr for M = 4, 5, 6, 7.5 at 5, 20, 100 km (rrup = 0 as in the
driver): PGD, PGV, PGA (iaorins 1) and oscillator response (iaorins 2, damping 0.05 and 0.02, nine
periods), for ena.params with osc_crrctn 0 to 5 and for the Stafford, WNA and OFR example files. Each run
writes the spectral moments, durations, number of extrema and zero crossings, rms, every peak factor
and gmsim. A Python run costs about 0.4 s, so the full ENA osc_crrctn = 4 grid is tested for PGx and a
period subset, and the other cases for M 5 and 6 at 20 km.

Three tests per run, so that the first failing name shows where Fortran and Python part.
test_setup_values: rmod, f_ff, source scale, durations. test_motion_from_moments feeds the Fortran moments
to the Python code that follows the moments (durations, extrema, rms, every peak factor, gmsim).
test_gm_rv runs the whole chain from the spectrum.

The four moments come from an adaptive Runge-Kutta integration (eps_int = 1e-5) whose steps depend on the last bits of the
integrand. The integrand and the integration are evaluated in float32 in the Fortran order, with the C-runtime functions
(spect32.py, integrate.py), so the moments, and deltay and the quantities that cancel digits, equal the Fortran values to the
10 digits the reference file holds (tests/test_rv_trace.py shows that every integrand value and every step is the same). What
differs is the code after the moments that stays in float64: cl68_numrcl_int (qromb with EPS 1e-6) and pf_dk80eq2pdf, which
give the peak factors and so the peak motions a deviation of up to 7e-7.
"""

from dataclasses import replace
from functools import lru_cache

import numpy as np
import pytest

from _ref import REF, read_name_values
from smsim.duration import durex
from smsim.params import read_params
from smsim.rv import get_fup, gm_rv, motion_from_moments
from smsim.spectrum import setup_run

# Order of the values the Fortran driver writes (subroutine pack in test_rv.for).
NAMES = ("gmsim amom0 amom1 amom2 amom4 ane anz eps_rv xi deltay deltay_prime anz_prime freq20 durex "
         "dursource_calc durpath_calc trms rms_from_get_motion zup_used pk_rms_cl_1 pk_rms_cl_2 "
         "pk_rms_cl_eq68 pk_cl_eq68 pk_rms_dk_2 pk_dk_2 pk_rms_dk80_eq2 pk_dk80_eq2 na_dk80_eq2 arias_rv "
         "avib avib_bj84 avib_lp99 fosc rmod f_ff fa fb am0").split()
MAGS = [4.0, 5.0, 6.0, 7.5]
DISTS = [5.0, 20.0, 100.0]
PERS = [0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0]
DAMPS = [0.05, 0.02]
YNULL = -9.99

SETUP = ("rmod", "f_ff", "fa", "fb", "am0", "durex", "dursource_calc", "durpath_calc")
CHECKED = ("deltay", "eps_rv", "xi", "freq20", "trms", "rms_from_get_motion", "ane", "anz", "avib",
           "avib_bj84", "avib_lp99", "zup_used", "pk_rms_cl_1", "pk_rms_cl_2", "pk_rms_cl_eq68", "pk_cl_eq68",
           "deltay_prime", "anz_prime", "pk_rms_dk_2", "pk_dk_2", "pk_rms_dk80_eq2", "pk_dk80_eq2",
           "arias_rv", "gmsim", "amom0", "amom1", "amom2", "amom4")
# Tolerance per quantity. The reference file holds 10 significant digits (es17.9e3), so rounding alone gives up to 5e-10 and the
# default is 1e-9. The quantities that are computed after the moments in float64 get about 1.5 times the maximum measured over
# all cases of this file (2026-11-28, the number after each name). The full chain and the chain from the Fortran moments give the
# same maxima, because the moments are equal.
PRINT = 1e-9  # measured maximum over all other quantities 4.7e-10
RTOL = {
    "gmsim": 4e-7,  # 2.7e-7  (ena_osc4 gm_1_1_1)
    "pk_dk80_eq2": 4e-7,  # 2.7e-7
    "pk_dk_2": 3e-7,  # 1.9e-7
    "pk_cl_eq68": 1e-6,  # 6.7e-7 (ofr gm_3_2_2): qromb of cl68_numrcl_int in float64, EPS 1e-6
    "pk_rms_cl_eq68": 1e-6,  # 6.9e-7
    "pk_rms_cl_1": 1.2e-7,  # 7.9e-8
    "pk_rms_cl_2": 1.2e-7,  # 7.4e-8
    "pk_rms_dk_2": 1.2e-7,  # 7.5e-8
    "rms_from_get_motion": 3e-7,  # 2.0e-7 (ena_osc5): trms from the float64 BT12 tables
    "trms": 4e-7,  # 2.3e-7
}


def rtol_of(n):
    return RTOL.get(n, PRINT)


def label_list():
    text = (REF.parent / "harness" / "test_rv.cases").read_text()
    return [ln.split()[0] for ln in text.split("\n") if ln.strip()]


@lru_cache(maxsize=None)
def load(label):
    p = read_params(REF / "variants" / f"rv_{label}.params", tdflag=False)
    d = {k: np.array(v, dtype=float) for k, v in read_name_values(REF / f"rv_{label}.txt").items()}
    return p, d, get_fup(p.fm, p.akappa, p.amp_cutoff)


EDGE = [(8.5, 20.0), (5.0, 3000.0)]  # outside the BT tables: M above 8, Rps above 1262 km


def runs(label):
    """(key, mag, dist, kind, id, ip) for the tested subset (id: idva for PGx, damping index for oscillators)."""
    out = []
    full = label == "ena_osc4"
    base_mr = [(1, 1), (2, 1)]  # M5 and M6 at 20 km
    mr = [(im, ir) for im in range(4) for ir in range(3)] if full else base_mr
    for im, ir in mr:
        for idv in range(3):
            out.append((f"gm_{im + 1}_{ir + 1}_{idv}", MAGS[im], DISTS[ir], "gm", idv, None))
    for im, ir in mr:
        if full:
            sel = [(0, ip) for ip in range(9)] if (im, ir) in base_mr else [(0, 0), (0, 3), (0, 6), (1, 4)]
        elif label.startswith("ena_osc"):
            sel = [(0, ip) for ip in range(9)] + [(1, 2), (1, 5)]
        else:
            sel = [(0, 1), (0, 3), (0, 5), (0, 7)]
        for idm, ip in sel:
            out.append((f"osc_{im + 1}_{ir + 1}_{idm + 1}_{ip + 1}", MAGS[im], DISTS[ir], "osc", idm, ip))
    if label.startswith("ena_osc"):
        for ie, (mag, dist) in enumerate(EDGE, 1):
            out += [(f"edge_{ie}_{idv}", mag, dist, "gm", idv, None) for idv in range(3)]
            out.append((f"edge_{ie}_osc", mag, dist, "osc", 0, 4))  # damping 0.05, period 0.5 s
    return out


CASES = [(lab, r) for lab in label_list() for r in runs(lab)]
IDS = [f"{a}:{b[0]}" for a, b in CASES]


def make_run(p, spec):
    """RunState and oscillator period for a case, set up the way gm_rv_drvr does (rrup = 0)."""
    _, mag, dist, kind, idm, ip = spec
    if kind == "gm":
        return setup_run(p, mag, dist, rrup=0.0, iaorins=1, idva=idm), 0.0
    return setup_run(p, mag, dist, rrup=0.0, iaorins=2, idva=0, damp=DAMPS[idm]), PERS[ip]


def compare(label, spec, f, res, rtol_of):
    """Compare every checked quantity of the RvResult res with the Fortran dict f."""
    key, _, _, kind, idm, _ = spec
    if abs(f["gmsim"] - YNULL) < 1e-4:  # Fortran leaves stale values after an early ynull return
        assert res.gmsim == YNULL, f"{label} {key}: Fortran returns ynull"
        return
    assert res.gmsim != YNULL, f"{label} {key}: Python returns ynull"
    for n in CHECKED:
        got, want = getattr(res, n), f[n]
        if kind == "gm" and n.startswith("avib"):
            continue  # not set for iaorins 1: Fortran shows the value left by an earlier call
        if n == "arias_rv" and not (kind == "gm" and idm == 2):
            assert got == 0.0
            continue
        np.testing.assert_allclose(got, want, rtol=rtol_of(n), atol=0, err_msg=f"{label} {key} {n}")


@pytest.mark.parametrize("label,spec", CASES, ids=IDS)
def test_setup_values(label, spec):
    p, d, _ = load(label)
    f = dict(zip(NAMES, d[spec[0]]))
    run, _ = make_run(p, spec)
    ds, dp, _ = durex(p, run.scale, run.rmod)
    dx = float(np.float32(ds) + np.float32(dp))  # REAL sum, as get_npts_for_td_calcs and get_motion form it
    got = [run.rmod, run.f_ff, run.scale.fa, run.scale.fb, run.scale.am0, dx, ds, dp]
    np.testing.assert_allclose(got, [f[n] for n in SETUP], rtol=PRINT, atol=0)  # measured 4e-10 at most


@pytest.mark.parametrize("label,spec", CASES, ids=IDS)
def test_motion_from_moments(label, spec):
    p, d, _ = load(label)
    f = dict(zip(NAMES, d[spec[0]]))
    run, perosc = make_run(p, spec)
    run = replace(run, fosc=(1.0 / perosc if perosc else 1.0), idva=(0 if run.iaorins > 1 else run.idva))
    res = motion_from_moments(run, perosc, f["amom0"], f["amom1"], f["amom2"], f["amom4"])
    if abs(f["gmsim"] - YNULL) < 1e-4:
        # Fortran returns ynull before the moments are used (oscillator outside the BT12 tables): so does the port
        assert abs(res.gmsim - YNULL) < 1e-4
        return
    compare(label, spec, f, res, rtol_of)


@pytest.mark.parametrize("label,spec", CASES, ids=IDS)
def test_gm_rv(label, spec):
    p, d, fup = load(label)
    f = dict(zip(NAMES, d[spec[0]]))
    run, perosc = make_run(p, spec)
    res = gm_rv(run, fup, perosc)
    compare(label, spec, f, res, rtol_of)
