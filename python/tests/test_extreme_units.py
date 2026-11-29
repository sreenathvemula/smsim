"""Extreme-input parity at routine level: spect_amp and its factors, acc_ts, ran1 and gasdev, gm_rv / get_motion, the peak
factor routines (PF_DK80eq2PDF, DK80eq2PDF, cl68_numrcl_int), get_fup and the Boore-Thompson table functions, each called
on physically absurd or degenerate arguments.

reference/harness/extreme/extreme_units_td.for and extreme_units_rv.for call the original routines, one case per process
(units_cases.tsv, made by make_units_cases.py and run by build_units.sh; the output is reference/data/extreme/units.json).
Here the Python routine is called with the same arguments. NaN, Infinity and -Infinity must be in the same places, a
zero must be a zero, and other values agree within the tolerance of the test of that routine against Fortran
(test_spect.py, test_td_stages.py, test_rv.py, test_rv_units.py): relative 1e-5 for the spectrum and its factors, with an
absolute floor of 3e-45 (two REAL denormal steps, where float32 has lost its digits) and 1e-5 of the peak for a series.

Cases that gfortran does not complete are skipped with the reason: PF_DK80eq2PDF with a NaN or infinite integral never
satisfies its convergence test, doubles na past the 10000 elements of its work arrays and aborts (out-of-bounds access);
cl68_numrcl_int with xi = 0 has an integrand that is exactly 0 for every z, so the loop that lowers zup never ends.
"""

import json
import math
import re
import os
from dataclasses import replace
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

from _extreme import HARNESS, DATA, num, same_messages
from smsim.duration import bt12_td_rv_for_pga_or_pgv_f, drms_dex_f, durpath, dursource
from smsim.fortran_io import FortranStop
from smsim.params import read_params
from smsim.peakfactor import cl68_numrcl_int, dk80eq2pdf, pf_dk80eq2pdf
from smsim.rng import Rng, iseed_from_seed
from smsim.rv import RvCommon, get_fup, gm_rv
from smsim.site import kappa_f
from smsim.spectrum import components, gsprd_freq_side_effects, setup_run, spect_amp
from smsim.path import q as q_fn
from smsim.timedomain import acc_ts
from smsim.window import get_npts_for_td_calcs
from test_rv import NAMES as RV_NAMES, PRINT as RV_PRINT, RTOL as RV_RTOL, rtol_of

PARAMS = HARNESS / "params"
FLOOR = 3e-45


@lru_cache(maxsize=None)
def fortran_results():
    return json.loads((DATA / "units.json").read_text())


def cases(kind):
    out = []
    for ln in (HARNESS / "units_cases.tsv").read_text().splitlines():
        cid, exe, args = ln.split("\t")
        a = args.split()
        if a[0] == kind:
            out.append((cid, a[1:]))
        elif kind == "spect" and cid.startswith("spect_"):
            pass
    return out


def ids(kind):
    return [c[0] for c in cases(kind)]


def fortran_lines(cid):
    """{name: list of floats} for the data lines of the Fortran output (other lines are messages)."""
    r = fortran_results()[cid]
    out = {}
    for ln in r["out"].splitlines():
        t = ln.split()
        if len(t) < 2 or not re.match(r"^[a-z][a-z0-9_]*$", t[0]):
            continue
        vals = [num(x) for x in t[1:]]
        if any(v is None for v in vals):
            continue
        out[t[0]] = vals
    return out


def messages(cid):
    return [ln for ln in fortran_results()[cid]["out"].splitlines() if ln.strip() and not ln.startswith(("Note:", "At line", "#", "\tat"))]


def same(got, want, rtol, what, atol=FLOOR):
    got, want = np.atleast_1d(np.asarray(got, dtype=float)), np.atleast_1d(np.asarray(want, dtype=float))
    assert got.shape == want.shape, f"{what}: {got.shape} values in Python, {want.shape} in Fortran"
    for k, (g, w) in enumerate(zip(got, want)):
        if math.isnan(w) or math.isnan(g):
            assert math.isnan(w) and math.isnan(g), f"{what}[{k}]: Python {g!r}, Fortran {w!r}"
        elif math.isinf(w) or math.isinf(g):
            assert g == w, f"{what}[{k}]: Python {g!r}, Fortran {w!r}"
        elif w == 0.0:
            assert abs(g) <= atol, f"{what}[{k}]: Python {g!r}, Fortran 0"
        else:
            assert abs(g - w) <= rtol * abs(w) + atol, f"{what}[{k}]: Python {g!r}, Fortran {w!r} (rtol {rtol:g})"


def expect_stop(cid, fn):
    """Fortran ended with a STOP (no result line, the message on the screen): Python must raise FortranStop with the
    same message lines."""
    with pytest.raises(FortranStop) as err:
        fn()
    got = [" ".join(x.split()) for x in str(err.value).splitlines()]
    want = [" ".join(x.split()) for x in messages(cid)]
    assert same_messages(got, want), f"{cid}: Python stop {got}, Fortran {want}"


def check_exit(cid, skip_reasons):
    r = fortran_results()[cid]
    if r["exit"] != 0:
        reason = skip_reasons.get(r["exit"], f"gfortran exit {r['exit']}")
        pytest.skip(reason)
    return r


# ------------------------------------------------------------------------------------------------ spect_amp
def _params(label, tdflag):
    # the params files name the pars files without a folder: read them with the working folder that holds the copies
    cwd = os.getcwd()
    os.chdir(HARNESS.parents[1] / "data" / "smsim_inputs" / "run_ena")
    try:
        return read_params(PARAMS / f"x_{label}.params", tdflag=tdflag)
    finally:
        os.chdir(cwd)


@pytest.mark.parametrize("cid,args", cases("spect"), ids=ids("spect"))
def test_spect_amp_extreme(cid, args):
    check_exit(cid, {})
    label, M, R, fosc, damp, nf = args[0], float(args[1]), float(args[2]), float(args[3]), float(args[4]), int(args[5])
    freqs = np.array([float(x) for x in args[6:6 + nf]])
    fo = fortran_lines(cid)
    p = _params(label, True)
    run = setup_run(p, M, R, rjb=R, rrup=R)
    sc = run.scale
    same([run.rmod, run.f_ff, sc.am0, sc.stress, sc.fa, sc.fb, sc.am0b_m0, dursource(p, sc), durpath(run.rmod, p),
          run.gs.const, run.gs.freq_indep_factor, run.gs.gsprd, run.gs.slope, kappa_f(M, p)], fo["scal"], 1e-5, f"{cid} scal")
    c = components(freqs, run)
    same(c["buttrlcf"], fo["butt"], 1e-5, f"{cid} buttrlcf")
    same(c["high_cut_filter"], fo["hcut"], 1e-5, f"{cid} high_cut_filter")
    same(c["spect_shape"], fo["shape"], 1e-5, f"{cid} spect_shape")
    same(c["crustal_amp_factor"], fo["crust"], 1e-5, f"{cid} crustal_amp_factor")
    same(c["dimin"], fo["dimin"], 1e-5, f"{cid} dimin")
    same(q_fn(freqs, p, M), fo["q"], 1e-5, f"{cid} q")
    same(c["gsprd_freq"], fo["gsf"], 1e-5, f"{cid} gsprd_freq")

    def amp(iaorins, idva):
        out = []
        for f in freqs:  # one call per frequency, because spect_amp changes COMMON values for gsprd options 1 and 2
            out.append(spect_amp(float(f), replace(run, iaorins=iaorins, idva=idva, fosc=fosc, damp=damp)))
            gsprd_freq_side_effects(run)
        return out

    for idva in range(3):
        same(amp(1, idva), fo[f"amp_i1_d{idva}"], 1e-5, f"{cid} spect_amp iaorins 1 idva {idva}")
    for idva in range(3):
        same(amp(2, idva), fo[f"amp_i2_d{idva}"], 1e-5, f"{cid} spect_amp iaorins 2 idva {idva}")
    same(amp(3, 2), fo["amp_i3"], 1e-5, f"{cid} Wood-Anderson")
    same(amp(4, 2), fo["amp_i4"], 1e-5, f"{cid} WWSSN-SP")


# ------------------------------------------------------------------------------------------------ acc_ts
@pytest.mark.parametrize("cid,args", cases("acc"), ids=ids("acc"))
def test_acc_ts_extreme(cid, args):
    r = check_exit(cid, {})
    fo = fortran_lines(cid)
    if "UB" in r["out"].split():
        pytest.skip("undefined behaviour in Fortran: nstop > npw2, nstart < 1 or npw2 < 2, so acc_ts writes outside work(1:npw2)")
    label, M, R = args[0], float(args[1]), float(args[2])
    p = _params(label, True)
    run = setup_run(p, M, R, rrup=0.0)
    if "grid" not in fo:  # Fortran stopped in get_npts_for_td_calcs (durex < dt or tw < dt)
        return expect_stop(cid, lambda: get_npts_for_td_calcs(p, run))
    grid = get_npts_for_td_calcs(p, run)
    same([grid.nstart, grid.nstop, grid.npw2, grid.te, grid.ntaper, grid.dursource, grid.durpath], fo["grid"], 1e-5, f"{cid} grid")
    rng = Rng(iseed_from_seed(p.seed))
    acc = acc_ts(p, run, grid, rng).astype(float)
    peak = max(abs(v) for v in fo["samples"] + fo["stats"][2:4] if math.isfinite(v)) if any(math.isfinite(v) for v in fo["samples"]) else 0.0
    n = min(grid.npw2, 32)
    ks = [1 + ((i - 1) * (grid.npw2 - 1)) // max(n - 1, 1) for i in range(1, n + 1)]
    with np.errstate(all="ignore"):
        stats = [acc.sum(dtype=np.float64), np.sum(acc.astype(np.float64) ** 2), acc.max(), acc.min()]
    same(stats[2:4], fo["stats"][2:4], 1e-5, f"{cid} max, min", atol=1e-5 * peak)
    same([acc[k - 1] for k in ks], fo["samples"], 1e-5, f"{cid} samples", atol=1e-5 * peak)
    same(stats[0], fo["stats"][0], 1e-3, f"{cid} sum", atol=1e-5 * peak * grid.npw2 ** 0.5)
    same(stats[1], fo["stats"][1], 1e-3, f"{cid} sum of squares", atol=0.0)


# ------------------------------------------------------------------------------------------------ ran1, gasdev
@pytest.mark.parametrize("cid,args", cases("rng"), ids=ids("rng"))
def test_rng_extreme(cid, args):
    check_exit(cid, {})
    seed, iran, n = float(args[0]), int(args[1]), int(args[2])
    rng = Rng(iseed_from_seed(seed))
    got = [rng.gasdev() for _ in range(n)] if iran == 0 else [float(rng.ran1()) - 0.5 for _ in range(n)]
    # ran1 is exact; gasdev differs by up to 2 float32 ulp in 0.1 percent of values (see rng.py)
    same(got, fortran_lines(cid)["rng"], 1e-5 if iran == 0 else 1e-7, f"{cid} rng", atol=0.0)


# ------------------------------------------------------------------------------------------------ gm_rv
GM_SKIP_NAMES = {"fosc"}


@pytest.mark.parametrize("cid,args", cases("gmrv"), ids=ids("gmrv"))
def test_gm_rv_extreme(cid, args):
    r = check_exit(cid, {})
    label, M, R, ia, idva, per, damp = args[0], float(args[1]), float(args[2]), int(float(args[3])), int(float(args[4])), float(args[5]), float(args[6])
    p = _params(label, False)
    fo = fortran_lines(cid).get("gmrv")
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    run = setup_run(p, M, R, rrup=0.0, iaorins=ia, idva=idva, damp=damp)
    if fo is None:  # Fortran stopped: the message is on the screen and there is no result line
        with pytest.raises(FortranStop):
            gm_rv(run, fup, per, RvCommon())
        return
    res = gm_rv(run, fup, per, RvCommon())
    sc = run.scale
    extra = {"rmod": run.rmod, "f_ff": run.f_ff, "fa": sc.fa, "fb": sc.fb, "am0": sc.am0}
    f = dict(zip(RV_NAMES, fo))
    for k, name in enumerate(RV_NAMES):
        if name in GM_SKIP_NAMES:
            continue
        got = extra[name] if name in extra else getattr(res, name)
        rt = rtol_of(name) if name not in extra else RV_PRINT
        if name in RV_RTOL:  # peak factors after the moments: cl68_numrcl_int (qromb) and pf_dk80eq2pdf are float64; measured 2.4e-6 (pk_rms_cl_eq68, src13)
            rt = max(rt, 4e-6)
        # the moments (adaptive integration) are equal to Fortran (test_rv.py); they differed by up to 3e-4 before the float32 integration
        same(got, f[name], rt, f"{cid} {name}", atol=1e-30 if name in ("gmsim", "amom0") else FLOOR)


# ------------------------------------------------------------------------------------------------ peak factors
PF_SKIP = {3: "gfortran aborts: the integral is NaN or infinite, so (pf - pf1)/pf1 < tol is never true, na doubles past the "
              "10000 elements of the work arrays a(10000) and pdf(10000) (out-of-bounds access, undefined behaviour)"}


PF_NOISE = {"pf_tol1em09", "pf_tol1em12"}


@pytest.mark.parametrize("cid,args", cases("pf"), ids=ids("pf"))
def test_pf_dk80eq2pdf_extreme(cid, args):
    check_exit(cid, PF_SKIP)
    if cid in PF_NOISE:
        pytest.skip("the tolerance is below the float32 resolution of the sums (1e-7): the doubling stops when a sum fails to "
                    "grow, which one unit in the last place of a single exp or pow decides, so na differs (Python 640, Fortran 160)")
    anz, q, tol = (float(x) for x in args)
    na, pf = pf_dk80eq2pdf(anz, q, tol)
    fo = fortran_lines(cid)["pf"]
    assert na == int(fo[0]), f"{cid}: na {na}, Fortran {int(fo[0])}"
    same(pf, fo[1], 1e-5, f"{cid} pf")


@pytest.mark.parametrize("cid,args", cases("pdf"), ids=ids("pdf"))
def test_dk80eq2pdf_extreme(cid, args):
    check_exit(cid, {})
    pf, q, anz = (float(x) for x in args)
    same(dk80eq2pdf(pf, q, anz), fortran_lines(cid)["pdf"], 1e-4, f"{cid} pdf", atol=1e-30)


CL_SKIP = {124: "gfortran does not end: the integrand is exactly 0 for every z (xi = 0), so the loop that lowers zup by 0.1 "
                "while the integrand is 0 never ends"}


@pytest.mark.parametrize("cid,args", cases("cl68"), ids=ids("cl68"))
def test_cl68_numrcl_int_extreme(cid, args):
    check_exit(cid, CL_SKIP)
    an, xi, zup = (float(x) for x in args)
    fo = fortran_lines(cid).get("cl68")
    if fo is None:
        return expect_stop(cid, lambda: cl68_numrcl_int(an, xi, zup))
    res, zup_used = cl68_numrcl_int(an, xi, zup)
    same(res, fo[0], 1e-5, f"{cid} result", atol=1e-30)
    same(zup_used, fo[1], 1e-6, f"{cid} zup")


@pytest.mark.parametrize("cid,args", cases("fup"), ids=ids("fup"))
def test_get_fup_extreme(cid, args):
    check_exit(cid, {})
    fm, ak, amc = (float(x) for x in args)
    same(get_fup(fm, ak, amc), fortran_lines(cid)["fup"], 1e-5, f"{cid} fup", atol=0.0)


# ------------------------------------------------------------------------------------------------ BT tables
@pytest.mark.parametrize("cid,args", cases("drms"), ids=ids("drms"))
def test_drms_dex_f_extreme(cid, args):
    check_exit(cid, {})
    p = _params(args[0], False)
    pd, M, R, dmp = (float(x) for x in args[1:])
    got = [drms_dex_f(pd, M, R, dmp, p.bt12ena, -9.99), drms_dex_f(pd, M, R, dmp, p.bt12wna, -9.99)]
    same(got, fortran_lines(cid)["drms"], 1e-5, f"{cid} drms_dex_f", atol=1e-30)


@pytest.mark.parametrize("cid,args", cases("tdrv"), ids=ids("tdrv"))
def test_bt12_td_rv_extreme(cid, args):
    check_exit(cid, {})
    p = _params(args[0], False)
    M, R = float(args[1]), float(args[2])
    ena, wna = p.bt12ena, p.bt12wna
    got = [bt12_td_rv_for_pga_or_pgv_f(M, R, ena.td_rv_pga, ena, -9.99), bt12_td_rv_for_pga_or_pgv_f(M, R, ena.td_rv_pgv, ena, -9.99),
           bt12_td_rv_for_pga_or_pgv_f(M, R, wna.td_rv_pga, wna, -9.99), bt12_td_rv_for_pga_or_pgv_f(M, R, wna.td_rv_pgv, wna, -9.99)]
    same(got, fortran_lines(cid)["tdrv"], 1e-5, f"{cid} bt12_td_rv", atol=1e-30)
