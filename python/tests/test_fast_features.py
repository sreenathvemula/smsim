"""Features of smsim.fast that the program tests do not reach, each against the gfortran reference data.

1. fs_td_fast and fs_td_compat (the Fourier spectra of simulated series) against the Fortran driver test_fas_td_fs_td.for.
2. iaorins = 5, the WWSSN short-period branch of spect_amp that the Fortran source has commented out, against the Fortran
   run with the lines uncommented (reference/data/closeout_iaorins5_spinsf.txt).
3. The dur4n block of get_motion (durations of the rms in place of the excitation duration in the number of extrema), which
   the shipped Fortran switches off (iflag = 0), against a Fortran run with the block on (reference/data/rv_extra_*_dur4n.txt).
4. Geometric spreading options 1 and 2 in the fast time-domain path. gsprd_freq overwrites r1_dmb_gsprd (option 1) and r_ref
   (option 2) in COMMON when spect_amp calls it, so the spectrum of simulation 1 differs from the spectra of simulations 2 ...
   The Fortran a_ts_drvr ran 4 simulations with params files that have r_ref = 2 (reference/data/ats_fortran/gsprd1_m6 and
   gsprd2_m6, made by make_a_ts_ctl.py).

The largest differences measured on 2026-11-29 are in the comments next to the tolerances.
"""

import math
import re
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from _fast_cmp import diff_stats
from _fast_common import NAMES
from _ref import REF, RUN_ENA, read_name_values
from smsim.fortran_io import Console
from smsim.fs_td import fs_td
from smsim.fast import (TdSim, a_ts_peaks, fs_td_fast, get_npts_for_td_calcs, new_stream, read_params, setup_run,
                        spect_amp_fast)
from smsim.fast.drivers import use_fast
from smsim.fast.programs import fs_td_compat
from smsim.fast.rv import gm_rv_fast, motion_from_moments_fast
from smsim.rv import get_fup, gm_rv, motion_from_moments
from smsim.spectrum import spect_amp

# ------------------------------------------------------------------------------------------------ 1. fs_td
FILES = ["ena.params", "ena_n1.params", "ena_src11.params"]
AMAGS, RS = [5.0, 6.0, 5.5], [20.0, 50.0, 8.0]


def read_fs_reference():
    cases, cur = [], None
    for ln in (REF / "fas_td_fs_td.txt").read_text().splitlines():
        parts = ln.split()
        if parts[0] == "case":
            cur = {}
            cases.append(cur)
        else:
            cur[parts[0]] = np.array([float(v) for v in parts[1:]])
    return cases


FS_CASES = read_fs_reference()


def fs_setup(k):
    p = read_params(REF / "drv1_params" / FILES[k], tdflag=True)
    run = setup_run(p, AMAGS[k], RS[k], rrup=0.0)
    return p, run, get_npts_for_td_calcs(p, run)


def fs_columns(k):
    rows = [ln.split() for ln in (REF / f"fas_td_fs_td_{k + 1}.col").read_text().splitlines()[3:]]
    return np.array([[float(t) for t in r] for r in rows])


# measured (fs_td_fast, three cases): frequency 1.0e-5 (five printed digits), last spectrum 3.3e-5, E(fas) 2.9e-5, sqrt(E(fas^2))
# 2.9e-5, 10^E(log fas) 5.0e-7, each relative to the largest value of the column (the spectra of single series have deep minima)
FS_FAST_TOL = 1e-4


@pytest.mark.parametrize("k", [0, 1, 2])
def test_fs_td_fast_spectra(k):
    p, run, grid = fs_setup(k)
    freq, last, avg, sqavg, logavg = fs_td_fast(p, run, grid, new_stream(p), p.nsims)
    want = fs_columns(k)
    n = freq.size
    assert want.shape[0] == n
    names = {4: ("freq", freq), 7: ("last", last), 8: ("sqavg", sqavg), 9: ("avg", avg), 11: ("logavg", logavg)}  # 0-based columns of the file
    worst = {}
    for col, (name, got) in names.items():
        w = want[:, col]
        worst[name] = float(np.abs(got - w).max() / np.abs(w).max())
    print(f"MEASURED fs_td_fast case {k}: " + ", ".join(f"{a} {b:.2e}" for a, b in worst.items()))
    assert max(worst.values()) <= FS_FAST_TOL, worst


# measured (fs_td_compat against the Fortran driver, three cases): means, standard deviations, PGD and Arias intensity 1.2e-5,
# response spectra 1.1e-7, their standard deviations 1.6e-5
FS_SCALAR_TOL = 5e-5


@pytest.mark.parametrize("k", [0, 1, 2])
def test_fs_td_compat(k, tmp_path):
    want = FS_CASES[k]
    p, run, grid = fs_setup(k)
    nacc = 1 if k == 1 else 2
    res = fs_td_compat(p, run, grid, [0.1, 0.5, 2.0], 0.05, True, nacc, p.nsims, FILES[k],
                       Console([f"fas_td_fs_td_{k + 1}.col"], echo=False), tmp_path)
    got = [res.pgasim, res.pgasim_std, res.pgvsim, res.pgvsim_std, res.pgdsim, res.pgdsim_std, res.arias, res.arias_std]
    w = want["scalars"]
    e = {"scalars": float(np.max(np.abs(np.array(got) - w) / np.abs(w).clip(1e-300)))}
    if p.nsims == 1:  # standard deviations are zero for one simulation
        e["scalars"] = float(np.max(np.abs(np.array(got) - w)[::2] / np.abs(w)[::2]))
    e["psv"] = float(np.max(np.abs(res.psvsim - want["psvsim"]) / want["psvsim"]))
    if p.nsims > 1:
        e["psv_std"] = float(np.max(np.abs(res.psvsim_std - want["psvsim_std"]) / want["psvsim_std"]))
    print(f"MEASURED fs_td_compat case {k}: " + ", ".join(f"{a} {b:.2e}" for a, b in e.items()))
    assert max(e.values()) <= FS_SCALAR_TOL, e
    # the saved acc series, as float32, to the peak (series of 131072 samples)
    # the first 12 samples of the saved series (measured 2.0e-6 of the peak of the series, in all three cases)
    assert np.abs(res.acc_save[:12] - want["acc_save"]).max() <= 1e-5 * np.abs(res.acc_save).max()
    assert res.f_fas_td == f"fas_td_fs_td_{k + 1}.col"
    ref = (REF / f"fas_td_fs_td_{k + 1}.col").read_text()
    text = (tmp_path / res.f_fas_td).read_text().replace("Parameter file: " + FILES[k],
                                                          "Parameter file: ../data/drv1_params/" + FILES[k])
    rel, _ = diff_stats(text, ref, f"fs_td_{k}.col", norm="col", ignore={(4, 10)})
    print(f"MEASURED fs_td_compat case {k} Fourier-spectra file: {rel:.2e} of the column maximum")
    assert rel <= FS_FAST_TOL


def test_fs_td_compat_matches_the_reference_function(tmp_path):
    """fs_td_compat and the exact fs_td return the same quantities (the exact one equals Fortran to 1e-9)."""
    p, run, grid = fs_setup(0)
    a = fs_td(p, run, grid, [0.1, 1.0], 0.05, True, 2, p.nsims, FILES[0], Console(["a.col"], echo=False), tmp_path)
    b = fs_td_compat(p, run, grid, [0.1, 1.0], 0.05, True, 2, p.nsims, FILES[0], Console(["b.col"], echo=False), tmp_path)
    for name in ("pgasim", "pgvsim", "arias"):
        assert getattr(b, name) == pytest.approx(getattr(a, name), rel=1e-5)
    np.testing.assert_allclose(b.psvsim, a.psvsim, rtol=1e-5)
    ta = (tmp_path / "a.col").read_text()
    tb = (tmp_path / "b.col").read_text()
    rel, _ = diff_stats(tb, ta, "a.col against b.col", norm="col", ignore={(4, 10)})
    assert rel <= 5e-6


# ------------------------------------------------------------------------------------------------ 2. iaorins = 5
FREQS = [0.05, 0.1, 0.3, 0.75, 1.0, 1.7, 3.0, 5.0, 10.0, 20.0]


def read_closeout(name):
    return {ln.split()[0]: np.array(ln.split()[1:], dtype=float)
            for ln in (REF / f"closeout_{name}.txt").read_text().splitlines()}


def test_iaorins5_spinsf_branch():
    """spect_amp_fast(spinsf_branch=True) = 17.1 spinsf of the uncommented Fortran branch; without the flag h = 1 as shipped."""
    p = read_params(RUN_ENA / "ena.params")
    shipped, spin = read_closeout("iaorins5_as_shipped"), read_closeout("iaorins5_spinsf")
    f = np.array(FREQS)
    run1 = setup_run(p, 6.0, 20.0, rrup=0.0, iaorins=1, idva=2)
    run5 = setup_run(p, 6.0, 20.0, rrup=0.0, iaorins=5, idva=2)
    e = {
        "iaorins 1": np.max(np.abs(spect_amp_fast(f, run1) / spin["amp_iaorins_1"] - 1.0)),
        "iaorins 5 as shipped": np.max(np.abs(spect_amp_fast(f, run5) / shipped["amp_iaorins_5"] - 1.0)),
        "iaorins 5 spinsf": np.max(np.abs(spect_amp_fast(f, run5, spinsf_branch=True) / spin["amp_iaorins_5"] - 1.0)),
    }
    print("MEASURED iaorins 5: " + ", ".join(f"{a} {b:.2e}" for a, b in e.items()))
    # measured 1.9e-7 (iaorins 1), 1.9e-7 as shipped, 2.4e-7 spinsf (float64 against the float32 evaluation of Fortran)
    assert max(e.values()) <= 1e-6, e
    # the float64 branch equals the reference spinsf at the same frequencies
    np.testing.assert_allclose(spect_amp_fast(f, run5, spinsf_branch=True), spect_amp(f, run5, spinsf_branch=True), rtol=5e-6)


def test_iaorins5_scalar_input():
    p = read_params(RUN_ENA / "ena.params")
    run5 = setup_run(p, 6.0, 20.0, rrup=0.0, iaorins=5, idva=2)
    assert spect_amp_fast(2.5, run5, spinsf_branch=True) == pytest.approx(spect_amp(2.5, run5, spinsf_branch=True), rel=5e-6)


# ------------------------------------------------------------------------------------------------ 3. dur4n block
NAMES_X = list(NAMES[:33]) + ["ane_dur4n_trms", "anz_dur4n_trms", "pk_rms_cl_eq68_dur4n_trms", "pk_cl_eq68_dur4n_trms",
                                     "pk_rms_dk_2_dur4n_trms", "pk_dk_2_dur4n_trms", "dur4n"]
DUR4N = ("ane_dur4n_trms", "anz_dur4n_trms", "pk_rms_cl_eq68_dur4n_trms", "pk_cl_eq68_dur4n_trms", "pk_rms_dk_2_dur4n_trms",
         "pk_dk_2_dur4n_trms")
# measured (Fortran moments fed to the fast post-processing, 48 runs): ane and anz 1.3e-7, pk_rms_dk_2 and pk_dk_2 2.0e-7, the
# Cartwright and Longuet-Higgins factors 7.8e-5 (Fortran evaluates that integral in float32 with a cancellation, see README_fast.md)
DUR4N_TOL = {"ane_dur4n_trms": 5e-7, "anz_dur4n_trms": 5e-7, "pk_rms_dk_2_dur4n_trms": 1e-6, "pk_dk_2_dur4n_trms": 1e-6,
             "pk_rms_cl_eq68_dur4n_trms": 2e-4, "pk_cl_eq68_dur4n_trms": 2e-4}


def load_dur4n(label):
    d = read_name_values(REF / f"rv_extra_{label}_dur4n.txt")
    return {k: dict(zip(NAMES_X, [float(x) for x in v])) for k, v in d.items()}


@pytest.mark.parametrize("label", ["ena_osc4", "ena_osc1"])
def test_dur4n_block_from_fortran_moments(label):
    p = read_params(REF / "variants" / f"rv_{label}.params", tdflag=False)
    worst = {n: 0.0 for n in DUR4N}
    n_checked = 0
    for key, f in load_dur4n(label).items():
        parts = key.split("_")
        kind, im, ir = parts[0], int(parts[1]), int(parts[2])
        mag, dist = 4.5 + im, 20.0 * ir ** 2
        if kind == "gm":
            run = setup_run(p, mag, dist, rrup=0.0, iaorins=1, idva=int(parts[3]))
            perosc = 0.0
        else:
            perosc = 0.1 * 7.0 ** (int(parts[3]) - 1)
            run = replace(setup_run(p, mag, dist, rrup=0.0, iaorins=2, idva=0, damp=0.05), fosc=1.0 / perosc)
        if f["gmsim"] == -9.99:
            continue
        res = motion_from_moments_fast(run, perosc, f["amom0"], f["amom1"], f["amom2"], f["amom4"], dur4n_block=True)
        for n in DUR4N:
            got, want = getattr(res, n), f[n]
            assert math.isfinite(got) and math.isfinite(want), (key, n, got, want)
            worst[n] = max(worst[n], abs(got - want) / abs(want))
        n_checked += 1
    print(f"MEASURED dur4n {label} ({n_checked} runs): " + ", ".join(f"{a} {b:.1e}" for a, b in worst.items()))
    assert n_checked > 0
    for n in DUR4N:
        assert worst[n] <= DUR4N_TOL[n], (n, worst[n])


def test_dur4n_off_gives_ynull():
    p = read_params(REF / "variants" / "rv_ena_osc4.params", tdflag=False)
    f = load_dur4n("ena_osc4")["gm_1_1_2"]
    run = setup_run(p, 5.5, 20.0, rrup=0.0, iaorins=1, idva=2)
    res = motion_from_moments_fast(run, 0.0, f["amom0"], f["amom1"], f["amom2"], f["amom4"])
    assert all(getattr(res, n) == -9.99 for n in DUR4N)


@pytest.mark.parametrize("label", ["ena_osc4", "ena_osc1"])
def test_dur4n_block_whole_path_equals_reference(label):
    """gm_rv_fast(dur4n_block=True) integrates its own moments. It agrees with the reference gm_rv(dur4n_block=True) to the
    moment error of Fortran's odeint (README_fast.md): measured 1.4e-5 (ena_osc4) and 7.4e-4 (ena_osc1)."""
    p = read_params(REF / "variants" / f"rv_{label}.params", tdflag=False)
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    worst = 0.0
    for mag, dist in ((5.0, 20.0), (6.0, 100.0)):
        for per in (0.0, 0.2, 1.0, 5.0):
            if per == 0.0:
                run = setup_run(p, mag, dist, rrup=0.0, iaorins=1, idva=2)
            else:
                run = setup_run(p, mag, dist, rrup=0.0, iaorins=2, idva=0, damp=0.05)
            a = gm_rv(run, fup, per, dur4n_block=True)
            b = gm_rv_fast(run, fup, per, dur4n_block=True)
            for n in DUR4N:
                x, y = getattr(a, n), getattr(b, n)
                assert math.isfinite(y)
                worst = max(worst, abs(x - y) / abs(x))
    print(f"MEASURED dur4n whole path {label}: {worst:.1e}")
    assert worst <= 2e-3


# ------------------------------------------------------------------------------------------------ 4. gsprd options 1 and 2
ATS = REF / "ats_fortran"


def ats_peaks(name):
    text = (ATS / name / "a_ts_drvr.sum").read_text()
    block = text.split(" index       pga")[1].split("arithmetic")[0]
    rows = sorted((int(m[0]), float(m[1])) for m in re.findall(r"^\s*(\d+)\s+([-+\d.Ee]+)\s*$", block, re.M))  # sorted by pga in the file
    return np.array([v for _, v in rows])


def smc_series(path):
    lines = Path(path).read_text().splitlines()
    ints = [int(lines[11 + i][k:k + 10]) for i in range(6) for k in range(0, 80, 10)]
    data = []
    for ln in lines[27 + ints[15]:]:
        data += [float(ln[k:k + 10]) for k in range(0, len(ln), 10) if ln[k:k + 10].strip()]
    return np.array(data)


@pytest.mark.parametrize("opt", [1, 2])
def test_gsprd_option_in_the_fast_td_path(opt):
    name = f"gsprd{opt}_m6"
    p = read_params(REF / "variants" / f"co_gsprd{opt}_rref2.params", tdflag=True)
    run = setup_run(p, 6.0, 20.0, rrup=0.0)
    grid = get_npts_for_td_calcs(p, run)
    r_ref_before = p.r_ref
    sim = TdSim(p, run, grid, new_stream(p))
    acc = sim.batch(4)
    # the spectrum changes after simulation 1 (option 2: r_ref 2 -> 1; option 1: r1_dmb_gsprd = min(rmod, 60)) and then stays
    assert len(set(sim._spectra)) == 2 if opt == 2 else len(sim._spectra) >= 1
    if opt == 2:
        # TdSim works on a copy of the Params: the caller's r_ref stays 2, the copy of the simulation has the changed value
        assert r_ref_before == 2.0 and p.r_ref == 2.0 and sim.p.r_ref == 1.0
    want = ats_peaks(name)
    assert want.size == 4
    got = np.abs(acc).max(axis=1)
    # the Fortran summary prints 4 significant digits: compare with one printed unit
    unit = 10.0 ** (np.floor(np.log10(want)) - 3)
    assert np.all(np.abs(got - want) <= 1.001 * unit + 1e-5 * want), (got, want)
    # the saved series: smc files hold four significant digits
    worst = 0.0
    for i in range(4):
        s = smc_series(ATS / name / f"{name}_{i + 1:05d}.smc")
        worst = max(worst, float(np.abs(acc[i][:s.size] - s).max() / np.abs(s).max()))
    print(f"MEASURED gsprd option {opt}: series against the smc files {worst:.2e} of the peak")
    assert worst <= 2e-3  # one printed unit of the smc file is 1e-3 of the largest value of a record
    # simulation 1 differs from the others only through the spectrum: with the changed spectrum of 1 ... the peaks of 1 and 2
    # are compared with the Fortran values above, which is the test. The one-spectrum path would give another PGA for 1:
    p2 = read_params(REF / "variants" / f"co_gsprd{opt}_rref2.params", tdflag=True)
    p2.r_ref = 1.0 if opt == 2 else p2.r_ref
    if opt == 2:
        run2 = setup_run(p2, 6.0, 20.0, rrup=0.0)
        peaks_flat = a_ts_peaks(p2, run2, get_npts_for_td_calcs(p2, run2), new_stream(p2), 1)
        assert abs(peaks_flat[0] - want[0]) > 1.5 * unit[0]


@pytest.mark.parametrize("opt", [1, 2])
def test_gsprd_option_through_a_ts_peaks(opt):
    """a_ts_peaks (the path of a_ts_drvr) gives the Fortran peak accelerations of all four simulations."""
    p = read_params(REF / "variants" / f"co_gsprd{opt}_rref2.params", tdflag=True)
    run = setup_run(p, 6.0, 20.0, rrup=0.0)
    got = a_ts_peaks(p, run, get_npts_for_td_calcs(p, run), new_stream(p), 4)
    want = ats_peaks(f"gsprd{opt}_m6")
    unit = 10.0 ** (np.floor(np.log10(want)) - 3)
    assert np.all(np.abs(got - want) <= 1.001 * unit + 1e-5 * want), (got, want)
