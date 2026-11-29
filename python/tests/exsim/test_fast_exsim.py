"""exsim.fast (float64, vectorised) against the gfortran build of the original EXSIM_DMB.

Every comparison is with the files and stage dumps that the Fortran program wrote (reference/data/exsim), not with the
bit-exact Python port. The tests import nothing from the float32-emulation code.

(a) Boore's run_check (207 subfaults, 65536 samples, 2 sites, 2 hypocentres, 5 simulations).
(b) The 74 whole-program variants of run_variants, which switch on every option of the program, and the six STOP cases.
(c) The stage dumps of 12 instrumented Fortran runs (stages.txt): integers equal, series and spectra to a fraction of the peak.
(d) A selection of the extreme cases of extreme_fortran.

Tolerances (measured maxima are in the comments; they are the numbers of README_fast.md):
  - Every integer token (sample counts, subfault counts, i0 and j0, number of samples) and every integer of a stage dump
    (nsubsource, iFFTsub, ishift, nhigh, npts, npw2, j05, j75) equals the Fortran value. Measured largest difference 0.
  - A real token of a summary file (h_f0, times, distances, hypo_info, psa_fs) differs by at most 1 unit of its last printed digit
    (measured largest 1 unit, in 17 percent of the files; 0 in the others). The relative size of that unit is 1e-4 to 1e-7.
  - A sample of an acceleration or Husid file differs by at most 1e-4 of the series peak (measured 8.2e-5 over the 68 variants,
    the resolution of the 5 printed digits at a sample near the peak).
  - Stage dumps carry nine digits. Measured over the 12 runs, as a fraction of the largest value of the stage: subfault series
    (wave) 1.2e-6, summed series 7e-7 (5e-6 with the analytical pulse), PSA 2e-6 (papa) and 5e-7 (others), FAS 1.7e-6 (papa)
    and 6e-7 (others), peak motions 1.3e-6; the float32 setup quantities (f0, distances, durations, arrival times) 4e-10.
"""

import re
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
import pytest

from _fastcmp import DATA, VARIANTS, compare_dir, compare_files, run_fast, tokens

ROOT = DATA.parents[1]
CASES = [c.strip() for c in (ROOT / "harness" / "exsim" / "exsim_dmb_run.cases").read_text().split("\n") if c.strip()]
STOP_CASES = [c for c in CASES if c.startswith("stop_")]
RUN_CASES = [c for c in CASES if not c.startswith("stop_")]
STAGE_LABELS = "base papa_on scale_1 scale_3 wind_box dyn_off rise_1 hypo_fixed slip_random lowfreq_avg1 lowfreq_avg2 sites_flag3_move".split()

UNITS_MAX = 1.5      # last printed digit (measured 1.0)
SERIES_MAX = 1.0e-4  # fraction of the series peak in the printed files (measured 8.2e-5)
STAGE_MAX = 1.5e-6   # fraction of the largest value of a stage (measured 1.3e-6, in wave and simsc)
STAGE_MAX_PAPA = 6.0e-6  # analytical pulse run: the pulse is subtracted in the Fourier amplitude (measured 4.9e-6, in total2)


@lru_cache(maxsize=None)
def fast_run(label):
    return run_fast(label)


def screen_lines(text):
    return [ln.rstrip() for ln in text.replace("\r\n", "\n").split("\n")
            if ln.strip() and not ln.startswith("Note: The following floating-point exceptions")]


def check_stats(stats, problems, what, units_max=UNITS_MAX):
    assert not problems, f"{what}: " + "; ".join(problems[:4])
    for kind, s in stats.items():
        assert s["units"] <= units_max, (what, kind, s)
        assert s["peak"] <= SERIES_MAX, (what, kind, s)


# ---------------------------------------------------------------------------------------------------- (a) run_check

def test_run_check_against_gfortran():
    from _paths import EXSIM_FORTRAN_DIR
    src = EXSIM_FORTRAN_DIR / "run_check"
    import shutil, tempfile
    work = Path(tempfile.mkdtemp(prefix="fast_runcheck_"))
    for n in ("exsim_dmb.params", "crustal_amps_sample.txt", "site_amps_sample.txt"):
        shutil.copy(src / n, work / n)
    import contextlib, io, os
    from exsim.fast import run_exsim_fast
    from exsim.params import read_params
    cwd = os.getcwd()
    os.chdir(work)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            run_exsim_fast(read_params("exsim_dmb.params"), outdir=".")
    finally:
        os.chdir(cwd)
    ref = DATA / "run_check_gfortran"
    stats, problems = {}, []
    for f in sorted(ref.glob("Sites_*")):
        kind = "series" if ("_acc_" in f.name or "_husid_" in f.name) else "summary"
        r = compare_files((work / f.name).read_text(), f.read_text(), f.name, series=kind == "series")
        problems += r["problems"]
        s = stats.setdefault(kind, dict(units=0.0, peak=0.0, rel=0.0))
        for k in s:
            s[k] = max(s[k], r[k])
    # measured: summary 1 unit (psa_fs relative 9.5e-5), series 4.0e-5 of the peak
    check_stats(stats, problems, "run_check")


# ---------------------------------------------------------------------------------------------------- (b) variants

@pytest.mark.parametrize("label", RUN_CASES)
def test_variant_against_gfortran(label):
    work, screen, err = fast_run(label)
    assert err is None, repr(err)
    want = screen_lines((DATA / "run_fortran" / label / "screen.txt").read_text())[1:]  # the first line is the prompt
    assert screen_lines(screen) == want
    stats, problems = compare_dir(work, DATA / "run_fortran" / label)
    check_stats(stats, problems, label)


@pytest.mark.parametrize("label", STOP_CASES)
def test_stop_cases(label):
    """The STOP of the Fortran program: the same screen text, the same files written before it, then FortranStop."""
    from smsim.fortran_io import FortranStop, FortranValueError
    work, screen, err = fast_run(label)
    assert isinstance(err, (FortranStop, FortranValueError)), repr(err)
    want = screen_lines((DATA / "run_fortran" / label / "screen.txt").read_text())[1:]
    assert screen_lines(screen) == want
    stats, problems = compare_dir(work, DATA / "run_fortran" / label)
    check_stats(stats, problems, label)


# ---------------------------------------------------------------------------------------------------- (c) stages

INT_TAGS = {"hyp", "ints", "nact", "nnfa"}


def _fortran_stages(label):
    fo = defaultdict(list)
    for ln in (DATA / "run_fortran" / label / "stages.txt").read_text().split("\n"):
        if ln.strip():
            tag, *vals = ln.split()
            fo[tag].append(np.array([float(v) for v in vals]))
    return fo


@lru_cache(maxsize=None)
def stage_run(label):
    st = []
    work, screen, err = run_fast(label, stages=st)
    assert err is None, repr(err)
    py = defaultdict(list)
    for t in st:
        py[t[0]].append(np.concatenate([np.atleast_1d(np.asarray(x, dtype=float)).ravel() for x in t[1:]]))
    return py


@pytest.mark.parametrize("label", STAGE_LABELS)
def test_stage_dumps(label):
    py, fo = stage_run(label), _fortran_stages(label)
    worst = {}
    for tag, want in fo.items():
        if tag not in py:
            continue  # avamp, accum, nnfa are internal values of the float32 code
        assert len(py[tag]) == len(want), tag
        for k, (a, b) in enumerate(zip(py[tag], want)):
            assert a.size == b.size, (tag, k)
            if tag in INT_TAGS:
                assert np.array_equal(a, b), (tag, k, a, b)
                continue
            if tag == "simsc":  # pga, pgv, j05, j75, husid_end
                assert a[2] == b[2] and a[3] == b[3], (tag, k, a, b)
                a, b = a[[0, 1, 4]], b[[0, 1, 4]]
            both_nan = np.isnan(a) & np.isnan(b)
            d = np.where(both_nan, 0.0, np.abs(a - b))
            scale = max(np.abs(b[np.isfinite(b)]).max(initial=0.0), 1e-300)
            worst[tag] = max(worst.get(tag, 0.0), float(d.max() / scale))
    for tag, w in worst.items():
        assert w <= (STAGE_MAX_PAPA if label == "papa_on" else STAGE_MAX), (label, tag, w)


def test_stage_integers_present():
    py = stage_run("base")
    assert len(py["ints"]) == 64 and len(py["hyp"]) == 4


# ---------------------------------------------------------------------------------------------------- (d) extremes

EXTREME = DATA / "extreme_variants"
EXTREME_FORTRAN = DATA / "extreme_fortran"
# physically odd but finite inputs: one subfault, many subfaults, large and small magnitude, distances, hypocentre corners,
# stress, kappa, Q, spreading, pulsing, dt, seed, frequency band, amplification tables, low-cut, pulse
EXTREME_CASES = """one_subfault one_subfault_dyn_pulse100 many_subfaults_200 many_subfaults_1001_along_strike fault_dip_0
fault_dip_90 fault_strike_negative fault_depth_zero m_wc_huge site_dist_0 site_dist_1e4 site_flag3_origin site_on_trace_h0
hypo_c00 hypo_cLW hypo_edge_mid_ymax hypo_random_five slip_file_extreme_ratio slip_random_one_sub stress_1e-3 stress_1e5_rise1
kappa_100 fmax_tiny q0_1 q_s_huge gsprd_exp_minus3 gsprd_rlow_unsorted dyn_on_pulse100_many vrup_tiny vrup_above_1 rise_0 dt_1e-4
dt_1e-3 seed_0 seed_2147483646 seed_fraction freq_at_nyquist freq_near_0 damp_100 lowcut_negative win_eps0 win_boxcar_taper_half
crustal_unsorted crustal_duplicate_freq papa_t0_beyond_record papa_gama_huge fas_avg_0 scale_3_stress_1e5 dur_hinges_unsorted
nsims_zero nsims_negative m_12 stress_1e5 fault_huge_float""".split()


def _extreme_labels():
    path = ROOT / "harness" / "exsim" / "extreme" / "extreme.cases"
    return [c.strip() for c in path.read_text().split("\n") if c.strip()]


@pytest.mark.parametrize("label", EXTREME_CASES)
def test_extreme_case(label):
    """Same screen text and files as Fortran (a STOP of the Fortran run is a FortranStop or FortranValueError here).
    Measured over the 258 extreme cases whose Fortran result is reproducible: all write the same files with the same
    integers, 221 agree within 2.5 printed units (220 within 1.5), and 37 differ by up to 1e24 units (inputs that put NaN, a zero
    amplitude or a 1e-30 motion into the Fortran result)."""
    work, screen, err = run_fast(label, src=EXTREME)
    want = []
    for ln in screen_lines((EXTREME_FORTRAN / label / "screen.txt").read_text())[1:]:  # the first line is the prompt
        if re.match(r"^(At line \d+ of file|Fortran runtime error|Program received signal)", ln):
            break  # a run-time error of the Fortran program has no counterpart
        want.append(ln)
    assert screen_lines(screen) == want
    stats, problems = compare_dir(work, EXTREME_FORTRAN / label)
    check_stats(stats, problems, label, units_max=2.5)  # measured 2 units (hypo_info of m_12)
