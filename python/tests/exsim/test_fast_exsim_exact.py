"""exsim.fast against the bit-exact Python port (exsim), and unit tests of the fast building blocks.

The exact port equals gfortran bit for bit (test_exsim_dmb_*.py), so these tests are a second route to the same
reference and they reach pieces that the Fortran dumps do not cover (a single noise draw, a window, a spectrum row).
Measured maxima are in the comments.
"""

import contextlib
import io
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pytest

from _fastcmp import DATA, VARIANTS, compare_files, run_fast, tokens

# options of the program covered by the subset: dynamic corner frequency, scale factors 1 and 3, both windows, the analytical
# pulse, fixed and random hypocentre, random slip, site coordinate types, geometric and arithmetic averages
SUBSET = ["base", "papa_on", "scale_1", "scale_3", "wind_box", "dyn_off", "hypo_fixed", "slip_random", "sites_flag3_move",
          "lowfreq_avg2", "kappa_and_fmax", "psa_sims_3"]


@pytest.mark.parametrize("label", SUBSET)
def test_files_against_exact_python(label):
    from _exrun import python_run
    work_exact, _screen, err = python_run(label)
    assert err is None
    work, _s, err = run_fast(label)
    assert err is None
    problems, units, peak = [], 0.0, 0.0
    for f in sorted(Path(work_exact).glob("run_*.out")):
        series = "_acc_" in f.name or "_husid_" in f.name
        r = compare_files((work / f.name).read_text(), f.read_text(), f.name, series=series)
        problems += r["problems"]
        units, peak = max(units, r["units"]), max(peak, r["peak"])
    assert not problems, problems[:3]
    assert units <= 1.5 and peak <= 1.0e-4, (label, units, peak)  # measured 1 unit and 8e-5 of the peak


# ---------------------------------------------------------------------------------------------------- generator

def test_generator_equals_exact_generator():
    """Same uniform numbers and accept/reject sequence as smsim.rng; deviates within 2.5e-7 relative (the log is float64 rounded)."""
    from smsim.rng import Rng
    from exsim.fast.rng import FastRng
    for seed in (-309, -1, -2147483648):
        r, f = Rng(seed), FastRng(seed)
        counts = [7, 5, 6, 1, 0, 9] * 1000  # odd counts leave the second deviate of a pair for the next subfault
        noise, u = f.draw(counts, 1)
        pos, worst = 0, 0.0
        for k, c in enumerate(counts):
            g = r.gasdev_array(c)
            if c:
                worst = max(worst, float(np.max(np.abs(g - noise[pos:pos + c]) / np.maximum(np.abs(g), 1e-30))))
            pos += c
            assert r.ran1() == u[0, k]
        assert worst <= 2.5e-7  # measured 1.3e-7 (the float64 logarithm is one ulp off in 0.1 percent of the pairs)
        assert (r.idum, r.iy) == (f.idum, int(f.sc[1]))


def test_generator_continues_a_state():
    from smsim.rng import Rng
    from exsim.fast.rng import FastRng
    r = Rng(-77)
    for _ in range(11):
        r.gasdev()  # leaves a pending second deviate
    f = FastRng.from_rng(r)
    g = r.gasdev_array(9)
    assert np.allclose(g, f.gasdev(9), rtol=2e-7, atol=0)
    assert r.ran1() == f.ran1()


# ---------------------------------------------------------------------------------------------------- pieces

def test_windows_against_exact():
    from exsim.fast.engine import _window_box, _window_exp
    from exsim.timeseries import window, wind2
    for nstop, ntaper in ((1000, 50), (777, 0), (500, 200), (64, 3)):
        i = np.arange(1, nstop + 1)
        assert np.abs(_window_box(nstop, ntaper) - window(i, 1, nstop, ntaper)).max() < 2e-7
        if ntaper:
            assert np.abs(_window_exp(nstop, ntaper, 7.3) - wind2(i, 1, nstop, ntaper, 7.3, 0.2, 0.2)).max() < 5e-7


def test_response_numba_and_scipy_agree_with_exact():
    from exsim.fast import response as resp
    from smsim.oscillator import rdrvaa
    rng = np.random.default_rng(1)
    acc = rng.standard_normal(20000) * np.hanning(20000)
    om = 2 * np.pi * np.array([0.1, 1.0, 5.0, 33.0])
    ref = np.array([rdrvaa(acc, w, 0.05, 0.002)[0] for w in om])
    a = resp.peak_displacement(acc, om, 0.05, 0.002, use_numba=True)
    b = resp.peak_displacement(acc, om, 0.05, 0.002, use_numba=False)
    assert np.allclose(b, ref, rtol=2e-6, atol=0)  # float32 rounding of the peak in rdrvaa is 6e-8
    assert np.allclose(a, b, rtol=1e-9, atol=0)


def test_writers_equal_exact_writers(tmp_path):
    from exsim import output as out
    from exsim.fast import _writers
    rng = np.random.default_rng(2)
    x = (rng.standard_normal(5000) * 10.0 ** rng.integers(-8, 3, 5000)).astype(np.float32)
    x[::997] = 0.0
    args = (3, 2, np.float32(7.28), np.float32(2.12), "stem_parameters.out", np.float32(0.002))
    for fn_exact, fn_fast, extra in ((out.writeacc, _writers.writeacc, (np.float32(9.5),)),
                                     (out.writehus, _writers.writehus, (np.float32(3.3e2), np.float32(4.96)))):
        a, b = io.StringIO(), io.StringIO()
        fn_exact(a, x, 5000, *extra, *args)
        fn_fast(b, x, 5000, *extra, *args)
        assert a.getvalue() == b.getvalue()
    x[10] = np.nan
    a, b = io.StringIO(), io.StringIO()
    out.writeacc(a, x, 5000, np.float32(9.5), *args)
    _writers.writeacc(b, x, 5000, np.float32(9.5), *args)
    assert a.getvalue() == b.getvalue()


def test_subfault_series_against_exact_stages():
    """The subfault series of the first simulation of 'base' from the exact port (float32) and the fast path (float64)."""
    from _exrun import run_python
    st_exact, st_fast = [], []
    run_python("base", stages=st_exact)
    run_fast("base", stages=st_fast)
    ew = [t[1] for t in st_exact if t[0] == "wave"]
    fw = [t[1] for t in st_fast if t[0] == "wave"]
    assert len(ew) == len(fw) == 64
    worst = max(np.abs(a - b).max() / np.abs(a).max() for a, b in zip(ew, fw))
    assert worst < 2e-6  # measured 8e-7 of the series peak
    ei = [t[1:] for t in st_exact if t[0] == "ints"]
    fi = [t[1:] for t in st_fast if t[0] == "ints"]
    assert ei == fi  # nsubsource, iFFTsub, ishift, nhigh of every subfault and simulation


def test_threads_and_chunking_do_not_change_the_result():
    w1, _s, e1 = run_fast("base", threads=1)
    w2, _s, e2 = run_fast("base", threads=3, max_bytes=2 * 2 ** 20)  # small chunks: one simulation at a time
    assert e1 is None and e2 is None
    for f in sorted(Path(w1).glob("run_*.out")):
        r = compare_files((w2 / f.name).read_text(), f.read_text(), f.name, series="_acc_" in f.name or "_husid_" in f.name)
        assert not r["problems"]
        assert r["units"] <= 1.0 and r["peak"] <= 1e-5, (f.name, r)  # threads change only the rounding of the sums


def test_without_numba_for_the_response():
    w1, _s, _e = run_fast("base")
    w2, _s, e2 = run_fast("base", use_numba=False)
    assert e2 is None
    for f in sorted(Path(w1).glob("run_*psa_fs*.out")):
        r = compare_files((w2 / f.name).read_text(), f.read_text(), f.name)
        assert not r["problems"] and r["units"] <= 1.0


def test_without_numba_installed():
    """numba hidden: the pure Python generator and the scipy response spectra give the Fortran files (variant base)."""
    import subprocess
    import sys
    code = (
        "import sys; sys.modules['numba'] = None\n"
        f"sys.path[:0] = {[str(Path(__file__).resolve().parents[2]), str(Path(__file__).resolve().parent)]!r}\n"
        "from _fastcmp import *\n"
        "from exsim.fast import rng, response\n"
        "assert not rng.HAVE_NUMBA and not response.HAVE_NUMBA\n"
        "work, screen, err = run_fast('base')\n"
        "assert err is None, err\n"
        "stats, problems = compare_dir(work, DATA / 'run_fortran' / 'base')\n"
        "assert not problems, problems\n"
        "assert all(s['units'] <= 1.5 and s['peak'] <= 1e-4 for s in stats.values()), stats\n"
    )
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=300)
    assert r.returncode == 0, r.stderr[-2000:]
