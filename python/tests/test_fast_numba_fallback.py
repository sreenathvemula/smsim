"""smsim.fast without numba.

numba compiles the loops of smsim.fast (the ran1 and gasdev sequence, the Nigam-Jennings recurrence of the oscillators, a float32
sum). If numba cannot be imported, smsim.fast still imports and runs the same code as Python loops, and warns once at import
(a RuntimeWarning that names the cost: 20 to 100 times slower for those parts). This test runs a subprocess in which
`import numba` raises ImportError (sys.modules["numba"] = None), computes the random numbers, the oscillator peaks, simulated
series, ground-motion measures and Fourier spectra, and compares them with the results of the compiled code in this process.

Measured on 2026-11-29: the Gaussian and uniform numbers are identical to the last bit, the series, peak motions and Fourier
spectra agree to 1e-9, and the oscillator peaks to 1.5e-7 (the fallback calls smsim.oscillator.rdrvaa, which rounds its result to
float32, where the compiled code keeps float64).
"""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from _ref import REF
from smsim.fast import GaussStream, acc_ts_batch, fs_td_fast, get_npts_for_td_calcs, gm_td_fast, new_stream, peak_rd, read_params, setup_run
from smsim.rng import iseed_from_seed

PY = Path(__file__).resolve().parents[1]
PARAMS = REF / "variants" / "gan_ena.params"


def test_fallback_without_numba(tmp_path):
    from _ref import RUN_ENA

    out = tmp_path / "nonumba.npz"
    proc = subprocess.run([sys.executable, str(Path(__file__).parent / "_fast_nonumba_script.py"), str(out), str(PY), str(PARAMS),
                           str(RUN_ENA)], capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert proc.stdout.strip().endswith("ok False")
    got = np.load(out)

    n = 3001
    np.testing.assert_array_equal(got["gasdev"], GaussStream(iseed_from_seed(123.0), exact_crt_log=True).gasdev(n))
    np.testing.assert_array_equal(got["uniform"], GaussStream(iseed_from_seed(5.0)).uniform(500))
    acc = np.random.default_rng(3).standard_normal((2, 1500)) * 100
    np.testing.assert_allclose(got["peak_rd"], peak_rd(acc, 0.005, 2 * np.pi / np.array([0.02, 0.1, 0.5, 2.0]), 0.05), rtol=1e-6)  # the fallback calls smsim.oscillator.rdrvaa, which rounds its result to float32 (measured 1.5e-7)
    p = read_params(PARAMS, tdflag=True)
    run = setup_run(p, 5.5, 20.0, rrup=0.0)
    grid = get_npts_for_td_calcs(p, run)
    ref = acc_ts_batch(p, run, grid, new_stream(p), 2)
    np.testing.assert_allclose(got["acc"], ref, rtol=1e-9, atol=1e-12 * np.abs(ref).max())
    g = gm_td_fast(p, run, grid, new_stream(p), per=[0.1, 0.5, 1.0], damp=0.05, psvcalc=True, nacc_save=1, nsims=3)
    np.testing.assert_allclose(got["psv4"], g.psv4, rtol=1e-6)  # same float32 rounding of the oscillator peaks
    np.testing.assert_allclose(got["pgasim"], [g.pgasim, g.pgvsim, g.pgdsim], rtol=1e-9)
    _, _, avg, _, _ = fs_td_fast(p, run, grid, new_stream(p), 3)
    np.testing.assert_allclose(got["fas_avg"], avg, rtol=1e-9)

