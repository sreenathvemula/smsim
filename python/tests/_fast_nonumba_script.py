"""Run by test_fast_numba_fallback.py in a subprocess in which `import numba` fails. Writes its results to the npz file argv[1].

    python _fast_nonumba_script.py out.npz <python folder> <params file> <run_ena folder>
"""

import os
import sys
import warnings

sys.modules["numba"] = None  # makes `import numba` raise ImportError, as in an environment without numba

out, pydir, params, run_ena = sys.argv[1:5]
sys.path[:0] = [pydir, os.path.join(pydir, "examples")]

import numpy as np  # noqa: E402

with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    import smsim.fast.rng as frng  # noqa: E402

assert not frng.HAVE_NUMBA
msgs = [str(w.message) for w in caught if issubclass(w.category, RuntimeWarning)]
assert any("numba is not installed" in m for m in msgs), msgs

from smsim.fast import (GaussStream, acc_ts_batch, fs_td_fast, get_npts_for_td_calcs, gm_td_fast, new_stream,  # noqa: E402
                        peak_rd, read_params, setup_run)
from smsim.rng import Rng, iseed_from_seed  # noqa: E402

res = {}
# random numbers: the Fortran sequence
n = 3001
res["gasdev"] = GaussStream(iseed_from_seed(123.0), exact_crt_log=True).gasdev(n)
assert np.array_equal(res["gasdev"], Rng(iseed_from_seed(123.0)).gasdev_array(n))
res["uniform"] = GaussStream(iseed_from_seed(5.0)).uniform(500)

# oscillator response
acc = np.random.default_rng(3).standard_normal((2, 1500)) * 100
res["peak_rd"] = peak_rd(acc, 0.005, 2 * np.pi / np.array([0.02, 0.1, 0.5, 2.0]), 0.05)

# time-domain simulation (1024 samples) and its measures
p = read_params(params, tdflag=True)
run = setup_run(p, 5.5, 20.0, rrup=0.0)
grid = get_npts_for_td_calcs(p, run)
res["acc"] = acc_ts_batch(p, run, grid, new_stream(p), 2)
g = gm_td_fast(p, run, grid, new_stream(p), per=[0.1, 0.5, 1.0], damp=0.05, psvcalc=True, nacc_save=1, nsims=3)
res["psv4"] = g.psv4
res["pgasim"] = np.array([g.pgasim, g.pgvsim, g.pgdsim])
freq, last, avg, sqavg, logavg = fs_td_fast(p, run, grid, new_stream(p), 3)
res["fas_avg"] = avg
np.savez(out, **res)
print("ok", frng.HAVE_NUMBA)
