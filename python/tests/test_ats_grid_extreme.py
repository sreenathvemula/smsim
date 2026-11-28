"""Stage test for the extreme a_ts_drvr cases at dt = 1e-4: the grid of get_npts_for_td_calcs and the source scaling.

Why this stage. For M 10, R 1, dt 1e-4 Fortran has nmotion = 5365087, nstop = 5415088 and te = 536.508728. A port that
keeps fa in float64 (4.386538764e-3, Fortran REAL 4.386539105e-3, one float32 step apart after the rounding of am0,
stress/am0 and the power) gets a source duration two float32 steps different, te one step different, nmotion 5365088
and one more noise sample. That sample moves the whole spectrum shape a little and the series drifts from Fortran by
3e-4 of the peak. With fa, am0 and te equal to the Fortran REAL values, every later stage (noise, window, FFT, target
spectrum, shaped spectrum, series) agreed to 6e-7 of the peak (measured with an instrumented copy of a_ts_drvr that
dumped the stages for the two simulations; the dumps are 200 MB each and were not kept, so this test checks the grid, the
first quantity that differed, and the case itself is in test_extreme_a_ts_drvr.py). With the C-runtime noise, window and spectrum
the stages are equal bit for bit in the cases of test_td_stages.py.

reference/harness/extreme/build_ats_grid.sh writes the Fortran values (ints: nstart, nstop, npw2, ntaper; reals: te,
dursource, durpath, fa, fb, am0, stress) to reference/data/extreme/a_ts_grid/<case>.txt.
"""

import numpy as np
import pytest

from _extreme import DATA, HARNESS
from smsim.params import read_params
from smsim.spectrum import setup_run
from smsim.window import get_npts_for_td_calcs

CASES = {"mag_m1_dt1e-4_r1": -1.0, "mag_0_dt1e-4_r1": 0.0, "mag_9p5_dt1e-4_r1": 9.5, "mag_10_dt1e-4_r1": 10.0}
f32 = np.float32


@pytest.mark.parametrize("case", list(CASES))
def test_grid_and_source_scaling_equal_fortran_real_values(case):
    lines = {ln.split()[0]: ln.split()[1:] for ln in (DATA / "a_ts_grid" / f"{case}.txt").read_text().splitlines()}
    nstart, nstop, npw2, ntaper = (int(v) for v in lines["ints"])
    te, dsrc, dpath, fa, fb, am0, stress = (f32(float(v)) for v in lines["reals"])
    p = read_params(HARNESS / "params" / "x_td_dt_tiny.params", tdflag=True)
    run = setup_run(p, CASES[case], 1.0, rrup=0.0)
    grid = get_npts_for_td_calcs(p, run)
    # first differing quantities before the fix: fa, am0 (float64 instead of REAL), then dursource, te, nstop
    assert f32(run.scale.am0) == am0 and run.scale.am0 == float(am0)
    assert f32(run.scale.stress) == stress
    assert f32(run.scale.fa) == fa and run.scale.fa == float(fa)
    assert f32(run.scale.fb) == fb
    assert f32(grid.dursource) == dsrc
    assert f32(grid.durpath) == dpath
    assert f32(grid.te) == te
    assert (grid.nstart, grid.nstop, grid.npw2, grid.ntaper) == (nstart, nstop, npw2, ntaper)
