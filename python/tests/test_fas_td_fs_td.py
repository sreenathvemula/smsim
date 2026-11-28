"""fs_td (smsim.fs_td.fs_td, port of fs_td.for) against the Fortran driver reference/harness/test_fas_td_fs_td.for.

The driver calls fs_td as fas_td_drvr does for three params files (ENA with 3 simulations, one simulation,
numsource 11), three response periods and nacc_save = 2 (1 for the one-simulation case), and writes the
scalar results, the response spectra and their standard deviations, the first 12 samples and the sums of the
saved acc, vel and dis to ../data/fas_td_fs_td.txt, and the Fourier-spectra files to ../data/fas_td_fs_td_<k>.col.

Tolerances. The series (Gaussian noise, window, target spectrum, FFT) equal the Fortran series bit for bit (test_td_stages.py), and the
FFT of fork (test_fas_td_fork.py) too. The scalars, response spectra and their standard deviations differ from the reference only by
its 10 printed digits (relative 1e-9; measured maximum 3.2e-10). The first 12 saved samples are equal as float32. The sums of acc, vel and dis
are formed as the Fortran SUM does, in float32 in sequence, and differ by 1.1e-10 of the sum of the absolute values at most. The Fourier-spectra
files (names given through the console, as the Fortran driver reads them from standard input) agree line for line, every bin of E(fas),
sqrt(E(fas^2)), the geometric mean, the model spectrum and the last spectrum, to one unit of the last printed digit (measured maximum 1.0;
5 to 7 numbers per file of several thousand differ by that). Before, the series differed by 6e-7 of their peak, which set the scalar
tolerances to 1e-5 (means), 3e-5 (PGD), 1e-4 (standard deviations), the sums to 6e-4 (3e-4 before 2026-11-28) of the sum of the absolute values,
and the Fourier-spectra files to 3e-4 of the largest value of each column plus 0.75 for the ratio column of the f = 0 bin, which is a ratio of
round-off-sized numbers (in ena_n1 the DC bin is 5.4e-7 in Fortran; with the exact series Python has the same value).
"""

import numpy as np
import pytest

from _drv1cmp import compare_text
from _ref import REF
from smsim.fortran_io import Console
from smsim.fs_td import fs_td
from smsim.params import read_params
from smsim.spectrum import setup_run
from smsim.window import get_npts_for_td_calcs

FILES = ["ena.params", "ena_n1.params", "ena_src11.params"]
AMAGS, RS = [5.0, 6.0, 5.5], [20.0, 50.0, 8.0]


def read_reference():
    cases, cur = [], None
    for ln in (REF / "fas_td_fs_td.txt").read_text().splitlines():
        parts = ln.split()
        if parts[0] == "case":
            cur = {}
            cases.append(cur)
        else:
            cur[parts[0]] = np.array([float(v) for v in parts[1:]])
    return cases


CASES = read_reference()


@pytest.mark.parametrize("k", [0, 1, 2])
def test_fs_td(k, tmp_path):
    want = CASES[k]
    p = read_params(REF / "drv1_params" / FILES[k], tdflag=True)
    run = setup_run(p, AMAGS[k], RS[k], rrup=0.0)
    grid = get_npts_for_td_calcs(p, run)
    assert grid.npw2 == int(want["npw2"][0])
    nacc = 1 if k == 1 else 2
    res = fs_td(p, run, grid, [0.1, 0.5, 2.0], 0.05, True, nacc, p.nsims, FILES[k],
                Console([f"fas_td_fs_td_{k + 1}.col"], echo=False), tmp_path)
    got = [res.pgasim, res.pgasim_std, res.pgvsim, res.pgvsim_std, res.pgdsim, res.pgdsim_std, res.arias,
           res.arias_std]
    PRINT = 1e-9  # the reference holds 10 digits: rounding alone gives up to 5e-10
    np.testing.assert_allclose(got, want["scalars"], rtol=PRINT, atol=0)  # measured 3.2e-10 at most
    np.testing.assert_allclose(res.psvsim, want["psvsim"], rtol=PRINT, atol=0)
    np.testing.assert_allclose(res.psvsim_std, want["psvsim_std"], rtol=PRINT, atol=0)
    np.testing.assert_array_equal(res.acc_save[:12].astype(np.float32), want["acc_save"].astype(np.float32))
    for arr, w in ((res.acc_save, want["sums"][0]), (res.vel_save, want["sums"][1]), (res.dis_save, want["sums"][2])):
        # SUM of a REAL array in Fortran accumulates in float32 in sequence. Measured |difference| / sum|x|: 4.7e-19, 8.0e-13, 1.1e-10 (case 0),
        # 2e-20, 1.2e-14, 4.8e-12 (case 1), 7.7e-19, 2.9e-14, 7.5e-12 (case 2).
        s32 = float(np.cumsum(arr.astype(np.float32), dtype=np.float32)[-1])
        np.testing.assert_allclose(s32, w, rtol=0, atol=2e-10 * np.abs(arr).sum(dtype=np.float64))
    # the Fourier-spectra file, named by the answer read from the console
    name = res.f_fas_td
    assert name == f"fas_td_fs_td_{k + 1}.col"
    ref = (REF / f"fas_td_fs_td_{k + 1}.col").read_text()
    # the second line of the file holds the params file name, which differs by its folder
    got_text = (tmp_path / name).read_text().replace("Parameter file: " + FILES[k],
                                                      "Parameter file: ../data/drv1_params/" + FILES[k])
    compare_text(got_text, ref, f"fs_td_{k}.col", rtol=0.0, print_ulps=1.001)
