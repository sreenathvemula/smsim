"""fmrsk_loop_fas_drvr: examples/fmrsk_loop_fas_drvr.py against the gfortran build of the original program.

Control files in reference/harness/loops_ctl/fmrsk_fas cover frequencies and periods, listed and log-spaced (listed
periods are reversed, as in Fortran), M, k0, R and stress listed, log-spaced and from the params file, the
Rjb-to-Rrup cases 0, 1, 2, a frequency of zero, other params files (ofr, ena, Stafford, WNA) and the STOPs
(wrong date, negative frequency, zero period). Python and Fortran differ by at most 1e-6 here, so rtol 1e-5 plus
1.5 units of the last printed digit.
"""

import pytest

from _loopcmp import compare_case, fortran_dir, load_example, run_case

ex = load_example("fmrsk_loop_fas_drvr")
CASES = ["fas_freq_ind", "fas_period_ind", "fas_freq_log", "fas_period_log", "fas_zero", "fas_wna"]
STOPS = ["fas_baddate", "fas_neg_freq", "fas_zero_period"]


@pytest.mark.parametrize("name", CASES)
def test_case(name, tmp_path):
    err = run_case(ex, "fmrsk_fas", name, tmp_path)
    assert err is None, repr(err)
    compare_case("fmrsk_fas", name, tmp_path, lambda f: 1e-5)


@pytest.mark.parametrize("name", STOPS)
def test_stop(name, tmp_path):
    err = run_case(ex, "fmrsk_fas", name, tmp_path)
    assert isinstance(err, ex.StopRun), repr(err)
    screen = (fortran_dir("fmrsk_fas", name) / "screen.txt").read_text()
    for line in str(err).splitlines():
        assert " ".join(line.split()) in " ".join(screen.split())
    compare_case("fmrsk_fas", name, tmp_path, lambda f: 1e-5)
