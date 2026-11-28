"""tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params against the gfortran build.

Control files in reference/harness/loops_ctl/sea22 cover the five loop orders, the subset and full output,
log-spaced and listed periods, magnitudes, k0 and distances, the special periods -1, 0, -2 and -3 (the lines for
perosc < 0 have no isample column in this program), stress from the params file (Stafford models, stress model 3,
so the stressc that the program prints is the one the previous call stored), the Rjb-to-Rrup cases, and the STOPs
(bad loop order, missing sample file). The sample file Sea_Q0_na_nb_ng_samples.csv has four samples. The Q
parameters of each sample replace those of the params file (fr1 = -1). Tolerances as in test_tmrsk_rv.py.
"""

import pytest

from _loopcmp import compare_case, fortran_dir, load_example, run_case, sea_col_rtol

ex = load_example("tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params")

CASES = ["sea_stkmr", "sea_sktmr_full", "sea_sktrm", "sea_skmrt", "sea_ktmrs", "sea_logperiods"]
STOPS = ["sea_badorder", "sea_nosamples"]


def rtol_for_file(fname):
    return (0.0, sea_col_rtol) if fname.endswith(".col") else 0.0


@pytest.mark.parametrize("name", CASES)
def test_case(name, tmp_path):
    err = run_case(ex, "sea22", name, tmp_path)
    assert err is None, repr(err)
    compare_case("sea22", name, tmp_path, rtol_for_file)


@pytest.mark.parametrize("name", STOPS)
def test_stop(name, tmp_path):
    err = run_case(ex, "sea22", name, tmp_path)
    assert isinstance(err, ex.StopRun), repr(err)
    screen = (fortran_dir("sea22", name) / "screen.txt").read_text()
    for line in str(err).splitlines():
        assert " ".join(line.split()) in " ".join(screen.split()), f"{line!r} not in the Fortran screen output"
    compare_case("sea22", name, tmp_path, rtol_for_file)
