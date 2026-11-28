"""tmrsk_loop_td_drvr: examples/tmrsk_loop_td_drvr.py against the gfortran build of the original program.

Control files in reference/harness/loops_ctl/tmrsk_td cover the subset and full output, log-spaced and listed
periods and distances, linear and listed magnitudes, k0 and stress from the params file, log-spaced and listed,
the Rjb-to-Rrup cases 0, 1 and 2, other params files (WNA, ofr, the two Stafford models), periods above 10 and 100 s (the SD_sims.out headings), nper = 0 (PGA and PGV only), uniform noise (iran_type 1), a column tag that the
Fortran read cuts after its first character, the output names that equal the params name (".sum" and ".col" are
appended) and the STOPs (wrong date, missing params file, non-positive periods). The params files ena_td5 and
ena_td_unif are ena.params with 5 and 3 simulations (the original has 800, which Python needs about a minute per
point for). Every point re-seeds the generator from the params file, so all points use the same noise.

Tolerances. The simulation is the same operation for operation in single precision (see test_td_stages.py), and
the two differ by at most 1e-6 of a value in these cases, from the 2 ulp difference of Gaussian noise that
rng.py describes. The column file holds four digits for most columns, so 1e-5 plus 1.5 units of the last
printed digit. SD_sims.out has six digits and shows 2e-5 for the 150 s oscillator of td_longper (1e-6 or less
for the other periods). oscillator.py solves the Nigam-Jennings recursion in float64 and Fortran in float32. For
omega dt = 2e-4 the recursion coefficients lie within about 4e-8 of 1, which is below the float32 spacing of 6e-8
near 1, so the float32 run carries rounding error of that size per step into the 1e5-step result. That file
gets rtol 5e-5.
"""

import pytest

from _loopcmp import compare_case, fortran_dir, load_example, run_case

ex = load_example("tmrsk_loop_td_drvr")


def rtol_for_file(fname):
    return 5e-5 if fname == "SD_sims.out" else 1e-5

CASES = ["td_basic", "td_full", "td_nper0", "td_uniform", "td_sumname_is_params", "td_wna", "td_ofr", "td_stafford",
         "td_staffordc", "td_longper"]
STOPS = ["td_baddate", "td_badperlog", "td_perneg", "td_nopars"]


@pytest.mark.parametrize("name", CASES)
def test_case(name, tmp_path):
    err = run_case(ex, "tmrsk_td", name, tmp_path)
    assert err is None, repr(err)
    compare_case("tmrsk_td", name, tmp_path, rtol_for_file)


@pytest.mark.parametrize("name", STOPS)
def test_stop(name, tmp_path):
    err = run_case(ex, "tmrsk_td", name, tmp_path)
    assert isinstance(err, ex.StopRun), repr(err)
    screen = (fortran_dir("tmrsk_td", name) / "screen.txt").read_text()
    for line in str(err).splitlines():
        assert " ".join(line.split()) in " ".join(screen.split()), f"{line!r} not in the Fortran screen output"
    compare_case("tmrsk_td", name, tmp_path, rtol_for_file)
