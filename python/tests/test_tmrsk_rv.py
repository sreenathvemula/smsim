"""tmrsk_loop_rv_drvr: examples/tmrsk_loop_rv_drvr.py against the gfortran build of the original program.

The control files in reference/harness/loops_ctl/tmrsk_rv exercise every loop order (SKTMR, SKTRM, STKMR,
SKMRT, KTMRS), the subset and the full output, log-spaced and individual periods, magnitudes, k0, distances and
stresses, k0 and stress from the params file, the Rjb-to-Rrup cases 0, 1 and 2 (both CY14 mechanisms), the special
periods -1 (PGV), 0 (PGA), -2 and -3, other params files (WNA with and without finite-fault factor, two Stafford
models with stress model 3 and Q with fr1 < 0, ofr, ena with a different k0) and the places where Fortran STOPs
(wrong date, missing params file, bad loop order, bad period). build_tmrsk_rv.sh compiles the original source
and writes reference/data/loops/tmrsk_rv/<case>/. Here every output file of a case is compared token by token.

Tolerances: one unit of the last printed digit (_loopcmp.PRINT_ULPS), no relative tolerance. The response values psa, psv, sd
and gmim come from adaptive integrals (odeint) and equal the Fortran values because the integrand and the integration are
float32 in the Fortran order (spect32.py, integrate.py). Of the several thousand numbers of the 15 cases, 42 differ from Fortran,
all by one unit of the last printed digit (measured 2026-11-28). Before, the response values differed by up to 5e-4 and the
quantities built on the moments (deltay and what depends on it) by up to 3e-3, and the Wood-Anderson and WWSSN-SP cases
(periods -2 and -3) by 6e-5 in the moments.
"""

import pytest

from _loopcmp import compare_case, fortran_dir, load_example, run_case, rv_col_rtol as col_rtol

ex = load_example("tmrsk_loop_rv_drvr")

CASES = ["sktmr_less", "perosc_all", "perosc_all_full", "sktrm_full", "stkmr_params_stress", "skmrt_rs", "ktmrs",
         "wna_params", "wna_xfff", "stafford_optimal", "stafford_convenience", "ena_k006", "ofr",
         "sumname_is_params", "colname_is_params"]
STOPS = ["badorder", "badperosc", "baddate", "noparams"]

def rtol_for_file(fname):
    return (0.0, col_rtol) if fname.endswith(".col") else 0.0


@pytest.mark.parametrize("name", CASES)
def test_case(name, tmp_path):
    err = run_case(ex, "tmrsk_rv", name, tmp_path)
    assert err is None, repr(err)
    compare_case("tmrsk_rv", name, tmp_path, rtol_for_file)


@pytest.mark.parametrize("name", STOPS)
def test_stop(name, tmp_path):
    """Where Fortran STOPs, Python raises StopRun with the same message, and the files hold the same text."""
    err = run_case(ex, "tmrsk_rv", name, tmp_path)
    assert isinstance(err, ex.StopRun), repr(err)
    screen = (fortran_dir("tmrsk_rv", name) / "screen.txt").read_text()
    for line in str(err).splitlines():
        assert " ".join(line.split()) in " ".join(screen.split()), f"{line!r} not in the Fortran screen output"
    compare_case("tmrsk_rv", name, tmp_path, rtol_for_file)
