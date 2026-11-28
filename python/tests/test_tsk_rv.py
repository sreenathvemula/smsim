"""TSKfromLoop.MRfromFile.rv_drvr: examples/TSKfromLoop_MRfromFile_rv_drvr.py against the gfortran build.

Control files in reference/harness/loops_ctl/tsk cover the six loop orders (KST, KTS, SKT, STK, TKS, TSK), the
special periods -1, 0, -2, -3, log-spaced periods with and without PGV and PGA, k0 and stress from the params
file, from log-spaced and from listed values, the Rjb-to-Rrup cases 0, 1 and 2, the subset and full output, and
the STOPs (wrong date, bad loop order) and the runtime error of a missing M and R file. The M and R file is
MandRexampleFile.txt (two pairs). Tolerances are those of test_tmrsk_rv.py (see _loopcmp.py).
"""

import pytest

from _loopcmp import compare_case, fortran_dir, load_example, rv_col_rtol, run_case

ex = load_example("TSKfromLoop_MRfromFile_rv_drvr")

CASES = ["tsk_kst", "tsk_kts", "tsk_skt", "tsk_stk", "tsk_tks", "tsk_tsk", "tsk_perosc", "tsk_log_params",
         "tsk_log_stress"]
STOPS = ["tsk_baddate", "tsk_badorder"]


def rtol_for_file(fname):
    return (0.0, rv_col_rtol) if fname.endswith(".col") else 0.0


@pytest.mark.parametrize("name", CASES)
def test_case(name, tmp_path):
    err = run_case(ex, "tsk", name, tmp_path)
    assert err is None, repr(err)
    compare_case("tsk", name, tmp_path, rtol_for_file)


@pytest.mark.parametrize("name", STOPS)
def test_stop(name, tmp_path):
    err = run_case(ex, "tsk", name, tmp_path)
    assert isinstance(err, ex.StopRun), repr(err)
    screen = (fortran_dir("tsk", name) / "screen.txt").read_text()
    for line in str(err).splitlines():
        assert " ".join(line.split()) in " ".join(screen.split()), f"{line!r} not in the Fortran screen output"
    compare_case("tsk", name, tmp_path, rtol_for_file)


def test_missing_mr_file(tmp_path):
    """gfortran creates the empty file (open status unknown) and fails reading its header line (exit status 2)."""
    err = run_case(ex, "tsk", "tsk_nomrfile", tmp_path)
    assert isinstance(err, EOFError), repr(err)
    screen = (fortran_dir("tsk", "tsk_nomrfile") / "screen.txt").read_text()
    assert "End of file" in screen
    compare_case("tsk", "tsk_nomrfile", tmp_path, rtol_for_file)
