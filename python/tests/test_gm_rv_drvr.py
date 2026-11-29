"""End to end: python/examples/gm_rv_drvr.py against the gfortran-built gm_rv_drvr.

The control files in reference/harness/gm_rv_drvr_ctl hold the answers both programs read from standard
input (ENA, M 5 and 6 at 20 km with individual periods; M 6 at 100 km and M 5 at 5 km with log-spaced
periods and the pga/pgv/pgd file; PGx only). build_gm_rv_drvr.sh compiles gm_rv_drvr.for, runs it on each
control file and leaves the files in reference/data/gmrv_fortran/<name>/. Here the Python driver runs the
same control file in a temporary folder and the numbers in the column files and in the summary tables are
compared token by token.

Tolerance: none. The moments come from the float32 integrand and the float32 adaptive integration (spect32.py, integrate.py)
and equal the Fortran values bit for bit, and the printed numbers (at most 7 digits) of every file are the same text as in
Fortran: measured 2026-11-28, no token of any of the 18 files differs. Before the float32 integration the quantities that
depend on the moments needed 5e-4 (psv, psa, sd and the durations), 3e-4, 1e-2 (the summary tables) and 2.5e-3 for columns 9 to 12 of
logsp_m5.col: that file differed (sd 5.704E-01 against 5.714E-01 at T = 0.251 s) because an adaptive step sequence moved when the
integrand differed by a few float32 ulp (see tests/test_rv_trace.py for the first differing variable).
"""

import shutil
import sys
from pathlib import Path

import pytest

from _cmp import compare_text
from _ref import REF, stage_ena_rv_params

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
import gm_rv_drvr  # noqa: E402

CTL = REF.parent / "harness" / "gm_rv_drvr_ctl"
FORTRAN = REF / "gmrv_fortran"


def run_python(name, tmp_path):
    stage_ena_rv_params(tmp_path)  # a file name with several dots, and the pars files it names (as in the Fortran run folder)
    lines = (CTL / f"{name}.ctl").read_text().splitlines()
    if name == "long_names":  # the params file of 93 characters named in the control file
        stage_ena_rv_params(tmp_path, name=lines[1].strip())
    gm_rv_drvr.run_driver(lines, workdir=tmp_path, echo=False)


@pytest.fixture(scope="module")
def python_run(tmp_path_factory):
    """The Python driver runs once per control file for the whole module: name -> folder with its output."""
    done = {}

    def get(name):
        if name not in done:
            folder = tmp_path_factory.mktemp(name)
            run_python(name, folder)
            done[name] = folder
        return done[name]

    return get


STEM = "ena.long_params_file_name." + "n" * 60
CASES = {
    "ind": ["ind.sum", "ind_m5.col", "ind_m6.col"],
    "logsp": ["logsp.sum", "logsp_m6.col", "logsp_m6_pavd.col", "logsp_m5.col", "logsp_m5_pavd.col"],
    "nospec": ["nospec.sum"],
    # default file names built from a params file name with several dots, for rmod in every range of the
    # name format (< 10, < 100, < 1000, < 10000, >= 10000 km; the last is outside the BT tables, so
    # gm_rv returns ynull and the later columns show stale COMMON values)
    "dots": ["ena.v2.test.gmrv.sum", "ena.v2.test.m5.00r005.4_rs.rv.col", "ena.v2.test.m5.00r050.0_rs.rv.col",
             "ena.v2.test.m6.00r300.1_rs.rv.col", "ena.v2.test.m6.00r02000_rs.rv.col",
             "ena.v2.test.m5.00r12000_rs.rv.col"],
    # a params file name of 93 characters: the default column file name has 108 characters (the file names of the first
    # version of this test were absolute paths of about that length, which a relative name now replaces)
    "long_names": [STEM + ".gmrv.sum", STEM + ".m5.00r005.4_rs.rv.col"],
    # the params file name is asked again after a missing file; default names including the pga file
    "retry": ["retry.sum", "ena.v2.test.m6.00r020.8_rs.rv.col", "ena.v2.test.m6.00r020.8_pavd.rv.col"],
}


@pytest.mark.parametrize("name", list(CASES))
def test_gm_rv_drvr_whole_files(name, python_run):
    """Every line of every output file, token by token (date, time and elapsed lines excluded): the same text."""
    out = python_run(name)
    for fname in CASES[name]:
        py, fo = out / fname, FORTRAN / name / fname
        assert py.exists(), f"Python driver did not write {fname}"
        compare_text(py.read_text(), fo.read_text(), fname)  # every token equal as text


def test_col_header_and_names(python_run):
    """Column headings and the stem names agree with Fortran text for text (blank-padded fields included)."""
    py = (python_run("ind") / "ind_m5.col").read_text().splitlines()
    fo = (FORTRAN / "ind" / "ind_m5.col").read_text().splitlines()
    assert py[0].strip() == fo[0].strip()
    assert py[1] == fo[1]
