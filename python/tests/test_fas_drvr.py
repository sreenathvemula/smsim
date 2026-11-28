"""End to end: examples/fas_drvr.py against the gfortran-built original FAS_DRVR.FOR.

reference/harness/build_fas_drvr.sh compiles FAS_DRVR.FOR and runs it on each control file of
reference/harness/fas_drvr_ctl (the answers the program reads from standard input) in
reference/data/fas_drvr_fortran/<name>/. Here the Python driver runs the same control file in a temporary
folder that holds the same params files, and every output file is compared with the Fortran one, token by
token (summary file with the write_params echo included, column files with their headings), apart from
the timing lines. The cases cover individual and log-spaced frequencies and periods, several M and R in
one run (re-prompt loop), numsource 3 and 11 (the two forms of the source line), default file names, a
single period, a WNA params file, and the two early exits (frequency zero, nper above 4).

Tolerance: Python computes the spectra in float64 and Fortran in float32, so printed numbers may differ
by 1.5 units of the last digit plus a relative 1e-5 (the level at which test_spect.py compares spect_amp).
"""

import sys
from pathlib import Path

import pytest

from _drv1cmp import compare_text, output_names, stage
from _ref import REF

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
import fas_drvr  # noqa: E402

CTL = REF.parent / "harness" / "fas_drvr_ctl"
FORTRAN = REF / "fas_drvr_fortran"
CASES = sorted(p.stem for p in CTL.glob("*.ctl"))


@pytest.mark.parametrize("name", CASES)
def test_fas_drvr(name, tmp_path):
    stage(REF / "drv1_params", FORTRAN / name, tmp_path)
    fas_drvr.run_driver((CTL / f"{name}.ctl").read_text().splitlines(), workdir=tmp_path, echo=False)
    want = output_names(FORTRAN / name)
    assert output_names(tmp_path) == want
    for fname in want:
        compare_text((tmp_path / fname).read_text(), (FORTRAN / name / fname).read_text(), f"{name}/{fname}")
