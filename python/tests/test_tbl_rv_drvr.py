"""End to end: examples/tbl_rv_drvr.py against the gfortran-built original tbl_rv_drvr.for.

reference/harness/build_tbl_rv_drvr.sh compiles tbl_rv_drvr.for and runs it on each control file of
reference/harness/tbl_rv_drvr_ctl in reference/data/tbl_rv_drvr_fortran/<name>/ (copy of the params files, the
control file as tbl_rv_drvr.ctl, an empty line on standard input = default control file name). The Python
driver runs the same files in a temporary folder and every output file (summary with the write_params echo,
one table per period) is compared token by token, apart from the timing lines. Cases: pga, pgv and PSA in g
for three magnitudes; Sd and pga in cgs with V1 = 0; PSV; PSA in cgs with the two-corner source; an illegal
i_type_rs (log10 of zero prints -Inf); a control file with the wrong date.

Fortran rmod_calc is called with the amag of the previous call (stale), which the port reproduces; the
ENA finite-fault factor depends on M, so the tables test it (f_ff and rmod columns, and the amplitudes).
Tolerance: none. Every token of every output file is the same text as in Fortran (measured 2026-11-28 on all cases). The
moments of the random-vibration integral come from an adaptive Runge-Kutta run whose steps depend on the last bits of the
spectrum, and the port evaluates the spectrum and the integration in float32 in the Fortran order (spect32.py, integrate.py),
so the moments, and gmsim, are equal. Before that the amplitude columns needed 1e-3 (the tables showed up to 6e-4 at one
period and distance) and everything else 1.5 units of the last printed digit plus 1e-5 relative.
"""

import shutil
import sys
from pathlib import Path

import pytest

from _cmp import compare_text
from _drv1cmp import SKIP, output_names, stage
from _ref import REF

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
import tbl_rv_drvr  # noqa: E402

CTL = REF.parent / "harness" / "tbl_rv_drvr_ctl"
FORTRAN = REF / "tbl_rv_drvr_fortran"
CASES = sorted(p.stem for p in CTL.glob("*.ctl"))


@pytest.mark.parametrize("name", CASES)
def test_tbl_rv_drvr(name, tmp_path):
    stage(REF / "drv1_params", FORTRAN / name, tmp_path)
    shutil.copy(CTL / f"{name}.ctl", tmp_path / "tbl_rv_drvr.ctl")
    stdin = CTL / f"{name}.stdin"
    lines = stdin.read_text().splitlines() if stdin.exists() else [""]
    tbl_rv_drvr.run_driver(lines, workdir=tmp_path, echo=False)
    want = output_names(FORTRAN / name)
    want = [w for w in want if w not in ("tbl_rv_drvr.ctl", "stdin.txt")]
    got = [g for g in output_names(tmp_path) if g != "tbl_rv_drvr.ctl"]
    assert got == want
    for fname in want:
        compare_text((tmp_path / fname).read_text(), (FORTRAN / name / fname).read_text(), f"{name}/{fname}", skip=SKIP)
