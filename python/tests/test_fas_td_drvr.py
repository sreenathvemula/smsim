"""End to end: examples/fas_td_drvr.py (with smsim/fs_td.py, the port of fs_td.for) against the gfortran-built
original fas_td_drvr.for.

reference/harness/build_fas_td_drvr.sh compiles fas_td_drvr.for and runs it on each control file of
reference/harness/fas_td_drvr_ctl (the answers the program reads from standard input, including the name of
the Fourier-spectra file that fs_td asks for) in reference/data/fas_td_drvr_fortran/<name>/, a folder that
holds copies of the params files (ENA with dt 0.01 and 3 simulations; variants with one simulation, numsource
3 and 11; the WNA file). The Python driver runs the same control file in a temporary folder and every output
file is compared with the Fortran one, token by token, apart from the timing lines: the summary (banner,
write_params echo, one block per M and R), the response-spectra columns, the pga/pgv/pgd file, the saved
time series and the Fourier-spectra files (every frequency bin: model, last, E(fas), sqrt(E(fas^2)),
ratio and 10^E(log fas)). The cases cover individual, standard (91) and log-spaced periods, several M and R
per run, default file names, saved time series, no response spectra, one simulation (asqint_std is
uninitialised in Fortran; the port uses 0, which the n1 case confirms), numsource 11, WNA parameters and a
blank params name.

Tolerances. The series differ from Fortran by about 6e-7 of their peak (float32 FFT and the 2 ulp gasdev
difference, see test_td_stages.py). Printed numbers agree within a relative 3e-4 plus 1.5 units of the last
printed digit, except in the Fourier-spectra files, where the spectra of single series have deep minima at
which a 6e-7-of-peak difference is a large relative one, so there a bin may differ by 3e-4 of the file's
largest value of that column. Time series files get 2e-6 of their largest value as an absolute tolerance.
"""

import sys
from pathlib import Path

import pytest

from _drv1cmp import compare_text, output_names, stage
from _ref import REF

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
import fas_td_drvr  # noqa: E402

CTL = REF.parent / "harness" / "fas_td_drvr_ctl"
FORTRAN = REF / "fas_td_drvr_fortran"
CASES = sorted(p.stem for p in CTL.glob("*.ctl"))


def tol_of(n, k, ref_tok, ref_line):
    return 3e-4


def fs_atol(ref):
    """Absolute tolerance per token of a Fourier-spectra file: 3e-4 of the largest value of its column."""
    rows = [ln.split() for ln in ref.splitlines()[3:]]
    colmax = [max(abs(float(r[k])) for r in rows) for k in range(len(rows[0]))]

    def atol(n, k, y, b):
        if n <= 3:
            return 0.0
        if n == 4 and k == 10:
            return 0.75  # E(fa^2)^1/2 / E(fa) of the f = 0 bin: a ratio of round-off sized numbers (~1e-7), anywhere in 1 ... sqrt(nsims)
        return 3e-4 * colmax[k]
    return atol


@pytest.mark.parametrize("name", CASES)
def test_fas_td_drvr(name, tmp_path):
    stage(REF / "drv1_params", FORTRAN / name, tmp_path)
    fas_td_drvr.run_driver((CTL / f"{name}.ctl").read_text().splitlines(), workdir=tmp_path, echo=False)
    want = output_names(FORTRAN / name)
    assert output_names(tmp_path) == want
    for fname in want:
        ref = (FORTRAN / name / fname).read_text()
        atol = 0.0
        if "avd" in fname:
            atol = 2e-6 * max(abs(float(t)) for ln in ref.splitlines()[1:] for t in ln.split()[1:])
        elif "freq(hz)" in ref:
            atol = fs_atol(ref)
        compare_text((tmp_path / fname).read_text(), ref, f"{name}/{fname}", rtol=3e-4, rtol_of=tol_of, atol=atol)

