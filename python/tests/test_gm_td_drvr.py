"""End to end: examples/gm_td_drvr.py against the gfortran-built original gm_td_drvr.for.

reference/harness/build_gm_td_drvr.sh compiles gm_td_drvr.for and runs it on each control file of
reference/harness/gm_td_drvr_ctl (the answers the program reads from standard input) in
reference/data/gm_td_drvr_fortran/<name>/, a folder that holds copies of the params files (ENA with dt 0.01
and 3 simulations; variants with one simulation, numsource 3 and 11; the WNA file). The Python driver runs
the same control file in a temporary folder and every output file is compared with the Fortran one, token by
token, apart from the timing lines: the summary (banner, write_params echo, one block per M and R), the
response-spectra columns, the pga/pgv/pgd file, the saved time series and SD_sims.out. The cases cover
individual, standard (91) and log-spaced periods, several M and R per run, default file names, saved
time series, no response spectra (numsource 3), one simulation, numsource 11, WNA parameters and a blank
params name (quits). SD_sims.out is also checked on its own for the repeated-omega column quirk.

Tolerances. The series differ from Fortran by about 6e-7 of their peak (float32 FFT and the 2 ulp gasdev
difference, see test_td_stages.py). Every printed number, standard errors and geometric-mean factors included,
agrees within a relative 3e-4 plus 1.5 units of the last printed digit. The saved time series cross zero, so
there 2e-6 of the file's largest value is added as an absolute tolerance.
"""

import sys
from pathlib import Path

import pytest

from _drv1cmp import compare_text, output_names, stage
from _ref import REF

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples"))
import gm_td_drvr  # noqa: E402

CTL = REF.parent / "harness" / "gm_td_drvr_ctl"
FORTRAN = REF / "gm_td_drvr_fortran"
CASES = sorted(p.stem for p in CTL.glob("*.ctl"))


def tol_of(n, k, ref_tok, ref_line):
    return 3e-4


@pytest.mark.parametrize("name", CASES)
def test_gm_td_drvr(name, tmp_path):
    stage(REF / "drv1_params", FORTRAN / name, tmp_path)
    gm_td_drvr.run_driver((CTL / f"{name}.ctl").read_text().splitlines(), workdir=tmp_path, echo=False)
    want = output_names(FORTRAN / name)
    assert output_names(tmp_path) == want
    for fname in want:
        ref = (FORTRAN / name / fname).read_text()
        peak = 0.0
        if "avd" in fname:
            peak = max(abs(float(t)) for ln in ref.splitlines()[1:] for t in ln.split()[1:])
        compare_text((tmp_path / fname).read_text(), ref, f"{name}/{fname}", rtol=3e-4, rtol_of=tol_of,
                     atol=2e-6 * peak)


def test_gm_td_keeps_psv_of_every_simulation(tmp_path):
    """gm_td returns psv4 (one row per simulation) and the averages are those of psv4. SD_sims.out is written
    only when a path is given (the file is compared with Fortran in test_td_stages.py and test_tmrsk_td.py)."""
    import numpy as np
    from smsim.params import read_params
    from smsim.rng import Rng, iseed_from_seed
    from smsim.spectrum import setup_run
    from smsim.timedomain import gm_td
    from smsim.window import get_npts_for_td_calcs

    p = read_params(REF / "drv1_params" / "ena.params", tdflag=True)
    run = setup_run(p, 5.0, 20.0, rrup=0.0)
    grid = get_npts_for_td_calcs(p, run)
    per = [0.1, 0.5, 2.0]
    a = gm_td(p, run, grid, Rng(iseed_from_seed(p.seed)), per, 0.05, True, 2)
    out = tmp_path / "SD_sims.out"
    b = gm_td(p, run, grid, Rng(iseed_from_seed(p.seed)), per, 0.05, True, 2, sd_sims=out)
    assert a.psv4.shape == (p.nsims, 3)
    for name in a.__dataclass_fields__:
        np.testing.assert_array_equal(getattr(a, name), getattr(b, name), err_msg=name)
    np.testing.assert_allclose(a.psvsim, a.psv4.mean(axis=0, dtype=np.float64), rtol=1e-6)
    assert out.read_text().startswith(" isim    SD__0.100    SD__0.500    SD__2.000")
