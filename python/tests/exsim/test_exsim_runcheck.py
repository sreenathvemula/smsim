"""Boore's sample run (05_boore_software/exsim_dmb/run_check: 207 subfaults, 65536-sample series, 100 frequencies,
2 sites, 2 hypocentres, 5 simulations) run through examples/exsim_dmb.py. It takes about 2.5 minutes.

(a) Against the gfortran build of the original (reference/data/exsim/run_check_gfortran, written by the same build as the
    variants): whole files token by token with no tolerance (every token equal, measured largest difference 0).
(b) Against Boore's own output files. They were written by a different compiler, whose float32 results differ in the last
    digits and in list-directed spacing, and whose rounding changes some sample shifts, so that averages over simulations
    differ in the third digit. The comparison is therefore numeric: integer tokens equal, real tokens within a relative 1.3e-2
    (measured largest 1.24e-2, in a PSA average; was 2.5e-2), and series samples within 5e-5 of the series peak (measured largest
    4.04e-5; was 2e-3). The token counts of every
    line must be the same.
"""

import os
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pytest

from _exrun import DATA, compare_tokens, tokens
from exsim.params import read_params
from exsim.simulate import run_exsim
import contextlib
import io

from _paths import EXSIM_FORTRAN_DIR  # noqa: E402

BOORE = EXSIM_FORTRAN_DIR / "run_check"
GFORT = DATA / "run_check_gfortran"
SKIP = ("For site",)


@pytest.fixture(scope="module")
def run_dir():
    work = Path(tempfile.mkdtemp(prefix="exsim_runcheck_"))
    for n in ("exsim_dmb.params", "crustal_amps_sample.txt", "site_amps_sample.txt"):
        shutil.copy(BOORE / n, work / n)
    cwd = os.getcwd()
    os.chdir(work)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            run_exsim(read_params("exsim_dmb.params"), outdir=".")
    finally:
        os.chdir(cwd)
    return work


def _peak(rows):
    v = []
    for r in rows:
        if len(r) == 2:
            try:
                v.append(abs(float(r[1])))
            except ValueError:
                pass
    return max(v, default=0.0)


def test_against_gfortran_build(run_dir):
    for f in sorted(GFORT.glob("Sites_*")):
        want = tokens(f.read_text(), SKIP)
        got = tokens((run_dir / f.name).read_text(), SKIP)
        compare_tokens(got, want, f.name)  # no tolerance (measured largest difference 0)


def test_against_boore_numerically(run_dir):
    for f in sorted(BOORE.glob("Sites_*")):
        want = tokens(f.read_text(), SKIP)
        got = tokens((run_dir / f.name).read_text(), SKIP)
        assert len(got) == len(want), f.name
        peak = _peak(want) if ("_acc_" in f.name or "_husid_" in f.name) else 0.0
        for n, (a, b) in enumerate(zip(got, want), 1):
            assert len(a) == len(b), (f.name, n, a[:5], b[:5])
            for x, y in zip(a, b):
                if x == y:
                    continue
                try:
                    fx, fy = float(x), float(y)
                except ValueError:
                    pytest.fail(f"{f.name} line {n}: {x!r} vs {y!r}")
                if x.lstrip("+-").isdigit() and y.lstrip("+-").isdigit():
                    pytest.fail(f"{f.name} line {n}: integer {x} vs {y}")
                if peak and len(a) == 2:
                    assert abs(fx - fy) <= 5e-5 * peak, (f.name, n, x, y)
                else:
                    assert abs(fx - fy) <= 1.3e-2 * abs(fy), (f.name, n, x, y)
