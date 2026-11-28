"""seed = -999: the random seed comes from the clock, so runs differ and are compared statistically.

A fixed seed gives identical series in Fortran and Python (test_td_stages.py, test_a_ts_drvr.py).
With seed = -999 each run starts from a clock-derived seed, so single records cannot be
compared. Instead both programs simulate N records for the ENA params at M6, R = 20 km, and the
distributions of log10 PGA are compared:

- the means must agree within 4 standard errors of their difference, sqrt(s1^2/N + s2^2/N);
- the ratio of the standard deviations must lie in [0.7, 1.43], which for N = 100 normal samples
  per program fails by chance with probability below 0.1 percent.

Two Python runs with seed = -999 must also give different records, which checks that the seed
is taken from the clock and not from a fixed value.
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from _paths import gfortran_bin_dir
from _ref import SMSIM

N = 100
RUN = SMSIM / "run_ena"
EXE = SMSIM / "build_gfortran" / "a_ts_drvr_gf.exe"
EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "a_ts_drvr.py"


def make_inputs(folder):
    """Copy the ENA params with seed = -999 and a control file asking for N simulations."""
    lines = (RUN / "ena.params").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.upper().startswith("!TIMING STUFF"))
    j = next(k for k in range(i + 1, len(lines)) if not lines[k].lstrip().startswith("!"))
    v = lines[j].split()
    v[3] = "-999.0"  # dur_fctr, dt, tshift, seed, nsims, iran_type
    lines[j] = " " + " ".join(v)
    (folder / "ena.params").write_text("\n".join(lines) + "\n")
    ctl = (RUN / "a_ts_drvr.ctl").read_text().replace(" 3 1 3", f" {N} 1 0")
    (folder / "a_ts_drvr.ctl").write_text(ctl)


def pga_from_sum(path):
    """Peak accelerations listed between 'index' and 'arithmetic mean' in the summary file."""
    block = Path(path).read_text().split("index")[1].split("arithmetic")[0]
    rows = re.findall(r"^\s*\d+\s+([-+\d.Ee]+)\s*$", block, re.M)
    return np.array([float(r) for r in rows])


def run_fortran(folder):
    env = dict(os.environ, PATH=gfortran_bin_dir() + os.pathsep + os.environ["PATH"])
    subprocess.run([str(EXE)], cwd=folder, input="\n", text=True, env=env,
                   capture_output=True, check=True)
    return pga_from_sum(folder / "a_ts_drvr.sum")


def run_python(folder):
    subprocess.run([sys.executable, str(EXAMPLE), "a_ts_drvr.ctl"], cwd=folder,
                   capture_output=True, text=True, check=True)
    return pga_from_sum(folder / "a_ts_drvr.sum")


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    if not EXE.exists():
        pytest.fail(f"Fortran executable missing: {EXE}")
    out = {}
    for name, runner in [("fortran", run_fortran), ("python1", run_python), ("python2", run_python)]:
        folder = tmp_path_factory.mktemp(name)
        make_inputs(folder)
        out[name] = runner(folder)
    return out


def test_each_run_has_n_records(runs):
    for name, pga in runs.items():
        assert pga.size == N, name


def test_log_pga_distributions_agree(runs):
    x, y = np.log10(runs["fortran"]), np.log10(runs["python1"])
    se = np.sqrt(x.var(ddof=1) / N + y.var(ddof=1) / N)
    assert abs(x.mean() - y.mean()) < 4 * se
    ratio = y.std(ddof=1) / x.std(ddof=1)
    assert 0.7 < ratio < 1.43


def test_two_python_runs_use_different_seeds(runs):
    assert not np.array_equal(np.sort(runs["python1"]), np.sort(runs["python2"]))
