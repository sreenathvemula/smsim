"""`python examples/run_fast.py <program> ...` from the command line, for the three ways the example programs read their input:
answers on standard input (gm_rv_drvr), the name of a control file (the loop programs, ratios, a_ts_drvr) and an argparse command
line (reff, crustal_amps_interpolate). The files must equal the gfortran files to the tolerances of test_fast_programs.py.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from _fast_cmp import diff_stats
from _loopcmp import CTL, fortran_dir, output_files
from _ref import REF, RUN_ENA, stage_ena_rv_params

RUN_FAST = Path(__file__).resolve().parents[1] / "examples" / "run_fast.py"
HARNESS = REF.parent / "harness"


def run_cli(args, cwd, stdin=None):
    out = subprocess.run([sys.executable, str(RUN_FAST), *args], cwd=cwd, input=stdin, text=True, capture_output=True,
                         timeout=600)
    assert out.returncode == 0, out.stderr[-1500:] + out.stdout[-500:]
    return out


def test_cli_gm_rv_drvr_stdin(tmp_path):
    stage_ena_rv_params(tmp_path)
    text = (HARNESS / "gm_rv_drvr_ctl" / "ind.ctl").read_text()
    run_cli(["gm_rv_drvr"], tmp_path, text)
    for fname in ("ind.sum", "ind_m5.col", "ind_m6.col"):
        rel, _ = diff_stats((tmp_path / fname).read_text(), (REF / "gmrv_fortran" / "ind" / fname).read_text(), fname)
        assert rel <= 2e-4, (fname, rel)


@pytest.mark.parametrize("prog,group,case,tol", [("tmrsk_loop_td_drvr", "tmrsk_td", "td_nper0", 2e-5),
                                                 ("tmrsk_loop_rv_drvr", "tmrsk_rv", "ena_k006", 1.2e-3),
                                                 ("fmrsk_loop_fas_drvr", "fmrsk_fas", "fas_freq_ind", 1e-6)])
def test_cli_loop_programs(prog, group, case, tol, tmp_path):
    for f in (CTL / "inputs").iterdir():
        shutil.copy(f, tmp_path)
    shutil.copy(CTL / group / f"{case}.ctl", tmp_path)
    run_cli([prog, f"{case}.ctl"], tmp_path)
    for fname in output_files(group, case):
        rel, _ = diff_stats((tmp_path / fname).read_text(), (fortran_dir(group, case) / fname).read_text(), fname)
        assert rel <= tol, (fname, rel)


def test_cli_ratios(tmp_path):
    name = "r_rv_less"
    data = REF / "ratios"
    for f in (data / "inputs").iterdir():
        shutil.copy(f, tmp_path)
    shutil.copy(HARNESS / "ratios_ctl" / f"{name}.ctl", tmp_path)
    run_cli(["ratios_of_loop_program_output", f"{name}.ctl"], tmp_path)
    inputs = {f.name for f in (data / "inputs").iterdir()}
    for f in (data / name).iterdir():
        if f.name not in inputs | {f"{name}.ctl", "screen.txt"}:
            assert [ln.split() for ln in (tmp_path / f.name).read_text().splitlines()] == \
                [ln.split() for ln in f.read_text().splitlines()]


def test_cli_reff(tmp_path):
    runs = REF / "reff_runs"
    shutil.copy(runs / "c_wc_s.ctl", tmp_path)
    run_cli(["reff", "c_wc_s.ctl", "--outdir", str(tmp_path)], tmp_path)
    for suffix in ("_parameters.out", "_distances.out"):
        assert (tmp_path / f"reff_wc_s{suffix}").read_text().splitlines() == (runs / f"reff_wc_s{suffix}").read_text().splitlines()


def test_cli_crustal_amps_interpolate(tmp_path):
    runs = REF / "crustal_amps_runs"
    for t in runs.glob("amps_*.txt"):
        shutil.copy(t, tmp_path)
    shutil.copy(runs / "c_ca_07.ctl", tmp_path / "crustal_amps_interpolate.ctl")
    run_cli(["crustal_amps_interpolate"], tmp_path)
    assert (tmp_path / "out_ca_07.txt").read_text().splitlines() == (runs / "out_ca_07.txt").read_text().splitlines()


def test_cli_a_ts_drvr(tmp_path):
    name = "ena_m5"
    for f in list(RUN_ENA.glob("*")) + list((REF / "variants").glob("*.params")):
        shutil.copy(f, tmp_path)
    shutil.copy(HARNESS / "a_ts_drvr_ctl" / f"{name}.ctl", tmp_path / "a_ts_drvr.ctl")
    run_cli(["a_ts_drvr", "a_ts_drvr.ctl"], tmp_path)
    rel, _ = diff_stats((tmp_path / "a_ts_drvr.sum").read_text(), (REF / "ats_fortran" / name / "a_ts_drvr.sum").read_text(),
                        "summary")
    assert rel <= 1e-5
