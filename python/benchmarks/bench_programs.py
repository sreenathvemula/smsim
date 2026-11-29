"""Benchmark cases for every SMSIM program of python/examples: gfortran -O2 executable, exact Python, fast Python.

Used by bench_fast.py. A case is a program, a folder that holds its inputs, the text the Fortran program reads from standard
input, and a function that runs the Python driver in that folder. The cases are those of the tests (reference/harness/*_ctl)
so that the timed runs are runs that were compared with the Fortran files, plus larger ones for the time-domain programs.

Time of a Fortran run is the time of the whole process (Windows process start, about 25 ms, included: it cannot be separated).
Time of a Python run is in process, after a warm-up call, so Python start, imports and the numba cache load are excluded.
`cold_python` times a whole Python process.
"""

import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
PY = HERE.parent
REFDIR = PY.parent / "reference"
HARNESS = REFDIR / "harness"
DATA = REFDIR / "data"
BUILD = HERE / "build"
# SMSIM_FORTRAN_DIR and GFORTRAN as in tests/_paths.py; without SMSIM_FORTRAN_DIR, fortran/smsim in the repository and then
# ../05_boore_software/smsim next to it are tried.
SMSIM = Path(os.environ.get("SMSIM_FORTRAN_DIR") or next(
    (d for d in (PY.parent / "fortran" / "smsim", PY.parent.parent / "05_boore_software" / "smsim") if d.is_dir()),
    PY.parent / "fortran" / "smsim"))
GFORTRAN_BIN = os.path.dirname(os.environ.get("GFORTRAN") or shutil.which("gfortran") or "")
sys.path.insert(0, str(PY))
sys.path.insert(0, str(PY / "examples"))

# program name -> (Fortran source in source_code, extra source files)
SOURCES = {
    "a_ts_drvr": "a_ts_drvr.for", "gm_rv_drvr": "gm_rv_drvr.for", "tmrsk_loop_rv_drvr": "tmrsk_loop_rv_drvr.for",
    "fas_drvr": "FAS_DRVR.FOR", "fas_td_drvr": "fas_td_drvr.for", "gm_td_drvr": "gm_td_drvr.for",
    "tbl_rv_drvr": "tbl_rv_drvr.for", "tmrsk_loop_td_drvr": "tmrsk_loop_td_drvr.for",
    "fmrsk_loop_fas_drvr": "fmrsk_loop_fas_drvr.for",
    "TSKfromLoop_MRfromFile_rv_drvr": "TSKfromLoop.MRfromFile.rv_drvr.for",
    "tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params":
        "tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for",
    "ratios_of_loop_program_output": "ratios_of_loop_program_output.for",
    "crustal_amps_interpolate": "crustal_amps_interpolate.for",
    "reff": None,  # reff.for with the Microsoft edit descriptor (a\) changed to (a), as in build_standalone.sh
}


def fortran_env():
    return dict(os.environ, PATH=GFORTRAN_BIN + os.pathsep + os.environ["PATH"])


def build_fortran(progs):
    """gfortran -O2 executables of the original sources in benchmarks/build (built once)."""
    BUILD.mkdir(exist_ok=True)
    env = fortran_env()
    out = {}
    src = SMSIM / "source_code"
    for prog in progs:
        exe = BUILD / f"{prog}.exe"
        if not exe.exists():
            files = [str(src / SOURCES[prog])] if SOURCES[prog] else None
            if prog == "reff":
                text = (src / "reff.for").read_text().replace("(a\\)", "(a)")
                (BUILD / "reff_buildable_O2.for").write_text(text)
                files = [str(BUILD / "reff_buildable_O2.for")]
            if prog == "crustal_amps_interpolate":
                files.append(str(HARNESS / "build" / "locate_only.for"))
            cmd = [GFORTRAN_BIN + "/gfortran.exe", "-O2", "-ffixed-line-length-none", "-std=legacy", "-w", f"-I{src}",
                   "-o", str(exe), *files]
            subprocess.run(cmd, check=True, env=env)
        out[prog] = exe
    return out


class Case:
    """prog: program name. name: label. setup(d) copies the inputs into folder d and returns the standard input text of the
    Fortran program. py(module, d): runs the Python driver of `module` in d."""

    def __init__(self, prog, name, setup, py, module=None, note="", large=False, exact=True, exact_scale=None):
        """large: a case in which the numerics take the time. exact: time the exact Python too (False when it takes minutes).
        exact_scale: run the exact Python with 1/exact_scale of the simulations and scale the time (a_ts_drvr, 1000 simulations)."""
        self.prog, self.name, self.setup, self.py, self.note = prog, name, setup, py, note
        self.module = module or prog
        self.large, self.exact, self.exact_scale = large, exact, exact_scale


def _drv1(group, ctl, params_dir="drv1_params"):
    def setup(d):
        for f in (DATA / "smsim_inputs" / "run_ena").glob("*"):  # the Trms4osc pars files that the params files name
            shutil.copy(f, d)
        for f in (DATA / params_dir).glob("*.params"):  # after run_ena: the ena.params of the test (dt = 0.01 s) wins
            shutil.copy(f, d)
        for f in (DATA / params_dir).glob("*.pars"):
            shutil.copy(f, d)
        text = (HARNESS / group / f"{ctl}.ctl").read_text()
        if group == "tbl_rv_drvr_ctl":
            (d / "tbl_rv_drvr.ctl").write_text(text)
            return "\n"
        return text
    return setup


def _drv1_py(group, ctl):
    def py(mod, d):
        if group == "tbl_rv_drvr_ctl":
            lines = [""]
        else:
            lines = (HARNESS / group / f"{ctl}.ctl").read_text().splitlines()
        mod.run_driver(lines, workdir=d, echo=False)
    return py


def _loop(group, ctl):
    def setup(d):
        for f in (HARNESS / "loops_ctl" / "inputs").iterdir():
            shutil.copy(f, d)
        shutil.copy(HARNESS / "loops_ctl" / group / f"{ctl}.ctl", d)
        return f"{ctl}.ctl\n"

    def py(mod, d):
        mod.run(f"{ctl}.ctl", d)
    return setup, py


def _reff(name):
    def setup(d):
        for f in (DATA / "reff_runs").glob(f"c_{name}.ctl"):
            shutil.copy(f, d)
        return f"c_{name}.ctl" + chr(10)

    def py(mod, d):
        from smsim.reff import run_reff
        run_reff(d / f"c_{name}.ctl", d, echo=False)
    return setup, py


def _crustal(name):
    def setup(d):
        for f in (DATA / "crustal_amps_runs").glob("amps_*.txt"):
            shutil.copy(f, d)
        shutil.copy(DATA / "crustal_amps_runs" / f"c_{name}.ctl", d)
        return f"c_{name}.ctl" + chr(10)

    def py(mod, d):
        from smsim.crustal_amps import run_crustal_amps_interpolate
        run_crustal_amps_interpolate(d / f"c_{name}.ctl", d)
    return setup, py


def _ratios(name):
    def setup(d):
        for f in (DATA / "ratios" / "inputs").iterdir():
            shutil.copy(f, d)
        shutil.copy(HARNESS / "ratios_ctl" / f"{name}.ctl", d)
        return f"{name}.ctl" + chr(10)

    def py(mod, d):
        mod.run(f"{name}.ctl", d, out=lambda line: None)
    return setup, py


def cases():
    out = []
    for ctl in ("ind_freq_psv", "log_freq_psv"):
        out.append(Case("fas_drvr", ctl, _drv1("fas_drvr_ctl", ctl), _drv1_py("fas_drvr_ctl", ctl)))
    for ctl in ("ind_psv_avd", "std91_pavd", "wna_log"):
        out.append(Case("fas_td_drvr", ctl, _drv1("fas_td_drvr_ctl", ctl), _drv1_py("fas_td_drvr_ctl", ctl)))
    for ctl in ("ind_psv_avd", "std91_pavd", "wna_log"):
        out.append(Case("gm_td_drvr", ctl, _drv1("gm_td_drvr_ctl", ctl), _drv1_py("gm_td_drvr_ctl", ctl)))
    for ctl in ("pga_pgv_psa", "psa_cgs_src11"):
        out.append(Case("tbl_rv_drvr", ctl, _drv1("tbl_rv_drvr_ctl", ctl), _drv1_py("tbl_rv_drvr_ctl", ctl)))
    for prog, group, names in (("fmrsk_loop_fas_drvr", "fmrsk_fas", ("fas_freq_ind", "fas_period_log")),
                               ("tmrsk_loop_td_drvr", "tmrsk_td", ("td_basic", "td_full")),
                               ("tmrsk_loop_rv_drvr", "tmrsk_rv", ("sktmr_less", "perosc_all_full")),
                               ("TSKfromLoop_MRfromFile_rv_drvr", "tsk", ("tsk_skt", "tsk_perosc")),
                               ("tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params", "sea22",
                                ("sea_sktrm", "sea_skmrt"))):
        for n in names:
            s, p = _loop(group, n)
            out.append(Case(prog, n, s, p))
    for name in ("wc_s", "m7_140b"):
        if (DATA / "reff_runs" / f"c_{name}.ctl").exists():
            s_, p_ = _reff(name)
            out.append(Case("reff", name, s_, p_))
    for name in ("ca_01", "ca_07"):
        s_, p_ = _crustal(name)
        out.append(Case("crustal_amps_interpolate", name, s_, p_))
    for name in ("r_rv_full", "r_td", "r_fas_a"):
        s_, p_ = _ratios(name)
        out.append(Case("ratios_of_loop_program_output", name, s_, p_))
    return out


# ------------------------------------------------------------------------------------------------ larger cases
# Cases in which the numerics, not the process start, take the time. Inputs are written here; the ENA params of the time-domain
# cases come from reference/data/drv1_params/ena.params (dt = 0.01 s) with 100 simulations.
GMRV_100 = "bench\nena.params\nrv100.sum\ny\nn\nn\n0.05 0.02 10.0 100\n6.0\n20.0\nrv100.col\nn\nn\n"
LOOP_RV_CTL = """!! Control file for program tmrsk_loop_rv_drvr
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
loop.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
ena.params
!! Name of Output Column File:
loop.col
!! Write a subset of usual output information:
Y
!! Character tag:
ab
!! Fractional damping:
0.05
!! Order of loops:
SKMRT
!! log-spaced periods (0) or individual periods (1):
0
!! compute pgv and pga also if log-spaced? (Y/N):
Y
!! periods:
27 0.02 10.0
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
3 5.0 6.0 7.0
!! k0 from params (-1), log (0), individual (1):
-1
!! k0 line:
0.0
!! log-spaced distances (0) or individual (1):
1
!! distances:
3 10.0 50.0 150.0
!! case h4rjb2rrup:
0
!! mech:
0
!! case 1 parameters:
3.75  0.0
 0.0 0.0 0.0
 7.50  0.0
!! stress from params (-1), log (0), individual (1):
-1
!! stress line:
0.0

Stop
"""


def _write_ena_bench(d, nsims=100):
    text = (DATA / "drv1_params" / "ena.params").read_text().replace("123.0 3 0", f"123.0 {nsims} 0")
    (d / "ena_bench.params").write_text(text)


def _a_ts_ctl(n):
    return ("!Control file for program A_TS_DRVR\n!Comment:\n bench\n!Name of Summary File:\n a_ts.sum\n"
            "!Name of File with Input Parameters:\n ena.params\n!Stem name for smc files.\n  bench_\n! M, R:\n 6.0 20.0\n"
            f"!Total number\n {n} 1 1\n")


def _ena_inputs(d):
    """The real ENA params file (dt = 0.001 s, 800 simulations) and the pars files of reference/data/smsim_inputs/run_ena."""
    for f in (DATA / "smsim_inputs" / "run_ena").glob("*"):
        shutil.copy(f, d)


def _case_a_ts(n):
    def setup(d):
        _ena_inputs(d)
        (d / "a_ts.ctl").write_text(_a_ts_ctl(n))
        return "a_ts.ctl\n"

    def py(mod, d):
        mod.run(str(d / "a_ts.ctl"), d)
    c = Case("a_ts_drvr", f"ENA 131072 samples, {n} simulation" + ("s" if n > 1 else ""), setup, py, large=True,
             exact_scale=10 if n > 100 else None)
    c.nsims = n
    return c


def _case_stdin(prog, name, text, params="ena.params", extra=None, exact=True):
    def setup(d):
        _ena_inputs(d)
        if extra:
            extra(d)
        return text

    def py(mod, d):
        mod.run_driver(text.splitlines(), workdir=d, echo=False)
    return Case(prog, name, setup, py, large=True, exact=exact)


def _case_loop_ctl(prog, name, text, extra=None, exact=True):
    def setup(d):
        for f in (HARNESS / "loops_ctl" / "inputs").iterdir():
            shutil.copy(f, d)
        _ena_inputs(d)
        if extra:
            extra(d)
        (d / "loop.ctl").write_text(text)
        return "loop.ctl\n"

    def py(mod, d):
        mod.run("loop.ctl", d)
    return Case(prog, name, setup, py, large=True, exact=exact)


def large_cases():
    out = [_case_a_ts(1), _case_a_ts(100), _case_a_ts(1000)]
    out.append(_case_stdin("gm_rv_drvr", "ENA 100 periods, M 6 R 20", GMRV_100))
    lines = (HARNESS / "gm_rv_drvr_ctl" / "logsp.ctl").read_text().splitlines()
    lines[1] = "ena.params"
    out.append(_case_stdin("gm_rv_drvr", "ENA 6 periods, 2 M and R", "\n".join(lines) + "\n"))
    out.append(_case_loop_ctl("tmrsk_loop_rv_drvr", "27 T x 3 M x 3 R = 243 points", LOOP_RV_CTL))
    # time domain: ENA, 100 simulations, 91 standard periods, pga pgv pgd file
    gmtd = (HARNESS / "gm_td_drvr_ctl" / "std91_pavd.ctl").read_text().replace("ena.params", "ena_bench.params")
    out.append(_case_stdin("gm_td_drvr", "ENA 100 simulations, 91 periods", gmtd, extra=_write_ena_bench, exact=False))
    fastd = (HARNESS / "fas_td_drvr_ctl" / "std91_pavd.ctl").read_text().replace("ena.params", "ena_bench.params")
    out.append(_case_stdin("fas_td_drvr", "ENA 100 simulations, 91 periods", fastd, extra=_write_ena_bench, exact=False))
    # loop programs: a larger set of points
    td = (HARNESS / "loops_ctl" / "tmrsk_td" / "td_basic.ctl").read_text()
    td = td.replace("ena_td5.params", "ena_bench.params")
    td = td.replace("!! log-spaced periods (0) or individual periods (1):\n1\n!! periods:\n2 0.2 1.0",
                    "!! log-spaced periods (0) or individual periods (1):\n0\n!! periods:\n9 0.1 5.0")
    td = td.replace("!! magnitudes:\n1 5.5", "!! magnitudes:\n3 5.0 6.0 7.0").replace("!! distances:\n2 10.0 40.0",
                                                                                      "!! distances:\n3 10.0 50.0 150.0")
    out.append(_case_loop_ctl("tmrsk_loop_td_drvr", "ENA 100 simulations, 9 T x 3 M x 3 R x 2 k0 x 2 stress", td,
                              extra=_write_ena_bench, exact=False))
    # tbl_rv_drvr: 20 distances instead of 5
    def tbl_setup(d):
        _ena_inputs(d)
        for f in (DATA / "drv1_params").glob("*.params"):
            shutil.copy(f, d)
        text = (HARNESS / "tbl_rv_drvr_ctl" / "pga_pgv_psa.ctl").read_text().replace("5.0 200.0 5", "5.0 200.0 20")
        (d / "tbl_rv_drvr.ctl").write_text(text)
        return "\n"

    out.append(Case("tbl_rv_drvr", "3 M x 20 R x (pga, pgv, 4 periods)", tbl_setup, _drv1_py("tbl_rv_drvr_ctl", "pga_pgv_psa"),
                    large=True, exact=False))
    return out


def all_cases():
    return cases() + large_cases()


def exact_scaled(case, module, nrun=None):
    """Time of the exact a_ts_drvr for case.nsims simulations, from a run of case.exact_scale simulations (scaled linearly)."""
    nrun = nrun or case.exact_scale
    d = Path(tempfile.mkdtemp(prefix="smsim_bench_"))
    case.setup(d)
    (d / "a_ts.ctl").write_text(_a_ts_ctl(nrun))
    t = timed(lambda: module.run(str(d / "a_ts.ctl"), d))
    shutil.rmtree(d, ignore_errors=True)
    return t * case.nsims / nrun


def timed(fn):
    t = time.perf_counter()
    fn()
    return time.perf_counter() - t


def run_exe(exe, d, stdin):
    t = time.perf_counter()
    subprocess.run([str(exe)], input=stdin, text=True, cwd=d, env=fortran_env(), capture_output=True)
    return time.perf_counter() - t


def best_exe(exe, case, reps):
    d = Path(tempfile.mkdtemp(prefix="smsim_bench_"))
    stdin = case.setup(d)
    t = min(run_exe(exe, d, stdin) for _ in range(reps))
    shutil.rmtree(d, ignore_errors=True)
    return t


def best_py(case, module, fast, reps):
    from smsim.fast.drivers import use_fast
    d = Path(tempfile.mkdtemp(prefix="smsim_bench_"))
    case.setup(d)

    def once():
        if fast:
            with use_fast(module):
                return timed(lambda: case.py(module, d))
        return timed(lambda: case.py(module, d))
    once()  # warm-up (numba cache load, lazy imports)
    t = min(once() for _ in range(reps))
    shutil.rmtree(d, ignore_errors=True)
    return t
