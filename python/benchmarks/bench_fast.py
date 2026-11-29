"""Wall-time comparison of every SMSIM program: gfortran -O2 executable, exact Python (smsim), fast Python (smsim.fast).

    bash ml_python.sh python/benchmarks/bench_fast.py [--quick] [--reps N] [--cold] [--no-exact] [--only PROGRAM ...] [--json FILE]

The cases are defined in bench_programs.py. Two groups:
  small   the control files of the tests (reference/harness/*_ctl), which the output-file tests compared with Fortran. The
          numerics take a few milliseconds there and the process start of the Fortran program is a large part of its time.
  large   ENA inputs in which the numerics take the time: a_ts_drvr with 1, 100 and 1000 simulations of 131072 samples,
          gm_rv_drvr with 100 periods, tmrsk_loop_rv_drvr with 243 points, gm_td_drvr and fas_td_drvr with 100 simulations
          and 91 periods, tmrsk_loop_td_drvr with 324 simulations sets, and tbl_rv_drvr with 20 distances.

Fortran: gfortran -O2 builds of the original sources in benchmarks/build (built on the first run, needs the gfortran of the
`fortran` conda environment). Its time is that of the whole process. The start of a Fortran process (loading the executable and
the gfortran runtime) takes about 20 to 30 ms on this machine and is measured with an empty program (`floor`): the column
`Fortran - floor` removes it. Python times are in process after one warm-up call, so Python start, imports and the numba
cache load are excluded (the numerics, the reading of the inputs and the writing of the files are included). `--cold` also
times a whole fast Python process per program: interpreter start, imports and the numba cache.

The exact Python takes 0.3 s per simulation: for 1000 simulations of a_ts_drvr it is run with 10 and scaled (marked est).
"""

import argparse
import importlib
import json
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import bench_programs as bp


def floor_time(reps=15):
    """Time of the smallest gfortran -O2 program (the process start and the runtime DLL)."""
    bp.BUILD.mkdir(exist_ok=True)
    src = bp.BUILD / "empty.f90"
    exe = bp.BUILD / "empty.exe"
    if not exe.exists():
        src.write_text("program empty\nend program empty\n")
        subprocess.run([bp.GFORTRAN_BIN + "/gfortran.exe", "-O2", "-o", str(exe), str(src)], check=True, env=bp.fortran_env())
    d = Path(tempfile.mkdtemp(prefix="smsim_bench_"))
    t = min(bp.run_exe(exe, d, "") for _ in range(reps))
    shutil.rmtree(d, ignore_errors=True)
    return t


def cold_python(case, module_name):
    """Whole-process time of the fast Python program: interpreter, imports, numba cache, the run."""
    d = Path(tempfile.mkdtemp(prefix="smsim_bench_"))
    case.setup(d)
    launcher = d / "_launch.py"
    launcher.write_text(
        "import sys, time\n"
        f"sys.path[:0] = [{str(bp.HERE)!r}, {str(bp.PY)!r}, {str(bp.PY / 'examples')!r}]\n"
        "t0 = time.perf_counter()\n"
        "import importlib, io, contextlib\n"
        "from pathlib import Path\n"
        "import bench_programs as bp\n"
        "from smsim.fast.drivers import use_fast\n"
        f"case = [c for c in bp.all_cases() if (c.prog, c.name) == ({case.prog!r}, {case.name!r})][0]\n"
        f"mod = importlib.import_module(case.module)\n"
        f"d = Path({str(d)!r})\n"
        "with use_fast(mod), contextlib.redirect_stdout(io.StringIO()):\n"
        "    case.py(mod, d)\n"
    )
    t = time.perf_counter()
    subprocess.run([sys.executable, str(launcher)], cwd=d, check=True, capture_output=True)
    out = time.perf_counter() - t
    shutil.rmtree(d, ignore_errors=True)
    return out



def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="skip the 1000-simulation case and use 2 repetitions")
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--cold", action="store_true", help="also time a whole fast Python process per program")
    ap.add_argument("--no-exact", action="store_true", help="do not time the exact Python")
    ap.add_argument("--only", nargs="*", default=None, help="programs to run")
    ap.add_argument("--json", default=None, help="write the table to this JSON file")
    a = ap.parse_args()
    reps = 2 if a.quick else a.reps

    cases = bp.all_cases()
    if a.only:
        cases = [c for c in cases if c.prog in a.only]
    if a.quick:
        cases = [c for c in cases if not c.name.endswith("1000 simulations")]
    exes = bp.build_fortran(sorted({c.prog for c in cases if c.prog in bp.SOURCES}))
    floor = floor_time()
    mods = {}
    rows = []
    cold_done = set()
    print(f"machine: {platform.platform()}, {platform.processor()}; Fortran process floor (empty gfortran -O2 program): "
          f"{floor * 1e3:.1f} ms")
    hdr = (f"{'program':34s} {'case':46s} {'Fortran':>9s} {'F-floor':>8s} {'exact Py':>9s} {'fast Py':>9s} {'fast/F':>7s} "
           f"{'fast/(F-fl)':>11s}" + (f" {'fast cold':>9s}" if a.cold else ""))
    print(hdr)
    for c in cases:
        mod = mods.setdefault(c.prog, importlib.import_module(c.module))
        fo = bp.best_exe(exes[c.prog], c, reps) if c.prog in exes else None
        ex = None
        if not a.no_exact and c.exact:
            if c.exact_scale:
                ex = bp.exact_scaled(c, mod) if hasattr(bp, "exact_scaled") else None
            else:
                ex = bp.best_py(c, mod, False, 1)
        fa = bp.best_py(c, mod, True, reps)
        cold = None
        if a.cold and c.prog not in cold_done:
            cold_done.add(c.prog)
            cold = cold_python(c, c.module)
        rows.append(dict(program=c.prog, case=c.name, large=c.large, fortran=fo, floor=floor, exact=ex, fast=fa, fast_cold=cold))

        def f(x, w=9):
            return f"{x * 1e3:{w}.1f}" if x is not None else " " * (w - 1) + "-"
        net = (fo - floor) if fo is not None else None
        r1 = f"{fa / fo:7.2f}" if fo else "      -"
        r2 = f"{fa / net:11.2f}" if net and net > 0.002 else "          -"
        print(f"{c.prog[:34]:34s} {c.name[:46]:46s} {f(fo)} {f(net, 8)} {f(ex)} {f(fa)} {r1} {r2}"
              + (f" {f(cold)}" if a.cold else ""), flush=True)
    print("times in ms. fast/F below 1 means the fast Python program is faster than the Fortran program. 'fast Py' includes the "
          "reading of the inputs and the writing of the output files, 'fast cold' the Python start, imports and numba cache load.")
    if a.json:
        Path(a.json).write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
