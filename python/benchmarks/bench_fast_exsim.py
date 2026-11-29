"""Speed of EXSIM_DMB: the gfortran executable, the bit-exact Python port (exsim) and the fast path (exsim.fast).

    python benchmarks/bench_fast_exsim.py [--case runcheck large] [--exact] [--gfortran EXE [EXE ...]]
                                          [--threads 1 0] [--keep DIR]

Cases (both start from Boore's run_check, 207 subfaults, series of 65536 samples):
  runcheck  the sample as it is: 2 sites, 2 random hypocentres, 5 simulations
  large     5 sites, 2 random hypocentres, 10 simulations (5 times the work of runcheck)
--exact runs the exact Python port (about 2.4 min for runcheck on the machine of README_fast.md).
--gfortran takes executables that read the params file name from standard input (the harness build is
reference/harness/exsim/build/exsim_dmb_orig.exe, compiled with -O0). The folder of libgfortran must be on PATH, or
set GFORTRAN_BIN. --threads lists the thread counts of the fast path (0 = all cores).
The fast path is run twice: the first run includes the numba compilation or cache load, the second is the time reported.
Prints a table of wall-clock seconds.
"""

import argparse
import contextlib
import io
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

SRC = ROOT.parent / ".." / "05_boore_software" / "exsim_dmb" / "run_check"
SRC = Path(os.environ.get("EXSIM_RUN_CHECK", SRC)).resolve()


def make_case(name, work):
    """Copy the run_check inputs into work and write the params file of the case. Returns the params file name."""
    for f in ("crustal_amps_sample.txt", "site_amps_sample.txt"):
        shutil.copy(SRC / f, work / f)
    text = (SRC / "exsim_dmb.params").read_text()
    if name == "large":
        text = text.replace(" 50.0 20.0 0.002 309.0 5", " 50.0 20.0 0.002 309.0 10")
        sites = "  1              45\n  10             45\n  30             45\n  60             45\n  100            45\n"
        text = re.sub(r"  1              45\n  100            45\n", sites, text)
        assert "  60             45" in text and "309.0 10" in text
    (work / "bench.params").write_text(text)
    return "bench.params"


def run_gfortran(exe, work, params):
    env = dict(os.environ)
    gbin = os.environ.get("GFORTRAN_BIN")
    if gbin:
        env["PATH"] = gbin + os.pathsep + env["PATH"]
    t = time.perf_counter()
    subprocess.run([str(exe)], input=params + "\n", text=True, cwd=work, env=env, stdout=subprocess.DEVNULL,
                   stderr=subprocess.DEVNULL, check=True)
    return time.perf_counter() - t


def run_python(kind, work, params, threads=1):
    from exsim.params import read_params
    cwd = os.getcwd()
    os.chdir(work)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            t = time.perf_counter()
            p = read_params(params)
            if kind == "exact":
                from exsim.simulate import run_exsim
                run_exsim(p, outdir=".")
            else:
                from exsim.fast import run_exsim_fast
                run_exsim_fast(p, outdir=".", threads=threads)
            return time.perf_counter() - t
    finally:
        os.chdir(cwd)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--case", nargs="+", default=["runcheck", "large"], choices=["runcheck", "large"])
    ap.add_argument("--exact", action="store_true", help="also time the bit-exact Python port (slow)")
    ap.add_argument("--gfortran", nargs="*", default=[], help="gfortran executables to time")
    ap.add_argument("--threads", nargs="+", type=int, default=[1, 0])
    ap.add_argument("--keep", help="folder for the working copies (default: temporary)")
    args = ap.parse_args()
    rows = []
    for case in args.case:
        for label, fn in ([(f"gfortran {Path(e).name}", (lambda w, pr, e=e: run_gfortran(e, w, pr))) for e in args.gfortran]
                          + ([("python exact (float32)", lambda w, pr: run_python("exact", w, pr))] if args.exact else [])):
            work = Path(args.keep or tempfile.mkdtemp(prefix="bench_exsim_")) / f"{case}_{label.split()[0]}"
            work.mkdir(parents=True, exist_ok=True)
            pr = make_case(case, work)
            print(f"{case}: {label} ...", flush=True)
            rows.append((case, label, fn(work, pr)))
        for th in args.threads:
            work = Path(args.keep or tempfile.mkdtemp(prefix="bench_exsim_")) / f"{case}_fast{th}"
            work.mkdir(parents=True, exist_ok=True)
            pr = make_case(case, work)
            run_python("fast", work, pr, th)  # warm-up: numba cache
            print(f"{case}: fast threads={th or os.cpu_count()} ...", flush=True)
            rows.append((case, f"python fast, {th or os.cpu_count()} thread(s)", run_python("fast", work, pr, th)))
    print()
    print("| case | program | seconds | vs first row of the case |")
    print("|---|---|---|---|")
    first = {}
    for case, label, sec in rows:
        first.setdefault(case, sec)
        print(f"| {case} | {label} | {sec:.1f} | {first[case] / sec:.1f}x |")


if __name__ == "__main__":
    main()
