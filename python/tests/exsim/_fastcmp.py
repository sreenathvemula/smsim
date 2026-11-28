"""Helpers of the fast-EXSIM tests: run exsim.fast on a params file in a scratch folder and compare its files with the
gfortran output files in reference/data/exsim (run_check_gfortran, run_fortran/<label>, extreme_fortran/<label>).

A file is compared token by token. Integer tokens must be equal. A real token may differ by a few units of its last printed
digit (the Fortran prints 4 to 7 digits and float64 rounds differently from float32). Series files (two tokens per
line) are also measured as a fraction of the series peak. Nothing here imports the float32-emulation modules.
"""

import contextlib
import io
import os
import shutil
import tempfile
from pathlib import Path

import numpy as np

from exsim.fast import run_exsim_fast
from exsim.params import read_params

DATA = Path(__file__).resolve().parents[3] / "reference" / "data" / "exsim"
VARIANTS = DATA / "run_variants"
SKIP = ("For site",)


def ulp(tok):
    """Value of one unit in the last printed digit of a Fortran-formatted number."""
    if "E" in tok:
        mant, exp = tok.split("E")
        nd = len(mant.split(".")[1]) if "." in mant else 0
        return 10.0 ** (int(exp) - nd)
    if "." in tok:
        return 10.0 ** -len(tok.split(".")[1])
    return 1.0


def tokens(text):
    out = []
    for ln in text.replace("\r\n", "\n").split("\n"):
        t = ln.replace(":", ": ").split()
        if t and not ln.lstrip().startswith(SKIP):
            out.append(t)
    return out


def run_fast(label, src=VARIANTS, threads=1, workdir=None, **kw):
    """Run exsim.fast on src/label.params in a fresh copy of src. Returns (folder, screen text, exception or None)."""
    work = Path(workdir or tempfile.mkdtemp(prefix=f"fast_{label}_"))
    for f in Path(src).glob("*"):
        if f.is_file() and (f.suffix != ".params" or f.name == label + ".params"):
            shutil.copy(f, work / f.name)
    buf = io.StringIO()
    err = None
    cwd = os.getcwd()
    os.chdir(work)
    try:
        with contextlib.redirect_stdout(buf):
            try:
                p = read_params(f"{label}.params")
                run_exsim_fast(p, outdir=".", threads=threads, **kw)
            except Exception as e:  # noqa: BLE001  (the stop cases end in FortranStop)
                err = e
    finally:
        os.chdir(cwd)
    return work, buf.getvalue(), err


def compare_files(got_text, want_text, name, series=False):
    """Compare two files. Returns a dict with the largest differences (in printed units, relative, and fraction of peak) and
    the list of problems (structure or integer differences)."""
    got, want = tokens(got_text), tokens(want_text)
    res = dict(units=0.0, rel=0.0, peak=0.0, problems=[])
    if len(got) != len(want):
        res["problems"].append(f"{name}: {len(got)} lines, Fortran {len(want)}")
        return res
    peak = 0.0
    if series:
        for r in want:
            if len(r) == 2:
                try:
                    peak = max(peak, abs(float(r[1])))
                except ValueError:
                    pass
    for n, (a, b) in enumerate(zip(got, want), 1):
        if len(a) != len(b):
            res["problems"].append(f"{name} line {n}: {a[:5]} / {b[:5]}")
            continue
        for x, y in zip(a, b):
            if x == y:
                continue
            try:
                fx, fy = float(x), float(y)
            except ValueError:
                res["problems"].append(f"{name} line {n}: {x!r} vs {y!r}")
                continue
            if x.lstrip("+-").isdigit() and y.lstrip("+-").isdigit():
                res["problems"].append(f"{name} line {n}: integer {x} vs {y}")
                continue
            d = abs(fx - fy)
            if series and peak and len(a) == 2:  # a sample of the series: measured against the peak, not its own digits
                res["peak"] = max(res["peak"], d / peak)
                continue
            res["units"] = max(res["units"], d / ulp(y))
            if abs(fy) > 0:
                res["rel"] = max(res["rel"], d / abs(fy))
    return res


def kind_of(fname):
    for k in ("_acc_s", "_husid_s", "_psa_fs_s", "_distances_psa", "_hypo_info", "_h_f0", "_times_s", "_parameters"):
        if k in fname:
            return k.strip("_").split("_s")[0] if k.endswith("_s") else k.strip("_")
    return "other"


def compare_dir(work, ref_dir, prefix_strip=None):
    """Compare every output file of the Fortran folder with the one of the same name (modulo the stem) in work.
    Returns {kind: dict(units, rel, peak)} with the maxima over files, and the list of problems."""
    stats, problems = {}, []
    ref_dir = Path(ref_dir)
    ref_files = sorted(f for f in ref_dir.iterdir() if f.name.endswith(".out") and not f.name.endswith("_stage.out"))
    got_files = sorted(f.name for f in Path(work).glob("*.out"))
    want_names = [f.name for f in ref_files]
    if got_files != want_names:
        problems.append(f"files: fast {got_files}, Fortran {want_names}")
    for f in ref_files:
        g = Path(work) / f.name
        if not g.exists():
            continue
        k = kind_of(f.name)
        r = compare_files(g.read_text(), f.read_text(), f.name, series=k in ("acc", "husid"))
        problems += r["problems"]
        s = stats.setdefault(k, dict(units=0.0, rel=0.0, peak=0.0))
        for key in ("units", "rel", "peak"):
            s[key] = max(s[key], r[key])
    return stats, problems
