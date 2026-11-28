"""Run helpers for the whole-program tests of EXSIM_DMB: run the Python program on a variant in a temporary
folder, and compare its files with the files of the Fortran runs (reference/data/exsim/run_fortran/<label>/).
"""

import contextlib
import io
import os
import re
import shutil
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

from exsim.params import read_params
from exsim.simulate import run_exsim

DATA = Path(__file__).resolve().parents[3] / "reference" / "data" / "exsim"
VARIANTS = DATA / "run_variants"
FORTRAN = DATA / "run_fortran"
CASES = [ln.strip() for ln in (Path(__file__).resolve().parents[3] / "reference" / "harness" / "exsim"
                               / "exsim_dmb_run.cases").read_text().split("\n") if ln.strip()]

TIME_LINE = ("For site",)  # the elapsed-time lines of the parameters file


def run_python(label, stages=None, workdir=None):
    """Run the Python program on variants/<label>.params in a fresh folder. Returns (folder, screen text, exception).

    The folder holds a copy of the variants folder (the files the params file names) and the outputs.
    The exception is the FortranStop (or other) that ended the run, or None.
    """
    work = Path(workdir or tempfile.mkdtemp(prefix=f"exsim_{label}_"))
    for f in VARIANTS.glob("*"):
        if f.is_file():
            shutil.copy(f, work / f.name)
    buf = io.StringIO()
    err = None
    cwd = os.getcwd()
    os.chdir(work)
    try:
        with contextlib.redirect_stdout(buf):
            try:
                p = read_params(f"{label}.params")
                run_exsim(p, outdir=".", stages=stages)
            except Exception as e:  # noqa: BLE001  (the stop cases end in FortranStop)
                err = e
    finally:
        os.chdir(cwd)
    return work, buf.getvalue(), err


@lru_cache(maxsize=None)
def python_run(label):
    """Cached run of a label with no stage collection: (folder, screen, exception)."""
    return run_python(label)


def fortran_screen(label):
    """Screen output of the Fortran run without the prompt line."""
    return (FORTRAN / label / "screen.txt").read_text().replace("\r\n", "\n")


def ulp(tok):
    """Value of one unit in the last printed digit of a Fortran-formatted number."""
    if "E" in tok:
        mant, exp = tok.split("E")
        nd = len(mant.split(".")[1]) if "." in mant else 0
        return 10.0 ** (int(exp) - nd)
    if "." in tok:
        return 10.0 ** -len(tok.split(".")[1])
    return 1.0


def tokens(text, skip_prefixes=()):
    """Non-blank lines of text, each as a list of tokens, without the lines that start with a skip prefix."""
    out = []
    for ln in text.replace("\r\n", "\n").split("\n"):
        t = ln.split()
        if not t or ln.lstrip().startswith(skip_prefixes):
            continue
        out.append(t)
    return out


def compare_tokens(got, want, what, tol=None, max_report=8):
    """Compare two token lists line by line. Equal strings pass. A numeric token may differ by tol(line, k, want_tok, line_want)
    (absolute) where tol returns a number; otherwise it must be equal. Returns the largest ratio (difference/printed ulp)
    of the numeric tokens that differed, for reports."""
    assert len(got) == len(want), f"{what}: {len(got)} lines in Python, {len(want)} in Fortran"
    worst = 0.0
    bad = []
    for n, (a, b) in enumerate(zip(got, want), 1):
        if len(a) != len(b):
            bad.append(f"line {n}: {len(a)} tokens in Python, {len(b)} in Fortran: {a[:6]} / {b[:6]}")
            continue
        for k, (x, y) in enumerate(zip(a, b)):
            if x == y:
                continue
            t = None if tol is None else tol(n, k, y, b)
            try:
                d = abs(float(x) - float(y))
            except ValueError:
                d = None
            if t is None or d is None or d > t:
                bad.append(f"line {n} token {k}: Python {x!r}, Fortran {y!r} (tolerance {t})")
            else:
                worst = max(worst, d / ulp(y))
    assert not bad, f"{what}: {len(bad)} differences, first:\n" + "\n".join(bad[:max_report])
    return worst
