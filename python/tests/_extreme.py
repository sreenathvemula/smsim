"""Shared helpers for the extreme-input parity tests (test_extreme_*.py).

reference/harness/extreme/make_extreme_cases.py writes params files, control files and manifest.tsv, and
build_extreme.sh runs the gfortran build of each original program on every case, leaving the screen output
(screen.txt), the exit status (exit.txt) and the files the program wrote in reference/data/extreme/<program>/<case>/.

run_python(prog, name, tmp) runs the Python driver on the same inputs in a temporary folder, and returns a
Result: how the run ended (returned, stopped with messages, ended with an input error), what it printed, and the
folder with the files it wrote. compare_case checks that outcome and every file against the Fortran case.

Comparison rules. A numeric token may differ by max(rtol*|Fortran value|, 1.5 units of the last printed digit),
with the rtol of the quantity (the same values as the end-to-end tests of that program). NaN, Infinity and
-Infinity must be the same text, a field that overflows (a row of asterisks) must be the same text, and every
other non-numeric token must be identical. A Fortran STOP must be a Python FortranStop with the same message
lines. A gfortran runtime error must be the same kind of error in Python.
"""

import contextlib
import io
import math
import os
import re
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HARNESS = ROOT / "reference" / "harness" / "extreme"
DATA = ROOT / "reference" / "data" / "extreme"
EXAMPLES = ROOT / "python" / "examples"
sys.path.insert(0, str(ROOT / "python"))
sys.path.insert(0, str(EXAMPLES))

from smsim.fortran_io import FortranStop  # noqa: E402
from _paths import ref_bytes, ref_names  # noqa: E402

TIMING = ("Date:", "Time Start:", "Time Stop:", "Elapsed time", "Total elapsed time")
INPUTS = {"x.ctl", "screen.txt", "exit.txt"}


def manifest(prog):
    rows = []
    for ln in (HARNESS / "manifest.tsv").read_text().splitlines():
        p, name, params = ln.split("\t")
        if p == prog:
            rows.append((name, params.split(",")))
    return rows


def names(prog):
    return [n for n, _ in manifest(prog)]


@dataclass
class Fortran:
    exit: int
    screen: str
    files: dict  # name -> bytes

    @property
    def runtime_error(self):
        m = re.search(r"Fortran runtime error: (.*)", self.screen)
        return m.group(1).strip() if m else None

    @property
    def crashed(self):
        """Exit by a signal or by abort (segmentation fault, allocation failure), or killed by the time limit."""
        return self.exit not in (0, 2)


def fortran(prog, name):
    d = DATA / prog / name
    params = dict(manifest(prog))[name]
    files = {n: ref_bytes(d / n) for n in ref_names(d) if n not in INPUTS and n not in params}
    return Fortran(int(d.joinpath("exit.txt").read_text().strip()), d.joinpath("screen.txt").read_text(errors="replace"), files)


@dataclass
class Result:
    kind: str  # "returned", "stop", "eof", "input_error", "other"
    exc: BaseException | None
    stdout: str
    folder: Path
    files: dict = field(default_factory=dict)


def run_python(prog, name, tmp, runner):
    """Copy the case inputs into tmp, run runner(tmp) and classify how it ended."""
    src = DATA / prog / name
    shutil.copy(src / "x.ctl", tmp / "x.ctl")
    for p in dict(manifest(prog))[name]:
        shutil.copy(HARNESS / "params" / p, tmp / p)
    for f in (ROOT / "reference" / "data" / "smsim_inputs" / "run_ena").glob("*.pars"):  # the params files name them without a folder
        shutil.copy(f, tmp / f.name)
    buf = io.StringIO()
    exc = None
    cwd = os.getcwd()
    os.chdir(tmp)
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(io.StringIO()):
            try:
                runner(tmp)
            except FortranStop as e:
                exc = e
            except EOFError as e:
                exc = e
            except Exception as e:  # noqa: BLE001
                exc = e
    finally:
        os.chdir(cwd)
    if exc is not None:
        exc.__traceback__ = None  # the traceback keeps the frames, and with them the open files, alive
    import gc
    gc.collect()  # close the files that the failed run left open, so that they are flushed
    if exc is None:
        kind = "returned"
    elif isinstance(exc, FortranStop):
        kind = "stop"
    elif isinstance(exc, EOFError):
        kind = "eof"
    elif isinstance(exc, ValueError):
        kind = "input_error"
    else:
        kind = "other"
    files = {f.name: f.read_bytes() for f in tmp.iterdir() if f.name not in INPUTS and not f.name.endswith((".params", ".pars"))}
    return Result(kind, exc, buf.getvalue(), tmp, files)


# --------------------------------------------------------------------------------------------------- tokens
def ulp(tok):
    """Value of one unit in the last printed digit of a Fortran-formatted number."""
    t = tok.upper()
    if "E" in t:
        mant, exp = t.split("E")
        nd = len(mant.split(".")[1]) if "." in mant else 0
        return 10.0 ** (int(exp) - nd)
    if "." in t:
        return 10.0 ** -len(t.split(".")[1])
    return 1.0


_EXP3 = re.compile(r"^([+-]?\d*\.?\d+)([+-]\d{3})$")  # Fortran prints 1.234-100 when the exponent has three digits


def num(tok):
    """Float value of a Fortran numeric token, or None. NaN and Infinity give nan and inf."""
    t = tok.replace("D", "E").replace("d", "e")
    m = _EXP3.match(t)
    if m:
        t = m.group(1) + "E" + m.group(2)
    try:
        return float(t)
    except ValueError:
        return None


def tokens_equal(x, y, rtol, atol=0.0, note=None):
    if x == y:
        return True
    if rtol is None:  # exact text required
        return False
    fx, fy = num(x), num(y)
    if fx is None or fy is None:
        return False
    if not (math.isfinite(fx) and math.isfinite(fy)):
        return False  # NaN and Inf only match as the same text
    # integers (no decimal point, no exponent) must be equal
    if not any(c in y.upper() for c in ".E") and not any(c in x.upper() for c in ".E"):
        return False
    if (fx == 0.0) != (fy == 0.0) and abs(fy) > 1e-30 and abs(fx) > 1e-30:
        return False
    tol = max(rtol * abs(fy) + atol, 1.5 * ulp(y))
    return abs(fx - fy) <= tol


def keep(text, skip=TIMING):
    return [ln for ln in text.splitlines() if not ln.strip().startswith(skip)]


def compare_text(py_text, fo_text, what, rtol_of, atol_of=None, skip=TIMING):
    """Line by line, token by token. rtol_of(line_no, k, fortran_tokens) and atol_of(...) give the tolerances."""
    g, w = keep(py_text, skip), keep(fo_text, skip)
    assert len(g) == len(w), f"{what}: {len(g)} lines in Python, {len(w)} in Fortran"
    for n, (a, b) in enumerate(zip(g, w), 1):
        ta, tb = a.split(), b.split()
        assert len(ta) == len(tb), f"{what} line {n}: {len(ta)} tokens in Python, {len(tb)} in Fortran\nPy: {a!r}\nFo: {b!r}"
        for k, (x, y) in enumerate(zip(ta, tb)):
            rt = rtol_of(n, k, tb)
            at = atol_of(n, k, tb) if atol_of else 0.0
            assert tokens_equal(x, y, rt, at), (
                f"{what} line {n} token {k}: Python {x!r}, Fortran {y!r} (rtol {rt}, atol {at})\nPy: {a!r}\nFo: {b!r}")


# --------------------------------------------------------------------------------------------------- messages
# Lines the Fortran programs print that carry no information about the result (prompts, progress, banner).
IGNORE = [
    r"^\*+ SMSIM", r"^\**\s*SMSIM,", r"^Enter name of control file", r"^\+ Patience", r"nu_out, Output file name",
    r"^amag\s+r\s*=", r"^[-+*\d.\s]+$", r"^Note: The following floating-point", r"^Enter ", r"^Compute ", r"^amag:", r"^dist:",
    r"^Computing", r"^\+ Computing", r"^\*+ NOTE \*+", r"^This program uses the", r"^rms-to-peak factor", r"^tl, th, tdiv",
    r"^Rrup:", r"^Patience!", r"^Use standard", r"^Write pga", r"^Enter", r"^Computing displacement", r"^Computing peak",
    r"^\*+ SMSIM", r"^After call get_params",
]
_IGNORE = [re.compile(p) for p in IGNORE]


def message_lines(text):
    """Lines of a screen output that are messages (not prompts, progress or the banner), whitespace collapsed."""
    out = []
    # a_ts_drvr prompts for the control file name without a line feed, so its next message follows on the same line
    text = re.sub(r"Enter name of control file \(cr = a_ts_drvr\.ctl; ctl_brk to quit\):\s*", "", text)
    for ln in text.replace("\r", "\n").splitlines():
        s = " ".join(ln.replace("+ ", "", 1).split()) if ln.startswith("+") else " ".join(ln.split())
        if not s or any(p.search(s) for p in _IGNORE):
            continue
        # a prompt followed by an answer-less line on the same row
        out.append(s)
    return out


def smc_layout(text):
    """(number of lines before the data, number of comment lines) of an smc file in the standard format."""
    lines = text.splitlines()
    ints = [int(lines[11 + i][k:k + 10]) for i in range(6) for k in range(0, 80, 10)]
    return 27 + ints[15], ints[15]


def prep_smc(text):
    """Text of an smc file for compare_text: the date line of the comments left out and the data fields of
    width 10 separated by blanks (a negative value follows its neighbour with no blank in the file).
    Returns the text; the line number of the first data line is smc_layout(text)[0] (the date line is not
    counted, so it is one less)."""
    lines = text.splitlines()
    nhead, _ = smc_layout(text)
    out = []
    for i, ln in enumerate(lines):
        if ln.startswith("|   on "):
            continue
        if i >= nhead:
            ln = " ".join(ln[k:k + 10] for k in range(0, len(ln), 10) if ln[k:k + 10].strip())
        out.append(ln)
    return "\n".join(out)


def same_messages(mp, mf, rtol=1e-5):  # rtol None: equal text
    """Message lines (see message_lines) equal word by word, a number within rtol (REAL against float64 rounding)."""
    if len(mp) != len(mf):
        return False
    for a, b in zip(mp, mf):
        ta, tb = a.split(), b.split()
        if len(ta) != len(tb) or not all(tokens_equal(x, y, rtol) for x, y in zip(ta, tb)):
            return False
    return True
