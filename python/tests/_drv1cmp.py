"""Whole-file, token-by-token comparison of driver outputs (shared by the tests of FAS_DRVR, fas_td_drvr,
gm_td_drvr and tbl_rv_drvr).

Every line must have the same number of tokens as the Fortran line. Tokens that differ as strings must be
numbers whose difference is at most max(rtol * |Fortran value|, print_ulps units of the last printed digit; 1.5 by default).
The timing lines (Date, Time Start, Time Stop, Elapsed time) are skipped.
"""

import math
import shutil
from pathlib import Path

SKIP = ("Date:", "Time Start:", "Time Stop:", "Elapsed time", "Total elapsed time")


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


def keep(text, skip=SKIP):
    return [ln for ln in text.splitlines() if not ln.strip().startswith(skip)]


def compare_text(py_text, ref_text, what, rtol=1e-5, rtol_of=None, skip=SKIP, atol=0.0, print_ulps=1.5):
    """rtol_of(line_no, tok_no, ref_tok, ref_line) may return a relative tolerance for one token.
    atol is an absolute tolerance added to every numeric token (for series that cross zero). print_ulps is the number
    of units of the last printed digit that two tokens may differ by whatever the other tolerances are (1.5 unless given)."""
    g, w = keep(py_text, skip), keep(ref_text, skip)
    assert len(g) == len(w), f"{what}: {len(g)} lines in Python, {len(w)} in Fortran"
    for n, (a, b) in enumerate(zip(g, w), 1):
        ta, tb = a.split(), b.split()
        assert len(ta) == len(tb), f"{what} line {n}: {len(ta)} tokens in Python, {len(tb)} in Fortran\n{a!r}\n{b!r}"
        for k, (x, y) in enumerate(zip(ta, tb)):
            if x == y:
                continue
            try:
                xv, yv = float(x), float(y)
            except ValueError:
                raise AssertionError(f"{what} line {n} token {k}: Python {x!r}, Fortran {y!r}\n{a!r}\n{b!r}")
            rt = rtol if rtol_of is None else (rtol_of(n, k, y, b) or rtol)
            at = atol(n, k, y, b) if callable(atol) else atol
            tol = max(rt * abs(yv) + at, print_ulps * ulp(y))
            assert abs(xv - yv) <= tol and not (math.isnan(xv) != math.isnan(yv)), (
                f"{what} line {n} token {k}: Python {x}, Fortran {y} (tolerance {tol:.3g})\n{a!r}\n{b!r}")


def stage(params_dir, fortran_dir, dest):
    """Copy the params files the Fortran run used into dest, and the two pars files that they name without a folder
    (the Fortran run folder held copies as well, which the harness removed after the run)."""
    for f in Path(params_dir).glob("*.params"):
        shutil.copy(f, dest)
    for f in (Path(params_dir).parent / "smsim_inputs" / "run_ena").glob("*.pars"):
        shutil.copy(f, dest)


def output_names(folder):
    """Names of the files a run left in folder, apart from params and pars files and the screen log."""
    return sorted(p.name for p in Path(folder).iterdir() if p.suffix not in (".params", ".pars") and p.name != "screen.txt")
