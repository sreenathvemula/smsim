"""Comparison of the files of a fast program with the gfortran files, token by token, with measured differences.

diff_stats(py_text, fortran_text, what, norm=None) returns (rel, ulps):
    ulps  the largest difference of a numeric token in units of its last printed digit (the 'noise' of the printing)
    rel   the largest relative difference |py - fortran| / |fortran| among the tokens that differ by more than 1.001 printed
          units. norm='col' replaces |fortran| by the largest |fortran| value of the same token position in the file: for
          series and Fourier spectra, which cross zero or have deep minima, where a relative difference of one value is not
          meaningful and the error of a record is measured against its peak.
ignore lists (line, token) positions, 1-based line and 0-based token, that are not compared. Lines must be equal in number and in tokens. Tokens that are not numbers must be equal. Lines that hold the date, the clock and
the elapsed time are dropped.
"""

import math

SKIP = ("Date:", "Time Start:", "Time Stop:", "Elapsed time", "Total elapsed time")


def _num(tok):
    try:
        return float(tok.replace("D", "E").replace("d", "e"))
    except ValueError:
        return None


def ulp(tok):
    t = tok.upper()
    if "E" in t:
        mant, exp = t.split("E")
        nd = len(mant.split(".")[1]) if "." in mant else 0
        return 10.0 ** (int(exp) - nd)
    return 10.0 ** -len(t.split(".")[1]) if "." in t else 1.0


def keep(text):
    return [ln for ln in text.splitlines() if not ln.strip().startswith(SKIP)]


def diff_stats(py_text, fo_text, what, norm=None, ignore=()):
    g, w = keep(py_text), keep(fo_text)
    assert len(g) == len(w), f"{what}: {len(g)} lines in Python, {len(w)} in Fortran"
    colmax = {}
    if norm == "col":
        for ln in w:
            for k, t in enumerate(ln.split()):
                v = _num(t)
                if v is not None and math.isfinite(v):
                    colmax[k] = max(colmax.get(k, 0.0), abs(v))
    rel = ulps = 0.0
    for n, (a, b) in enumerate(zip(g, w), 1):
        ta, tb = a.split(), b.split()
        assert len(ta) == len(tb), f"{what} line {n}: token counts differ\n{a}\n{b}"
        for k, (x, y) in enumerate(zip(ta, tb)):
            if x == y or (n, k) in ignore:
                continue
            xv, yv = _num(x), _num(y)
            assert xv is not None and yv is not None, f"{what} line {n}: {x!r} against {y!r}"
            if math.isnan(xv) or math.isnan(yv) or math.isinf(xv) or math.isinf(yv):
                raise AssertionError(f"{what} line {n}: {x!r} against {y!r}")
            d = abs(xv - yv)
            ulps = max(ulps, d / ulp(y))
            if d > 1.001 * ulp(y):
                den = colmax.get(k, 0.0) if norm == "col" else abs(yv)
                rel = max(rel, d / den if den else math.inf)
    return rel, ulps
