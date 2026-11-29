"""Fast Fortran output editing for the example programs.

`smsim.fortran_io.ffmt` re-parses the interpreted format items for every record and rounds every value through numpy. The
programs write one such record per period, magnitude or distance, and for the random-vibration programs this took more time
than the numerics. This module compiles a format once into a list of closures and applies it to a record with plain Python
string operations. The text is the same as that of `ffmt`, `f_`, `es_` and `i_`:

    ffmt_fast(fmt, *values)   same arguments and same text as `smsim.fortran_io.ffmt`
    f_fast, es_fast, i_fast   same as `f_`, `es_`, `i_`
    ffmt_table(fmt, columns)  one record per row for columns given as arrays (a whole table in one call)

A value or an item that the fast code does not handle (NaN and Infinity, a field that overflows its width, an exponent above 99,
a format with `/`, a backward tab, more or fewer values than descriptors, the E editing without a 1P scale factor) is passed to the
reference function, so the result is always the reference text. `tests/test_fast_fmt.py` compares both on random values and on
the formats of all the example programs.
"""

import functools

import numpy as np

from .. import fortran_io as _io
from ..fortran_io import D, _tokenise

_F32 = np.float32
_R32 = _F32  # np.float32(x) of a Python float is the fastest correctly rounded conversion


def _is_d(v):
    return v.__class__ is D


# ------------------------------------------------------------------------------------------------- one descriptor
def _make_f(w, d):
    spec = f"%{w}.{d}f"
    ref = _io.f_
    refd = _io._fd

    def fn(v):
        x = float(_R32(v)) if v.__class__ is not D else float(v)
        if x - x != 0.0:  # NaN or Infinity
            return ref(w, d, v) if v.__class__ is not D else refd(w, d, v)
        s = spec % x
        if len(s) > w:
            return ref(w, d, v) if v.__class__ is not D else refd(w, d, v)
        return s
    return fn


def _make_es(w, d):
    spec = f"%{w}.{d}E"
    ref = _io.es_
    refd = _io.es_d

    def fn(v):
        x = float(_R32(v)) if v.__class__ is not D else float(v)
        if x - x != 0.0:
            return ref(w, d, v) if v.__class__ is not D else refd(w, d, v)
        s = spec % x
        if len(s) != w or s[-4] != "E":  # wider than the field, or an exponent with three digits
            return ref(w, d, v) if v.__class__ is not D else refd(w, d, v)
        return s
    return fn


def _make_i(w):
    spec = f"%{w}d"
    ref = _io.i_

    def fn(v):
        s = spec % v
        return s if len(s) == w else ref(w, v)
    return fn


def _make_a(w):
    if w is None:
        return str

    def fn(v):
        sv = str(v)
        return sv[:w] if len(sv) >= w else sv.rjust(w)
    return fn


def _make_l(w):
    return lambda v: ("T" if v else "F").rjust(w)


# ------------------------------------------------------------------------------------------------- compiled format
class _Slow(Exception):
    """The format needs the reference implementation."""


def _expand(items, out, scale):
    for it in items:
        k = it[0]
        if k == "grp":
            for _ in range(it[1]):
                _expand(it[2], out, scale)
        elif k in ("x", "t"):
            out.append(it)
        elif k == "p":
            scale[0] = it[1]
        elif k == "/":
            raise _Slow
        else:
            kind, w, d = it
            if kind == "f":
                out.append(("d", "f", w, d))
            elif kind == "es" or (kind == "e" and scale[0] == 1):
                out.append(("d", "es", w, d))
            elif kind == "i":
                out.append(("d", "i", w, d))
            elif kind == "a":
                out.append(("d", "a", w, d))
            elif kind == "l":
                out.append(("d", "l", w, d))
            else:
                raise _Slow  # E without a scale factor


class _Compiled:
    """ops: the per-descriptor closures (always valid). big, fidx, dfidx, total: the one-call form for formats whose fields all
    have a width (f, es, i, a with width): a %-format of the whole record, the positions of the REAL values, the expected length."""

    __slots__ = ("ops", "ndata", "big", "fidx", "kinds", "total", "esidx")

    def __init__(self, fmt):
        flat = []
        _expand(_tokenise(fmt), flat, [0])
        ops = []
        cur = 0  # column of the next character when every field has its width
        parts = []
        kinds = []
        fidx = []
        esidx = []
        simple = True
        for it in flat:
            if it[0] == "x":
                ops.append((0, it[1]))
                parts.append(" " * it[1])
                cur = cur + it[1] if cur is not None else None
            elif it[0] == "t":
                if cur is None:
                    raise _Slow
                if it[1] - 1 < cur:
                    raise _Slow  # backward tab
                ops.append((0, it[1] - 1 - cur))
                parts.append(" " * (it[1] - 1 - cur))
                cur = it[1] - 1
            else:
                _, kind, w, d = it
                fn = {"f": lambda: _make_f(w, d), "es": lambda: _make_es(w, d), "i": lambda: _make_i(w),
                      "a": lambda: _make_a(w), "l": lambda: _make_l(w)}[kind]()
                ops.append((1, fn))
                k = len(kinds)
                kinds.append(kind)
                if kind == "f":
                    parts.append(f"%{w}.{d}f")
                    fidx.append(k)
                elif kind == "es":
                    parts.append(f"%{w}.{d}E")
                    fidx.append(k)
                    esidx.append(k)
                elif kind == "i":
                    parts.append(f"%{w}d")
                elif kind == "a" and w is not None:
                    parts.append(f"%{w}.{w}s")
                else:
                    simple = False
                if kind == "a" and w is None:
                    cur = None
                elif cur is not None:
                    cur += w
        self.ops = tuple(ops)
        self.ndata = len(kinds)
        self.kinds = tuple(kinds)
        self.fidx = tuple(fidx)
        self.esidx = frozenset(esidx)
        self.big = "".join(parts) if simple and cur is not None else None
        self.total = cur  # length of the record when every field has its width (trailing blanks of nX count: removed below)
        if self.big is not None and flat and flat[-1][0] == "x":
            self.big = None  # trailing blanks are not written by ffmt


@functools.lru_cache(maxsize=None)
def _compile(fmt):
    try:
        return _Compiled(fmt)
    except _Slow:
        return None


def ffmt_fast(fmt, *vals):
    """Same text as `smsim.fortran_io.ffmt(fmt, *vals)`."""
    c = _compile(fmt)
    if c is None or len(vals) != c.ndata:
        return _io.ffmt(fmt, *vals)
    if c.big is not None:
        args = list(vals)
        if c.fidx:
            fidx = c.fidx
            arr = np.array([vals[i] for i in fidx], dtype=np.float64)
            r = arr.astype(_F32).astype(np.float64)
            if not np.isfinite(r).all():
                return _io.ffmt(fmt, *vals)
            for i, x in zip(fidx, r.tolist()):
                v = vals[i]
                if v.__class__ is D:  # DOUBLE PRECISION: no rounding to single, and the exponent range of a double
                    x = float(v)
                    if x - x != 0.0 or (i in c.esidx and (abs(x) >= 1e100 or (x != 0.0 and abs(x) < 1e-99))):
                        return _io.ffmt(fmt, *vals)
                args[i] = x
        text = c.big % tuple(args)
        if len(text) == c.total:
            return text
        return _io.ffmt(fmt, *vals)  # a field overflowed its width
    out = []
    pad = 0
    it = iter(vals)
    for kind, a in c.ops:
        if kind == 0:
            pad += a
        else:
            if pad:
                out.append(" " * pad)
                pad = 0
            out.append(a(next(it)))
    return "".join(out)


def f_fast(w, d, x):
    """Same as `smsim.fortran_io.f_`."""
    v = float(_R32(x))
    if v - v != 0.0:
        return _io.f_(w, d, x)
    s = "%*.*f" % (w, d, v)
    return s if len(s) == w else _io.f_(w, d, x)


def es_fast(w, d, x):
    """Same as `smsim.fortran_io.es_`."""
    v = float(_R32(x))
    if v - v != 0.0:
        return _io.es_(w, d, x)
    s = "%*.*E" % (w, d, v)
    return s if len(s) == w and s[-4] == "E" else _io.es_(w, d, x)


def i_fast(w, x, minw=None):
    """Same as `smsim.fortran_io.i_`."""
    if minw is not None:
        return _io.i_(w, x, minw)
    s = "%*d" % (w, int(x))
    return s if len(s) == w else _io.i_(w, x)


# ------------------------------------------------------------------------------------------------- tables
def _col_f(w, d, arr, dbl):
    a = np.asarray(arr, dtype=np.float64)
    if not dbl:
        a = a.astype(_F32).astype(np.float64)
    if not np.isfinite(a).all():
        return None
    spec = f"%{w}.{d}f"
    s = [spec % x for x in a.tolist()]
    return s if max(map(len, s)) == w and min(map(len, s)) == w else None


def _col_es(w, d, arr, dbl):
    a = np.asarray(arr, dtype=np.float64)
    if not dbl:
        a = a.astype(_F32).astype(np.float64)
    if not np.isfinite(a).all():
        return None
    spec = f"%{w}.{d}E"
    s = [spec % x for x in a.tolist()]
    if max(map(len, s)) != w or min(map(len, s)) != w or any(t[-4] != "E" for t in s):
        return None
    return s


def ffmt_table(fmt, columns, dbl=()):
    """The records `ffmt(fmt, row...)` for every row, joined by newlines, with the columns given as arrays.

    fmt is the format of one record (for example one row of a table) and columns holds one array per data descriptor in order.
    dbl lists the positions of the columns that are DOUBLE PRECISION. Columns that fail the fast checks (NaN, overflow) make the
    whole table use `ffmt` row by row.
    """
    c = _compile(fmt)
    n = len(columns[0]) if columns else 0
    if c is not None and c.ndata == len(columns):
        pieces = []
        k = 0
        pad = 0
        ok = True
        descr = []
        for kind, a in c.ops:
            if kind == 0:
                pad += a
                continue
            descr.append((pad, k))
            pad = 0
            k += 1
        # recover (kind, w, d) of each descriptor from the format
        flat = []
        _expand(_tokenise(fmt), flat, [0])
        data = [t for t in flat if t[0] == "d"]
        cols = []
        for (pad, k), (_, kind, w, d) in zip(descr, data):
            col = columns[k]
            isd = k in dbl
            if kind == "f":
                s = _col_f(w, d, col, isd)
            elif kind == "es":
                s = _col_es(w, d, col, isd)
            elif kind == "i":
                s = [("%*d" % (w, v)) for v in np.asarray(col).tolist()]
                if max(map(len, s)) != w:
                    s = None
            else:
                s = [str(v) for v in col]
                if kind == "a" and w is not None:
                    s = [t[:w] if len(t) >= w else t.rjust(w) for t in s]
            if s is None:
                ok = False
                break
            if pad:
                s = [" " * pad + t for t in s]
            cols.append(s)
        if ok:
            return "\n".join(map("".join, zip(*cols)))
    rows = []
    for i in range(n):
        vals = [D(float(col[i])) if j in dbl else col[i] for j, col in enumerate(columns)]
        rows.append(_io.ffmt(fmt, *vals))
    return "\n".join(rows)


# names that use_fast replaces in a module that has them
REPLACEMENTS = {"ffmt": ffmt_fast, "f_": f_fast, "es_": es_fast, "i_": i_fast}


# ------------------------------------------------------------------------------------------------- reading
import re as _re  # noqa: E402

_SIMPLE_REAL = _re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$")
_inf = float("inf")
_strtof_ref = _io.strtof  # kept here: use_fast replaces smsim.fortran_io.strtof


def strtof_fast(text):
    """Same float32 as `smsim.fortran_io.strtof`, for plain decimal tokens without the Fraction arithmetic.

    float(text) is the correctly rounded double of the decimal. Rounding that double to float32 gives the correctly rounded
    float32 unless the double lies exactly on the midpoint of two float32 values (then the decimal may lie on either side).
    That case, any token that is not a plain decimal number, and values near the float32 limits go to the reference.
    """
    if not _SIMPLE_REAL.match(text):
        return _strtof_ref(text)
    x = float(text)
    if x == 0.0 or not (1.2e-38 < abs(x) < 3.3e38):
        return _strtof_ref(text)
    f = _F32(x)
    d = x - float(f)
    if d != 0.0:
        nb = float(np.nextafter(f, _F32(_inf if d > 0 else -_inf)))
        if abs(d) == 0.5 * abs(nb - float(f)):
            return _strtof_ref(text)
    return f


REPLACEMENTS_IO = {"strtof": strtof_fast}
