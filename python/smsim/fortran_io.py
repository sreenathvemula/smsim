"""Fortran formatted input and output as gfortran does it, for the cases the SMSIM programs use.

Output (REAL values are rounded to float32 before printing, so a printed digit is the one Fortran prints)
    f_(w, d, x), es_(w, d, x), es_d(w, d, x), e_(w, d, x), i_(w, x)   Fw.d, ESw.d (and 1PEw.d), double
                              precision ESw.d, Ew.d and Iw editing of one number
    ld_int, ld_real, ld_str   one item of a list-directed write(unit,*), with its leading blank
    ld_line(*items)           a list-directed record of floats (REAL), ints, bools and strs
    ffmt(format, *values)     write(unit, format) values: nX, Tn, /, A, Aw, Fw.d, ESw.d, Ew.d with 1P,
                              Iw, Lw, repeated groups and format reversion; D(x) marks a DOUBLE PRECISION
Input
    strtof(text)              nearest float32 to a decimal string, as libgfortran reads a REAL
    read_f(text, w, d)        internal read with format Fw.d (the RCF routine of smsim_util_subs.for)
    read_i(text, w)           internal read with format Iw (RCI)
    Records(text), Console(lines)   a text file or standard input read record by record
Stops
    FortranStop and its subclasses, fstop(*lines), fpause(message), error(text)

Floating-point output follows gfortran 16, the compiler of the reference runs.
"""

import functools
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

F32 = np.float32


def f32(x):
    """Round to single precision and return a Python float."""
    return float(F32(x))


# ----------------------------------------------------------------------------- stops


class FortranStop(Exception):
    """A Fortran STOP statement. The message is what the program printed before it stopped."""


StopRun = FortranStop


class FortranValueError(FortranStop, ValueError):
    """A STOP after a message about an invalid option or value."""


class FortranRuntimeError(FortranStop, RuntimeError):
    """A STOP from the error subroutine or after a numerical failure."""


def fstop(*lines, kind=FortranValueError):
    """Write the lines to the screen as Fortran does, then stop by raising kind."""
    for ln in lines:
        print(ln)
    raise kind(chr(10).join(lines))


def fpause(message):
    """Fortran PAUSE 'message': gfortran writes PAUSE and the message to the error unit, then waits for input,
    which a run with no terminal never gets. The port prints the same line to stderr and raises FortranRuntimeError."""
    print("PAUSE " + message, file=sys.stderr)
    raise FortranRuntimeError(message)


def error(text):
    """Write text to the screen and stop. Ports the error subroutine of smsim_util_subs.for."""
    fstop(ld_str(text), kind=FortranRuntimeError)


# ----------------------------------------------------------------------------- numeric output editing


def _nonfinite(w, x):
    """gfortran output of NaN and Infinity in a field of width w, or None if x is finite."""
    if math.isnan(x):
        return "NaN".rjust(w) if w >= 3 else "*" * w
    if math.isinf(x):
        neg = x < 0
        if w >= (9 if neg else 8):
            s = "-Infinity" if neg else "Infinity"
        elif w >= (4 if neg else 3):
            s = "-Inf" if neg else "Inf"
        else:
            return "*" * w
        return s.rjust(w)
    return None


def f_(w, d, x):
    """Fortran Fw.d of a REAL. A leading zero is dropped only when the field is otherwise too narrow."""
    x = f32(x)
    nf = _nonfinite(w, x)
    if nf is not None:
        return nf
    s = f"{x:.{d}f}"
    if len(s) > w and s.startswith("0."):
        s = s[1:]
    elif len(s) > w and s.startswith("-0."):
        s = "-" + s[2:]
    return s.rjust(w) if len(s) <= w else "*" * w


def _fd(w, d, x):
    """Fortran Fw.d of a DOUBLE PRECISION value."""
    s = f"{float(x):.{d}f}"
    if len(s) > w and s.startswith("0."):
        s = s[1:]
    return s.rjust(w) if len(s) <= w else "*" * w


def _es_text(w, d, x):
    nf = _nonfinite(w, x)
    if nf is not None:
        return nf
    mant, exp = f"{x:.{d}E}".split("E")
    s = f"{mant}E{int(exp):+03d}" if abs(int(exp)) <= 99 else f"{mant}{int(exp):+04d}"
    return s.rjust(w) if len(s) <= w else "*" * w


def es_(w, d, x):
    """Fortran ESw.d (and 1PEw.d) of a REAL: d+1 significant digits, mantissa 1 <= m < 10."""
    return _es_text(w, d, f32(x))


def es_d(w, d, x):
    """Fortran ESw.d of a DOUBLE PRECISION value (no rounding to single precision)."""
    return _es_text(w, d, float(x))


def e_(w, d, x):
    """Fortran Ew.d of a REAL (no scale factor): 0.ddd...E+ee, d digits after the point."""
    x = f32(x)
    nf = _nonfinite(w, x)
    if nf is not None:
        return nf
    if x == 0.0:
        mant, ex = "0." + "0" * d, 0
    else:
        m, e = f"{abs(x):.{d - 1}E}".split("E")
        mant, ex = "0." + m.replace(".", ""), int(e) + 1
    sign = "-" if x < 0 else ""
    text = f"{sign}{mant}{ex:+04d}" if abs(ex) > 99 else f"{sign}{mant}E{ex:+03d}"
    return text.rjust(w) if len(text) <= w else "*" * w


def i_(w, x, minw=None):
    """Fortran Iw or Iw.m."""
    s = str(int(x))
    if minw is not None:
        neg = s.startswith("-")
        s = ("-" if neg else "") + s.lstrip("-").rjust(minw, "0")
    return s.rjust(w) if len(s) <= w else "*" * w


def sp(n):
    """n blanks (the nX descriptor)."""
    return " " * n


def at_col(line, col, text):
    """T editing: place text starting at 1-based column col, padding with blanks."""
    line = line.ljust(col - 1)
    return line[:col - 1] + text + line[col - 1 + len(text):]


# ----------------------------------------------------------------------------- list-directed output


def ld_int(i):
    """List-directed INTEGER item: one blank, then the value right-justified in 11 characters."""
    return " " + str(int(i)).rjust(11)


def ld_real(x):
    """List-directed REAL item as gfortran writes it (nine significant digits), with its leading blank.

    0.1 <= |x| < 1e9 and 0 use the F form, right-justified in 12 characters and followed by four blanks
    so that it lines up with the E form. Other values use d.dddddddddE+ee right-justified in 16 characters.
    """
    xf = f32(x)
    nf = _nonfinite(16, xf)  # NaN and Infinity are right-justified in 16 characters, like the E form
    if nf is not None:
        return " " + nf
    if xf == 0.0:
        body = ("-" if math.copysign(1.0, xf) < 0 else "") + "0.00000000"
        return " " + body.rjust(12) + " " * 4
    # The exponent is taken after rounding to nine digits: 9.9999999995 prints as 10.0000000.
    mant, ex = f"{abs(xf):.8e}".split("e")
    e10 = int(ex)
    sign = "-" if xf < 0 else ""
    if -1 <= e10 < 9:
        dec = 9 - (e10 + 1)
        body = sign + f"{abs(xf):.{dec}f}"
        if dec == 0:
            body += "."
        return " " + body.rjust(12) + " " * 4
    body = f"{sign}{mant}E{e10:+03d}" if abs(e10) < 100 else f"{sign}{mant}{e10:+04d}"
    return " " + body.rjust(16)


def ld_str(s):
    """List-directed CHARACTER item: one blank, then the text as is."""
    return " " + s


def ld_line(*items):
    """A list-directed record. float is REAL, int is INTEGER, bool is LOGICAL and str is CHARACTER.

    Every item is preceded by one blank. Returns the line without a line terminator.
    """
    out = []
    for v in items:
        if isinstance(v, (bool, np.bool_)):
            out.append(" T" if v else " F")
        elif isinstance(v, str):
            out.append(ld_str(v))
        elif isinstance(v, (int, np.integer)):
            out.append(ld_int(v))
        else:
            out.append(ld_real(v))
    return "".join(out)


# ----------------------------------------------------------------------------- format-driven output


class D(float):
    """A DOUBLE PRECISION value for ffmt (a plain float or numpy float32 is a REAL, rounded to single precision)."""


@functools.lru_cache(maxsize=None)
def _tokenise(fmt):
    """Parse a Fortran format (with or without the outer parentheses) into a list of items."""
    s = fmt.replace("\n", " ").replace(" ", "").lower()
    pos = 0

    def parse_list():
        nonlocal pos
        items = []
        while pos < len(s):
            c = s[pos]
            if c == ",":
                pos += 1
                continue
            if c == ")":
                pos += 1
                return items
            if c == "/":
                items.append(("/",))
                pos += 1
                continue
            m = re.compile(r"(\d*)\(").match(s, pos)
            if m:
                pos = m.end()
                rep = int(m.group(1)) if m.group(1) else 1
                items.append(("grp", rep, parse_list()))
                continue
            m = re.compile(r"(\d+)p").match(s, pos)
            if m:
                items.append(("p", int(m.group(1))))
                pos = m.end()
                continue
            m = re.compile(r"(\d*)x").match(s, pos)
            if m:
                items.append(("x", int(m.group(1)) if m.group(1) else 1))
                pos = m.end()
                continue
            m = re.compile(r"t(\d+)").match(s, pos)
            if m:
                items.append(("t", int(m.group(1))))
                pos = m.end()
                continue
            m = re.compile(r"(\d*)(es|e|f|i|a|l)(\d*)(?:\.(\d+))?").match(s, pos)
            if not m:
                raise ValueError(f"cannot parse format at {s[pos:]!r}")
            rep = int(m.group(1)) if m.group(1) else 1
            w = int(m.group(3)) if m.group(3) else None
            d = int(m.group(4)) if m.group(4) is not None else None
            for _ in range(rep):
                items.append((m.group(2), w, d))
            pos = m.end()
        return items

    return tuple(parse_list())


def ffmt(fmt, *vals):
    """Apply a Fortran FORMAT to values, as write(unit, '(fmt)') vals. Returns the text (records joined by newline).

    Supports nX, Tn, /, A and Aw, Fw.d, ESw.d, Ew.d with a 1P scale factor, Iw, Lw, and repeated groups.
    Python floats and numpy float32 are REAL (rounded to single precision), D(x) is DOUBLE PRECISION,
    ints are INTEGER, str are CHARACTER. When values remain after the last descriptor the format starts
    over from its last top-level group on a new record, as Fortran does. Output stops at the first data
    descriptor that finds no value, and blanks from nX before it are not written.
    """
    items = _tokenise(fmt)
    vals = list(vals)
    records, rec, cur = [], [], 0
    state = {"scale": 0}

    def put(text):
        nonlocal cur
        while len(rec) < cur:
            rec.append(" ")
        rec[cur:cur + len(text)] = list(text)
        cur += len(text)

    class Done(Exception):
        pass

    def one(kind, w, d):
        if not vals:
            raise Done
        v = vals.pop(0)
        if kind == "a":
            sv = str(v)
            put(sv if w is None else sv[:w] if len(sv) >= w else sv.rjust(w))
        elif kind == "i":
            put(i_(w, v))
        elif kind == "l":
            put(("T" if v else "F").rjust(w))
        elif kind == "f":
            put(_fd(w, d, v) if isinstance(v, D) else f_(w, d, v))
        else:  # es, e (with 1P, e is written as es)
            if isinstance(v, D):
                sv = es_d(w, d, v)
            elif kind == "e" and state["scale"] != 1:
                sv = e_(w, d, v)
            else:
                sv = es_(w, d, v)
            put(sv)

    def run(its):
        nonlocal cur
        for it in its:
            k = it[0]
            if k == "x":
                cur += it[1]
            elif k == "t":
                cur = it[1] - 1
            elif k == "p":
                state["scale"] = it[1]
            elif k == "/":
                records.append("".join(rec))
                rec.clear()
                cur = 0
            elif k == "grp":
                for _ in range(it[1]):
                    run(it[2])
            else:
                one(*it)

    try:
        while True:
            run(items)
            if not vals:
                break
            # reversion: new record, restart at the last top-level group (or the whole format)
            records.append("".join(rec))
            rec.clear()
            cur = 0
            groups = [i for i, it in enumerate(items) if it[0] == "grp"]
            if groups:
                items = items[groups[-1]:]
    except Done:
        pass
    records.append("".join(rec))
    return "\n".join(records)


# ----------------------------------------------------------------------------- input conversion

_REAL_RE = re.compile(r"^[+-]?(\d+\.?\d*|\.\d+)([eEdDqQ][+-]?\d+|[+-]\d+)?$")
# What an Fw.d read accepts (gfortran): the mantissa may be empty ('.', '+', 'e5' all read as 0),
# and inf, infinity, nan are accepted.
_FREAD_RE = re.compile(r"^[+-]?(\d*\.?\d*)([eEdDqQ][+-]?\d+|[+-]\d+)?$")
_NONFINITE_RE = re.compile(r"^([+-]?)(inf|infinity|nan)$", re.I)
_INT_RE = re.compile(r"^[+-]?\d+$")
_SEP = " \t,/"


def strtof(text):
    """Nearest float32 to the decimal string text (Fortran exponent letters d, q accepted).

    The conversion is exact (rational arithmetic), so it does not suffer the double rounding of
    float32(float(text)).
    """
    t = text.strip().lower().replace("d", "e").replace("q", "e")
    m = re.match(r"^([+-]?)(\d*\.?\d*)(?:e([+-]?\d+)|([+-]\d+))?$", t)
    if m is None:
        raise ValueError(f"bad real {text!r}")
    if m.group(2) in ("", "."):
        return F32(-0.0) if m.group(1) == "-" else F32(0.0)
    ex = m.group(3) or m.group(4) or "0"
    if abs(int(ex)) > 400:
        with np.errstate(all="ignore"):
            return F32(float(m.group(1) + m.group(2) + "e" + ex))
    val = Fraction(m.group(2)) * Fraction(10) ** int(ex)
    if m.group(1) == "-":
        val = -val
    try:
        gd = float(val)
    except OverflowError:
        gd = float("-inf") if val < 0 else float("inf")
    with np.errstate(all="ignore"):
        guess = F32(gd)
    if not np.isfinite(guess):
        return guess
    best = guess
    for cand in (np.nextafter(guess, F32(-np.inf)), guess, np.nextafter(guess, F32(np.inf))):
        if not np.isfinite(cand):
            continue
        if abs(Fraction(float(cand)) - val) < abs(Fraction(float(best)) - val):
            best = cand
    return F32(best)


def read_f(text, w=15, d=0):
    """Internal read of text with format Fw.d (blanks ignored, short record padded with blanks).

    Only the first w characters are read. A blank field gives 0.0. A field with no decimal point
    and no exponent has its last d digits as the fraction. Raises ValueError where Fortran raises
    a read error (the err= branch of RCF).
    """
    s = text[:w].replace(" ", "")
    if s == "":
        return F32(0.0)
    nf = _NONFINITE_RE.match(s)
    if nf:
        v = F32(np.nan) if nf.group(2).lower() == "nan" else F32(np.inf)
        return -v if nf.group(1) == "-" else v
    m = _FREAD_RE.match(s)
    if m is None:
        raise ValueError(f"bad real {text!r}")
    if m.group(2):
        # libgfortran accumulates the exponent in a 32-bit int and rejects it when it exceeds 9999
        # after any digit. A wrap to a negative value passes the test and reads as exponent 0
        # (checked on 1e2147483648, an undefined corner).
        e = 0
        for ch in re.sub(r"^[eEdDqQ]?[+-]?", "", m.group(2)):
            e = (10 * e + int(ch) + 2**31) % 2**32 - 2**31
            if e > 9999:
                raise ValueError(f"bad real {text!r}")
        if e < 0:
            s = s[:m.start(2)] + "e0"
    if d > 0 and re.match(r"^[+-]?\d+$", s):
        sign = s[0] if s[0] in "+-" else ""
        digits = s.lstrip("+-").rjust(d + 1, "0")
        s = sign + digits[:-d] + "." + digits[-d:]
    return strtof(s)


def read_i(text, w=12):
    """Internal read of text with format Iw (blanks ignored). Raises ValueError on a bad integer."""
    s = text[:w].replace(" ", "")
    if s == "":
        return 0
    if _INT_RE.match(s) is None or not -2147483648 <= int(s) <= 2147483647:
        raise ValueError(f"bad integer {text!r}")
    return int(s)


def _list_value(tok):
    """float32 of one list-directed real token; ValueError if gfortran would reject it."""
    m = _NONFINITE_RE.match(tok)
    if m:
        if m.group(2).lower() == "nan":
            return float(F32("nan"))
        return float(F32("-inf") if m.group(1) == "-" else F32("inf"))
    if not _REAL_RE.match(tok):
        raise ValueError(tok)
    return float(strtof(tok))


# ----------------------------------------------------------------------------- record-oriented input


class Records:
    """A text file read record by record, with the Fortran operations the SMSIM programs use.

    read_a(width)      read(nu,'(a)') into character*width: the line cut to width, not padded
    read_list(kinds)   read(nu,*) of len(kinds) items; kinds is a string of 'i' (INTEGER), 'f' (REAL
                       float32), 'r' (REAL kept in float64, d exponents accepted) and 'a' (CHARACTER, a
                       blank or comma delimited token). Continues on the next record when a line runs
                       out and ignores the rest of the last record
    read_count_list()  read(nu,*) n, (x(i), i = 1, n): the count and n float32 values over as many records as needed
    read_reals(n)      read(nu,*,iostat=status) (dum(i), i = 1, n), as (max(60, n) values as float32, ok); ok is False
                       where Fortran gives a nonzero status (end of file or a bad token). Null values,
                       r*c repeats and a "/" are honoured
    skip(n)            n times read(nu,*) with no items
    skipcmnt(width)    skipcmnt of smsim_util_subs.for, returns the list of skipped comment lines
    """

    def __init__(self, text="", name="", lines=None):
        self.lines = list(lines) if lines is not None else text.splitlines()
        self.pos = 0
        self.name = name

    @classmethod
    def from_file(cls, path):
        with open(path, "r", errors="replace") as fh:
            return cls(fh.read(), name=str(Path(path)))

    def _where(self):
        return f"{self.name}: " if self.name else ""

    def eof(self):
        return self.pos >= len(self.lines)

    def read_a(self, width):
        if self.pos >= len(self.lines):
            raise EOFError(f"{self._where()}end of file")
        line = self.lines[self.pos]
        self.pos += 1
        return line[:width]

    def skip(self, n=1):
        for _ in range(max(n, 0)):
            if self.pos >= len(self.lines):
                raise EOFError(f"{self._where()}end of file")
            self.pos += 1

    def read_list(self, kinds):
        out = []
        while len(out) < len(kinds):
            if self.pos >= len(self.lines):
                raise EOFError(f"{self._where()}end of file in list-directed read")
            line = self.lines[self.pos]
            self.pos += 1
            toks = [t for t in re.split(r"[ \t,]+", line) if t]
            for t in toks:
                if len(out) == len(kinds):
                    break
                if t.startswith("/"):
                    raise ValueError(f"{self._where()}list-directed read ended by '/' before all items were read")
                rep = 1
                m = re.match(r"^(\d+)\*(.*)$", t)
                if m:
                    rep, t = int(m.group(1)), m.group(2)
                for _ in range(rep):
                    if len(out) == len(kinds):
                        break
                    k = kinds[len(out)]
                    if k == "i":
                        if _INT_RE.match(t) is None:
                            raise ValueError(f"bad integer {t!r} in list-directed read")
                        out.append(int(t))
                    elif k == "f":
                        if _REAL_RE.match(t) is None:
                            raise ValueError(f"bad real {t!r} in list-directed read")
                        out.append(strtof(t))
                    elif k == "r":
                        out.append(float(re.sub("[dD]", "e", t)))
                    else:
                        out.append(t)
        return out

    def read_count_list(self):
        n, out = None, []
        while n is None or len(out) < n:
            if self.pos >= len(self.lines):
                raise EOFError(f"{self._where()}end of file in list-directed read")
            toks = [t for t in re.split(r"[ \t,]+", self.lines[self.pos]) if t]
            self.pos += 1
            for t in toks:
                if n is None:
                    n = int(t)
                elif len(out) < n:
                    out.append(float(strtof(t)))
            if n is not None and n <= 0:
                break
        return n, out

    def read_reals(self, n):
        out = [0.0] * max(60, n)  # dum is zeroed before every read (60 values in Fortran, here as many as needed)
        if n <= 0:  # a READ with an empty list still consumes one record
            if self.pos >= len(self.lines):
                return out, False
            self.pos += 1
            return out, True
        k = 0  # items filled or skipped (null)
        while k < n:
            if self.pos >= len(self.lines):
                return out, False
            line = self.lines[self.pos]
            self.pos += 1
            i, m = 0, len(line)
            while k < n:
                while i < m and line[i] in " \t":
                    i += 1
                if i >= m:
                    break  # record exhausted, continue on the next one
                c = line[i]
                if c == "/":
                    return out, True  # remaining items keep their value
                if c == ",":  # null value
                    i += 1
                    k += 1
                    continue
                j = i
                while j < m and line[j] not in _SEP:
                    j += 1
                tok = line[i:j]
                i = j
                while i < m and line[i] in " \t":
                    i += 1
                if i < m and line[i] == ",":
                    i += 1  # the comma that ends a value
                rep = 1
                if "*" in tok:
                    r, tok = tok.split("*", 1)
                    if not r.isdigit() or int(r) == 0:
                        return out, False
                    rep = int(r)
                try:
                    v = None if tok == "" else _list_value(tok)
                except ValueError:
                    return out, False
                for _ in range(rep):
                    if k >= n:
                        break
                    if v is not None:
                        out[k] = v
                    k += 1
            # the rest of the record is dropped
        return out, True

    def skipcmnt(self, width=80):
        """Skip one line and then lines that start with ! or | (after trimming). Returns the list.

        The buffer is character*80 in Fortran, so lines are cut to 80 characters. A line that does
        not start a comment is left unread (the Fortran backspace). The first line is always taken.
        """
        from .util import trim_c

        comments = []
        while self.pos < len(self.lines):
            buf, nc = trim_c(self.lines[self.pos][:80].ljust(80))
            if buf[:1] in ("!", "|") or len(comments) == 0:
                comments.append(buf[:nc][:width])
                self.pos += 1
            else:
                break
        return comments


class Console(Records):
    """Standard input as Fortran reads it: read(*,'(a)') takes one line, read(*,*) takes items from
    successive lines and drops the rest of the last line it used. Prompts are echoed like write(*,'(a)')."""

    def __init__(self, lines, echo=True):
        super().__init__(lines=[ln.rstrip("\r\n") for ln in lines], name="")
        self.echo = echo

    def prompt(self, text):
        if self.echo:
            print(text)

    at_eof = Records.eof

    def read_line(self):
        if self.pos >= len(self.lines):
            raise EOFError("end of input")
        ln = self.lines[self.pos]
        self.pos += 1
        return ln

    def read_a(self, width):
        """read(*,'(a)') into character*width: truncated or blank-padded to width."""
        return self.read_line()[:width].ljust(width)

    def read_list(self, n):
        """n REAL values (float64) from successive lines."""
        return super().read_list("r" * n)

    def read_ints(self, n):
        return [int(v) for v in self.read_list(n)]
