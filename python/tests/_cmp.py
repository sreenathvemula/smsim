"""Whole-file token comparison for the summary and column files of the drivers."""

SKIP = ("Date:", "Time Start:", "Time Stop:", "Elapsed time")


def ulp(tok):
    """Value of one unit in the last printed digit of a Fortran-formatted number."""
    if "E" in tok:
        mant, exp = tok.split("E")
        nd = len(mant.split(".")[1]) if "." in mant else 0
        return 10.0 ** (int(exp) - nd)
    if "." in tok:
        return 10.0 ** -len(tok.split(".")[1])
    return 1.0


def keep(text, skip=SKIP):
    """Lines of text without the timing lines (those that start with one of skip after blanks)."""
    return [ln for ln in text.splitlines() if not ln.strip().startswith(skip)]


def compare_text(py_text, ref_text, what, tol=None, skip=SKIP):
    """Compare two texts line by line and token by token, apart from the timing lines.

    Every token must be equal as a string, except where tol(line_no, tok_no, ref_tok) returns a
    number: then a numeric token may differ by that absolute amount (set from the printed precision
    and the quantity). tol returns None for tokens that must match exactly.
    """
    g, w = keep(py_text, skip), keep(ref_text, skip)
    assert len(g) == len(w), f"{what}: {len(g)} lines in Python, {len(w)} in Fortran"
    for n, (a, b) in enumerate(zip(g, w), 1):
        ta, tb = a.split(), b.split()
        assert len(ta) == len(tb), f"{what} line {n}: {len(ta)} tokens in Python, {len(tb)} in Fortran\n{a!r}\n{b!r}"
        for k, (x, y) in enumerate(zip(ta, tb)):
            if x == y:
                continue
            t = None if tol is None else tol(n, k, y)
            if t is not None:
                try:
                    ok = abs(float(x) - float(y)) <= t
                except ValueError:
                    ok = False
                assert ok, f"{what} line {n} token {k}: Python {x}, Fortran {y} (tolerance {t:.3g})\n{a!r}\n{b!r}"
            else:
                raise AssertionError(f"{what} line {n} token {k}: Python {x!r}, Fortran {y!r}\n{a!r}\n{b!r}")
