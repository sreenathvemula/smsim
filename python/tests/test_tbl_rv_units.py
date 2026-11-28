"""bjfv1v2f, cubic and spinsf against the Fortran driver reference/harness/test_tbl_rv_units.for.

The Fortran routines work in float32 and the port repeats the float32 operations, so the comparison
uses rtol 1e-5 (spinsf subtracts nearly equal squares near resonance; its worst case is checked at 3e-5).
"""

import numpy as np
import pytest

from _ref import REF
from smsim.site import bjfv1v2f, cubic
from smsim.response import spinsf


def _rows(tag):
    out = []
    for line in (REF / "tbl_rv_units.txt").read_text().splitlines():
        parts = line.split()
        if parts[0] == tag:
            out.append([float(t) for t in parts[1:]])
    return np.array(out)


def test_cubic():
    rows = _rows("cubic")
    pers = np.array([-1.0, 0.0, 0.01, 0.05, 0.1, 0.15, 0.5, 1.0, 1.9, 2.0, 2.5, 5.0, 10.0, 0.099]) + 2.0
    assert len(rows) == len(pers)
    got = [cubic(p) for p in pers]
    np.testing.assert_allclose(got, rows[:, 0], rtol=2e-5, atol=1e-7)


def test_bjfv1v2f():
    rows = _rows("bjf")
    assert len(rows) == 14 * 6
    got = [bjfv1v2f(per, v1, v2) for per, v1, v2, _ in rows]
    np.testing.assert_allclose(got, rows[:, 3], rtol=1e-5)
    # branches: pga value, per < 0.1 uses cubic(0.1), per > 2 uses cubic(2.0), v = 0 gives 1
    assert bjfv1v2f(0.0, 310.0, 760.0) == pytest.approx(10 ** (np.log10(760 / 310) * -0.371), rel=1e-5)
    assert bjfv1v2f(0.05, 310.0, 760.0) == pytest.approx(bjfv1v2f(0.0999, 310.0, 760.0), rel=2e-3)
    assert bjfv1v2f(5.0, 310.0, 760.0) == bjfv1v2f(2.5, 310.0, 760.0)
    assert bjfv1v2f(1.0, 0.0, 760.0) == 1.0 and bjfv1v2f(1.0, 310.0, 0.0) == 1.0


def test_spinsf():
    rows = _rows("spinsf")
    assert len(rows) == 24
    got = [spinsf(*r[:6]) for r in rows]
    np.testing.assert_allclose(got, rows[:, 6], rtol=3e-5)
