"""Non-finite and degenerate arguments of list-directed output, locate, get_npw2 and rs_calc against the originals
(extreme_units_td.for kinds ldreal, locate, npw2 and rs; cases in units_cases.tsv, see test_extreme_units.py).

ld_real writes NaN and Infinity in 16 characters (after the blank that precedes every item). locate follows the bisection of
the Numerical Recipes routine, so NaN and unsorted tables give the Fortran index. get_npw2 returns 0 for npts <= 0
(log of 0 is -Infinity, INT of it is -2147483648 and 2.0**that is 0). rs_calc keeps the peak over the samples that are
not NaN (the Fortran loop replaces the peak only when |y| > peak), and omega 0 or damping >= 1 give NaN, not an exception.
"""

import math

import numpy as np
import pytest

from _extreme import num
from smsim.fortran_io import ld_line
from smsim.oscillator import rs_calc
from smsim.tdfilter import get_npw2
from smsim.util import locate
from test_extreme_units import cases, fortran_lines, fortran_results, ids, same


def test_ld_real_nonfinite_width():
    assert ld_line(np.float32(np.inf)) == " " + "Infinity".rjust(16)
    assert ld_line(np.float32(-np.inf)) == " " + "-Infinity".rjust(16)
    assert ld_line(float("nan")) == " " + "NaN".rjust(16)


def test_ld_real_against_fortran():
    cid = "ldreal_special"
    args = dict(cases("ldreal"))[cid]
    want = [ln for ln in fortran_results()[cid]["out"].splitlines() if ln.strip() and not ln.startswith("Note")]
    got = [ld_line(np.float32(num(a))) for a in args]
    assert got == want


@pytest.mark.parametrize("cid,args", cases("locate"), ids=ids("locate"))
def test_locate_against_fortran(cid, args):
    n = int(args[0])
    xx = [num(a) for a in args[1:1 + n]]
    x = num(args[1 + n])
    assert locate(xx, x) + 1 == int(fortran_lines(cid)["locate"][0])


@pytest.mark.parametrize("cid,args", cases("npw2"), ids=ids("npw2"))
def test_get_npw2_against_fortran(cid, args):
    npts, sg = int(args[0]), float(args[1])
    assert get_npw2(npts, sg) == int(fortran_lines(cid)["npw2"][0])


@pytest.mark.parametrize("cid,args", cases("rs"), ids=ids("rs"))
def test_rs_calc_against_fortran(cid, args):
    om, dm, dt, na = num(args[0]), num(args[1]), num(args[2]), int(args[3])
    acc = [num(a) for a in args[4:4 + na]]
    got = rs_calc(np.array(acc, dtype=np.float32), om, dm, dt)
    want = fortran_lines(cid)["rs"]
    same(got, want, 1e-5, cid, atol=0.0)


def test_f32math_ieee_results():
    """Values gfortran gives for REAL arguments outside the domain (checked with a small Fortran program)."""
    from smsim import f32math as m
    assert math.isnan(m.sqrt(-1.0)) and math.isnan(m.log10(-1.0)) and m.log10(0.0) == -math.inf
    assert m.exp(1000.0) == math.inf and m.exp(-1000.0) == 0.0
    assert math.isnan(m.power(-8.0, 1.0 / 3.0)) and m.power(0.0, -1.0) == math.inf and m.power(-8.0, 2.0) == 64.0
    assert math.isnan(m.sin(math.inf)) and math.isnan(m.acos(2.0))
    assert m.ifix(float("nan")) == -2147483648 and m.ifix(1e10) == -2147483648 and m.ifix(-3.99) == -3
    assert m.wrap32(2147483648) == -2147483648


def test_yintrf_nan_table_uses_not_less_than():
    """Fortran tests .not. (xin(n) < xin(1)), which is true for a NaN end value: the ascending branch is taken."""
    from smsim.reff import yintrf
    xin = [1.0, 2.0, float("nan")]
    assert yintrf(0.5, xin, [10.0, 20.0, 30.0]) == 10.0
