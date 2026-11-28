"""The helper routines that the extreme-input runs needed: Fortran arithmetic where Python's differs.

Each one agrees with the smsim routine or the plain Python computation where those are defined, and gives the Fortran
result where they are not. The EXSIM copies of fint, wrap32, log10, exp, power, sqrt, get_npw2 and locate were removed after
a comparison with the smsim functions on NaN, Infinity, the REAL limits, integer overflow and npts <= 0 found no difference;
exsim._f32 now imports them, and the tests below keep the Fortran values they were checked against. yintrf was kept
(see test_yintrf_*) (NaN, Infinity, a table that is not ordered, an integer that leaves the 32-bit range).
The whole-program comparison with the gfortran build is test_exsim_extreme.py.
"""

import numpy as np
import pytest

from exsim import _f32 as fm
from exsim.interp import yintrf
from exsim.response import _coefficients, _peak_displacement, _rdrvaa_loop
from exsim.timeseries import findpeakvalue
from smsim import reff, util
from smsim.oscillator import rdrvaa
from smsim.tdfilter import get_npw2 as smsim_get_npw2

F = np.float32


def test_fint_and_wrap32():
    assert [fm.fint(v) for v in (2.9, -2.9, 0.0, 2147483520.0)] == [2, -2, 0, 2147483520]
    # the x86 conversion gives -2**31 for NaN, Infinity and anything outside the 32-bit range
    assert [fm.fint(v) for v in (np.nan, np.inf, -np.inf, 2147483648.0, -3.0e9, 1.0e38)] == [-2147483648] * 6
    assert fm.wrap32(2147483647 + 1) == -2147483648 and fm.wrap32(-2147483648 - 1) == 2147483647
    assert fm.wrap32(-fm.fint(2147483648.0)) == -2147483648  # iseed of a seed of 2147483648
    assert fm.wrap32(12345) == 12345


def test_get_npw2_equals_smsim_and_gives_zero_below_one():
    for n in list(range(1, 300)) + [511, 512, 513, 1000, 65535, 65536, 65537, 1000000]:
        assert fm.get_npw2(n, 1.0) == smsim_get_npw2(n, 1.0), n
        assert fm.get_npw2(n, -1.0) == smsim_get_npw2(n, -1.0), n
    assert [fm.get_npw2(n, 1.0) for n in (0, -1, -500, -2147483648)] == [0, 0, 0, 0]
    assert fm.get_npw2(2 ** 40, 1.0) == -2147483648  # 2.0**41 is INT of a value beyond the range


def test_log_functions_give_ieee_values():
    with np.errstate(all="ignore"):
        assert fm.log10(F(0.0)) == -np.inf and np.isnan(fm.log10(F(-1.0))) and fm.log10(F(1000.0)) == F(3.0)
        assert fm.log(F(0.0)) == -np.inf and np.isnan(fm.log(F(-2.0)))


def _fortran_locate(xx, x):
    """Literal transcription of the Numerical Recipes locate of exsim_dmb_included_subprograms.for (1-based result)."""
    n = len(xx)
    jl, ju = 0, n + 1
    ascnd = xx[n - 1] >= xx[0]
    while ju - jl > 1:
        jm = (ju + jl) // 2
        if (x >= xx[jm - 1]) == ascnd:
            jl = jm
        else:
            ju = jm
    if x == xx[0]:
        return 1
    if x == xx[n - 1]:
        return n - 1
    return jl


def test_smsim_locate_follows_the_fortran_bisection_for_nan_unsorted_and_equal_tables():
    rng = np.random.default_rng(3)
    tabs = [np.array(t, dtype=F) for t in ([1, 2, 3, 4, 5], [5, 4, 3, 2, 1], [1, 1, 1, 1], [1, np.nan, 3, 4], [np.nan] * 4, [1, 2], [2, 1],
                                           [1, 3, 2, 4], [1, 2, 3, np.inf], [-np.inf, 0, 1], [0, 0], [1, 2, 3, np.nan], [np.nan, 2, 3, 4], [-1, np.nan, np.nan, np.nan])]
    tabs += [np.sort(rng.uniform(0, 100, n)).astype(F)[::s] for n in (3, 7, 16, 50) for s in (1, -1)]
    pts = [0, 1, 1.5, 2, 3, 3.5, 4, 5, 6, -1, np.nan, np.inf, -np.inf, 0.5, 2.5, 50.0]
    for xx in tabs:
        for x in pts:
            assert util.locate(xx, F(x)) + 1 == _fortran_locate(xx, F(x)), (list(xx), x)
        assert np.array_equal(util.locate(xx, np.array(pts, dtype=F)) + 1, [_fortran_locate(xx, F(x)) for x in pts])
    # a table of NaN: every test x >= xx(jm) is false and xx(n) >= xx(1) is false, so the bisection moves jl up to n - 1
    assert util.locate(np.array([-1.0, np.nan, np.nan, np.nan], dtype=F), F(1.0)) + 1 == 4
    # a NaN point: ascending table, x >= xx(jm) false every time, so ju moves down to 1 and j = 0 (out of range)
    assert util.locate(np.arange(5, dtype=F), F(np.nan)) + 1 == 0


def test_f32_functions_are_the_c_runtime_ones_and_take_arrays():
    """exsim._f32 calls the C-runtime functions of smsim.f32math: the array result equals the scalar result element by element
    (NaN, Infinity, denormals, overflow included) and is within 1 ulp of the correctly rounded float64 value."""
    from smsim import f32math
    assert fm.fint is f32math.ifix and fm.wrap32 is f32math.wrap32 and fm.get_npw2 is smsim_get_npw2
    v = np.array([0, -1, 1e-45, 3.4e38, 1e39, np.inf, -np.inf, np.nan, 88, -110, 2.5, 0.3, 1e-20], dtype=F)
    refs = {"sin": np.sin, "cos": np.cos, "atan": np.arctan, "exp": np.exp, "sqrt": np.sqrt, "log10": np.log10, "log": np.log}
    with np.errstate(all="ignore"):
        for name, ref in refs.items():
            got = getattr(fm, name)(v)
            assert got.dtype == F, name
            assert np.array_equal(got, np.array([getattr(fm, name)(x) for x in v], dtype=F), equal_nan=True), name
            assert type(getattr(fm, name)(v[2])) is F
            want = ref(v.astype(np.float64)).astype(F)
            ulp = np.abs(got.view(np.int32).astype(np.int64) - want.view(np.int32).astype(np.int64))
            assert np.all((ulp <= 1) | (np.isnan(got) & np.isnan(want))), name
        grid = fm.power(v[:, None], v[None, :])
        assert grid.dtype == F
        assert np.array_equal(grid, np.array([[fm.power(a, b) for b in v] for a in v], dtype=F), equal_nan=True)


def test_yintrf_equals_smsim_for_ordinary_tables_and_pads_with_zeros_where_smsim_cannot():
    xin = np.array([1.0, 2.0, 4.0, 8.0], dtype=F)
    yin = np.array([5.0, 3.0, 9.0, 1.0], dtype=F)
    for x in (0.5, 1.0, 1.5, 3.0, 8.0, 9.0):
        assert yintrf(x, xin, yin) == reff.yintrf(x, xin, yin)
        assert yintrf(x, xin[::-1].copy(), yin[::-1].copy()) == reff.yintrf(x, xin[::-1].copy(), yin[::-1].copy())
    # xin(n) < xin(1) is false for NaN, so Fortran takes the increasing branch and the part of the table beyond n is zero
    with np.errstate(all="ignore"):
        got = yintrf(1.0, np.array([-1.0, np.nan, np.nan, np.nan], dtype=F), np.array([338.0, np.nan, np.nan, np.nan], dtype=F))
    assert np.isnan(got)
    # why exsim.interp.yintrf was kept: with a NaN table or point j + 1 reaches n, and with j = 0 (x below an unsorted table) the
    # lower knot is xin(0). The EXSIM main program's tables have 500 values, so Fortran reads zeros there. smsim.reff.yintrf has tables
    # of n values: it raises IndexError for j + 1 = n and takes yin[-1] for j = -1.
    nan_tab = np.array([np.nan] * 4, dtype=F)
    with np.errstate(all="ignore"):
        assert np.isnan(yintrf(1.0, nan_tab, np.arange(4, dtype=F)))
        with pytest.raises(IndexError):
            reff.yintrf(1.0, nan_tab, np.arange(4, dtype=F))
        up_nan_last = np.array([1.0, 2.0, 3.0, np.nan], dtype=F)
        assert yintrf(2.5, up_nan_last, np.array([1.0, 11.0, 21.0, 31.0], dtype=F)) == F(2.5)  # j = -1: xin(0) = yin(0) = 0
        assert np.isnan(reff.yintrf(2.5, up_nan_last, np.array([1.0, 11.0, 21.0, 31.0], dtype=F)))


def test_findpeakvalue_ignores_nan_and_keeps_infinity():
    assert findpeakvalue(4, np.array([np.nan, np.nan, np.nan, np.nan], dtype=F)) == 0.0
    assert findpeakvalue(4, np.array([1.0, np.nan, -3.0, 2.0], dtype=F)) == 3.0
    assert findpeakvalue(3, np.array([1.0, -np.inf, 2.0], dtype=F)) == np.inf
    assert findpeakvalue(2, np.array([1.0, 7.0, 99.0], dtype=F)) == 7.0


def test_peak_displacement_equals_rdrvaa_and_the_sample_loop():
    rng = np.random.default_rng(5)
    acc = rng.standard_normal(600).astype(F)
    for omega, damp in ((6.0, 0.05), (60.0, 0.05), (20.0, 0.5), (20.0, 0.0)):
        c = _coefficients(omega, damp, 0.01)
        assert np.all(np.isfinite(c))
        want = rdrvaa(acc, omega, damp, 0.01)[0]
        assert _peak_displacement(acc, omega, damp, 0.01) == want
        assert _rdrvaa_loop(acc, c) == pytest.approx(want, rel=1e-5)  # the loop is the Fortran evaluation order


def test_peak_displacement_gives_the_compiled_fortran_value_for_degenerate_input():
    acc = np.ones(50, dtype=F)
    # omega = 0: 1/0 and 0/0 in the coefficients, every state NaN, so no state is above the peak so far (0)
    assert _peak_displacement(acc, 0.0, 0.05, 0.01) == 0.0
    # damping 100 percent: omd = 0, ss/omd = 0/0
    assert _peak_displacement(acc, 20.0, 1.0, 0.01) == 0.0
    # damping above 100 percent: sqrt of a negative number
    assert _peak_displacement(acc, 20.0, 10.0, 0.01) == 0.0
    # an Infinity in the series is above any peak: the states become Infinity and then NaN
    acc2 = acc.copy()
    acc2[10] = np.inf
    assert _peak_displacement(acc2, 20.0, 0.05, 0.01) == np.inf
