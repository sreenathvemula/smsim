"""Stand-alone random-vibration routines against the original Fortran (reference/harness/test_rv_units.for).

Covers qromb/trapzd/polint (through cl68_numrcl_int and a direct polint call), qmidpnt/midpnt, the DK80
pdf and its integral, get_fup, bt12osc_eval_eq, drms_dex_f and bt12_td_rv_for_pga_or_pgv_f (ENA and WNA
tables, including out-of-range M and R that return ynull).
"""

from functools import lru_cache

import numpy as np
import pytest

from _ref import REF, SMSIM, read_name_values
from smsim.integrate import polint, qmidpnt
from smsim.duration import bt12osc_eval_eq, bt12_td_rv_for_pga_or_pgv_f, drms_dex_f
from smsim.params import read_params
from smsim.peakfactor import cl68_integrand, cl68_numrcl_int, dk80eq2pdf, pf_dk80eq2pdf
from smsim.rv import get_fup
from smsim.constants import TWOPI

# Tolerances: the Fortran reference values have 10 significant digits, so rounding alone gives up to 5e-10 (PRINT). The routines that
# are float64 in Python and float32 in Fortran (qromb, qmidpnt, polint, the BT12 tables) get about 1.5 times the maximum measured
# over their cases (2026-11-28, written after each use). They were 1e-5 before, 1e-4 for the DK80 pdf.
PRINT = 1e-9


@lru_cache(maxsize=None)
def data():
    return {k: np.array(v, dtype=float) for k, v in read_name_values(REF / "rv_units.txt").items()}


@lru_cache(maxsize=None)
def tables():
    p = read_params(REF / "ena_abs_pars.params", tdflag=False)
    return p.bt12ena, p.bt12wna


def keys(prefix):
    return [k for k in data() if k.startswith(prefix)]


@pytest.mark.parametrize("key", keys("cl68_") )
def test_cl68_numrcl_int(key):
    d = data()[key]
    res, zup = cl68_numrcl_int(d[0], d[1], 10.0)
    # qromb stops at 1e-6 relative change, evaluated on float32 integrand values: measured 4.8e-7. zup measured 1.3e-10.
    np.testing.assert_allclose(res, d[2], rtol=7e-7)
    np.testing.assert_allclose(zup, d[3], rtol=PRINT)


@pytest.mark.parametrize("key", keys("cl68zup_"))
def test_cl68_zup_input(key):
    d = data()[key]
    res, zup = cl68_numrcl_int(50.0, 0.9, d[0])
    np.testing.assert_allclose(res, d[1], rtol=4e-7)  # measured 2.3e-7
    np.testing.assert_allclose(zup, d[2], rtol=PRINT)  # measured 1.2e-10


def test_cl68_integrand():
    d = data()["integrand_an50_xi0.9"]
    got = [cl68_integrand(0.5 * k, 0.9, 50.0) for k in range(1, 9)]
    # 1 - exp(y) is quantised at the float32 spacing near 1 (6e-8). Measured 4.1e-10, the print rounding of the reference: the
    # earlier allowance (rtol 1e-5 plus 2.5e-7 absolute for the tail, attributed to the last bit of exp) is not needed.
    np.testing.assert_allclose(got, d, rtol=PRINT)


@pytest.mark.parametrize("key", keys("qmidpnt_"))
def test_qmidpnt(key):
    d = data()[key]
    got = qmidpnt(lambda z: cl68_integrand(z, d[1], d[0]), 0.0, 5.0)
    np.testing.assert_allclose(got, d[2], rtol=4e-7)  # measured 2.5e-7


def test_polint():
    d = data()["polint"]
    f = np.float32
    xa = [f(1.0) / f(4.0) ** i for i in range(5)]
    # Fortran builds the data in REAL; dy is a difference of nearly equal numbers, so use the same data.
    ya = [f(2.0) + f(3.0) * x - f(0.5) * x ** 2 + f(0.1) * x ** 3 + f(0.01) * x ** 4 for x in xa]
    y0, dy0 = polint([float(x) for x in xa], [float(y) for y in ya], 0.0)
    y1, dy1 = polint([float(x) for x in xa], [float(y) for y in ya], 0.3)
    np.testing.assert_allclose([y0, y1], [d[0], d[2]], rtol=6e-8)  # measured 3.7e-8
    # dy is at float32 round-off level of y (about 2e-7), so compare in absolute terms: measured 2.7e-8 (was atol 1e-6).
    np.testing.assert_allclose([dy0, dy1], [d[1], d[3]], rtol=0, atol=4e-8)


@pytest.mark.parametrize("key", keys("pf_"))
def test_pf_dk80eq2pdf(key):
    d = data()[key]
    na, pf = pf_dk80eq2pdf(d[0], d[1], d[2])
    assert na == int(d[3])
    np.testing.assert_allclose(pf, d[4], rtol=PRINT)  # measured 3.7e-10


@pytest.mark.parametrize("key", keys("pdf_"))
def test_dk80eq2pdf(key):
    _, i, j = key.split("_")
    anzs = [1.33, 2.0, 5.0, 20.0, 100.0, 500.0, 3000.0]
    qs = [0.001, 0.05, 0.1, 0.2, 0.5, 0.9, 1.0]
    got = dk80eq2pdf(0.5 * np.arange(1, 13), qs[int(j) - 1], anzs[int(i) - 1])
    # Measured 4.8e-10 (the print rounding of the reference). The earlier allowance of 1e-4 (5e-5 seen) was for last-bit differences
    # of expf and powf amplified by the cancellation in C*dBda - B*dCda; none shows in these 49 cases now.
    np.testing.assert_allclose(got, data()[key], rtol=PRINT, atol=0)


@pytest.mark.parametrize("key", keys("fup_"))
def test_get_fup(key):
    d = data()[key]
    np.testing.assert_allclose(get_fup(d[0], d[1], d[2]), d[3], rtol=PRINT)  # measured 4.3e-10


def test_bt_dims():
    ena, wna = tables()
    assert [ena.nm, ena.nr, wna.nm, wna.nr] == [int(x) for x in data()["bt_dims"]]


@pytest.mark.parametrize("key", keys("evaleq_"))
def test_bt12osc_eval_eq(key):
    i = int(key.split("_")[1])
    aa = 0.1 * i
    got = [bt12osc_eval_eq(0.01 * 10.0 ** (0.5 * k), 0.05, 1.0 + aa, -0.3 * aa, 2.0, 0.5, 0.7, 1.5, 0.4, TWOPI)
           for k in range(1, 8)]
    np.testing.assert_allclose(got, data()[key], rtol=3e-7)  # measured 1.9e-7


@pytest.mark.parametrize("key", keys("drms_"))
def test_drms_dex_f(key):
    d = data()[key]
    iw = int(key.split("_")[1])
    bt = tables()[0 if iw == 1 else 1]
    got = drms_dex_f(d[0], d[1], d[2], d[3], bt, -9.99)
    np.testing.assert_allclose(got, d[4], rtol=5e-7)  # measured 3.1e-7


@pytest.mark.parametrize("key", keys("tdrv_"))
def test_bt12_td_rv(key):
    d = data()[key]
    iw = int(key.split("_")[1])
    bt = tables()[0 if iw == 1 else 1]
    pga = bt12_td_rv_for_pga_or_pgv_f(d[0], d[1], bt.td_rv_pga, bt, -9.99)
    pgv = bt12_td_rv_for_pga_or_pgv_f(d[0], d[1], bt.td_rv_pgv, bt, -9.99)
    np.testing.assert_allclose([pga, pgv], d[2:4], rtol=2.5e-7)  # measured 1.5e-7


def test_range_cases_present():
    """The grid must include both in-range and ynull results, otherwise the out-of-range branch is untested."""
    vals = np.array([v[4] for k, v in data().items() if k.startswith("drms_")])
    null = np.isclose(vals, -9.99, rtol=1e-6)
    assert null.any() and (~null).any()
