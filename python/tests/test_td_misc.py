"""Time-domain routines against the original Fortran (reference/harness/test_td_misc.for).

The Fortran driver runs each routine on a synthetic 2000-point accelerogram (dt = 0.01 s) or on
grids of its own inputs. The checks below use rtol 1e-5 (guide default) unless a comment gives
the reason for a different tolerance.
"""

from functools import lru_cache

import numpy as np
import pytest

from _ref import REF, read_name_values
from smsim.oscillator import icmpmx, rd_calc, rdrvaa, rs_calc
from smsim.smcio import default_heads, fortran_es, smc_write
from smsim.timedomain import accsqint, acc2vd, dcdt, rmvtrend
from smsim.util import avg_std, mnmax, mnmaxidx, sort2
from smsim.util import locate
from smsim.window import wind_box, wind_exp

RTOL = 1e-5
DT = np.float32(0.01)


@lru_cache(maxsize=None)
def D():
    return {k: np.array(v, dtype=float) for k, v in read_name_values(REF / "td_misc.txt").items()}


def close(got, want, what="", rtol=RTOL, atol=0.0):
    np.testing.assert_allclose(got, want, rtol=rtol, atol=atol, err_msg=what)


@pytest.mark.parametrize("k,ntaper", [(1, 0), (2, 20), (3, 51)])
def test_wind_box(k, ntaper):
    got = wind_box(np.arange(1, 231), 10, 210, ntaper)
    # the taper values are 0.5 (1 - sin) with sin near 1, where float32 pi gives 1e-7 absolute noise
    close(got, D()[f"wbox_{k}"], atol=2e-7)


@pytest.mark.parametrize("k,eps,eta", [(1, 0.2, 0.05), (2, 0.1, 0.01), (3, 0.05, 0.1)])
def test_wind_exp(k, eps, eta):
    t = -0.5 + 0.0625 * np.arange(80)
    close(wind_exp(t.astype(np.float32), 2.0, eps, eta), D()[f"wexp_{k}"])


def test_mnmax_and_trend_removal():
    y = D()["y"].astype(np.float32)
    v = D()["mnmax"]
    lo, hi = mnmax(y)
    lo2, hi2, imin, imax = mnmaxidx(y)
    assert (lo, hi, lo2, hi2) == tuple(np.float32(v[:4]))
    assert (imin + 1, imax + 1) == (v[4], v[5])  # Fortran indices are 1-based
    close(rmvtrend(y), D()["rmvtrend"], atol=1e-5)
    close(dcdt(y, DT, 1, y.size, False, True), D()["dcdt_trend"], atol=1e-4)


@pytest.mark.parametrize("k", [0, 1])
def test_acc2vd(k):
    y = D()["y"].astype(np.float32)
    acc, vel, dis = acc2vd(y, DT, bool(k), 0.3, -0.2)
    close(acc, D()[f"acc2vd_acc_{k}"], atol=1e-5)
    close(vel, D()[f"acc2vd_vel_{k}"], atol=1e-4)
    close(dis, D()[f"acc2vd_dis_{k}"], atol=1e-4)


@pytest.mark.parametrize("k", [0, 1])
def test_accsqint_and_locate(k):
    y = D()["y"].astype(np.float32)
    asq, acc = accsqint(y, DT, bool(k))
    close(acc, D()[f"accsqint_acc_{k}"], atol=1e-4)
    close(asq, D()[f"accsqint_{k}"], rtol=1e-5)
    amx = asq[-1]
    j = [locate(asq, np.float32(f) * amx) + 1 for f in (0.05, 0.75, 0.95)]
    assert j == list(D()[f"locate_{k}"])


PERIODS = [0.02, 0.05, 0.09, 0.12, 0.5, 1.0, 5.0, 20.0]


@pytest.mark.parametrize("idmp,ic,ip", [(a, b, c) for a in (1, 2) for b in (1, 2) for c in range(1, 9)])
def test_oscillator(idmp, ic, ip):
    y = D()["y"].astype(np.float32)
    damp = 0.05 if idmp == 2 else 0.0
    d0, v0 = (0.0, 0.0) if ic == 1 else (0.01, 0.02)
    v = D()[f"osc_{idmp}_{ic}_{ip}"]
    omega = v[0]  # float32 value Fortran used
    tag = f"damp {damp} ic {ic} T {PERIODS[ip - 1]}"
    rd, rv, aa = rdrvaa(y, omega, damp, DT, d0, v0)
    close([rd, rv, aa], v[1:4], tag + " rdrvaa")
    close(rd_calc(y, omega, damp, DT, d0, v0), v[4], tag + " rd_calc")
    close(rs_calc(y, omega, damp, DT, v0, d0, False), v[5:8], tag + " rs_calc")
    z = rs_calc(y, omega, damp, DT, v0, d0, True)
    close([z[0], z[2]], v[8:10], tag + " rs_calc straight-line")


def test_avg_std_and_sort2():
    d = D()
    v = d["avgstd"]
    data = d["avgstd_data"].astype(np.float32)
    close(avg_std(data, 1), v[0:2])
    close(avg_std(data, 2), v[2:4])
    close(avg_std(data[:1], 1), v[4:6], atol=0)
    arr, brr = sort2(d["sort2_in"].astype(np.float32), np.arange(1.0, 51.0, dtype=np.float32))
    close(arr, d["sort2_arr"])
    assert list(brr) == list(d["sort2_brr"])


@pytest.mark.parametrize("x,w,dd,e,text", [(1.688e-6, 10, 4, 1, " 1.6880E-6"), (-4.7891e-7, 10, 4, 1, "-4.7891E-7"),
                                           (0.0, 10, 4, 1, " 0.0000E+0"), (1.7e38, 15, 6, 2, "   1.700000E+38")])
def test_fortran_es(x, w, dd, e, text):
    assert fortran_es(np.float32(x), w, dd, e) == text


@pytest.mark.parametrize("name,prec,itype,scale,hi", [("std", "standard", 1, 1.0, 1), ("high", "HIGH", 2, -1.0e-3, 2)])
def test_smc_write_identical_to_fortran(name, prec, itype, scale, hi, tmp_path):
    y = D()["y"].astype(np.float32)
    y = (np.float32(scale) * y).astype(np.float32)
    y[9] = 5e-10
    if name == "std":
        y[10], y[11] = -3e-12, 0.0
    ch, ih, rh = default_heads()
    ih[16], ih[15] = 2000, 3
    rh[1] = np.float32(1.0 / np.float64(np.float32(0.01)))
    out = tmp_path / "x.smc"
    smc_write(out, y, ch, itype, ih, rh, ["|", "| test comment line", "|"], prec)
    want = (REF / f"td_smc_{name}.smc").read_text().splitlines()
    got = out.read_text().splitlines()
    assert len(got) == len(want)
    bad = [(i, a, b) for i, (a, b) in enumerate(zip(got, want)) if a != b]
    assert not bad, bad[:3]
