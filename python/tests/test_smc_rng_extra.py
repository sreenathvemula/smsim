"""SMCWrite with earthquake and station coordinates (distaz branch), SMCRead, and the generators for large
clock-style seeds, against the original (driver: harness/test_closeout.for, modes smc and rngclock).

smc: the Fortran program writes a standard and a HIGH-precision file with real_head(3, 4) = earthquake and
real_head(11, 12) = station coordinates, so SMCWrite computes real_head(17) with distaz. The Python files must be
identical to the Fortran files (every character), then SMCRead is run on them with eight skip and length
combinations (all, a window, headers only, a length beyond the end, a window that rounds in the middle of a
sample, and the HIGH-precision format).

rngclock: seed = -999 means iseed = -abs(SYSTEM_CLOCK count). The count is not reproducible, so the value of the
seed cannot match Fortran. What can be tested is that ran1 and gasdev give the Fortran sequences for seeds of
that kind (large negative integers, including the largest one), and that iseed_from_seed(-999) is such a number.
"""

import numpy as np
import pytest

from _ref import REF
from smsim.rng import Rng, iseed_from_seed
from smsim.smcio import default_heads, smc_read, smc_write

COMM = ["|", "| comment two", "|"]


def lines(name):
    out = {}
    for line in (REF / f"closeout_{name}.txt").read_text().splitlines():
        key, _, rest = line.partition(" ")
        out[key] = rest
    return out


def numbers(text):
    return np.array(text.split(), dtype=float)


def series():
    i = np.arange(1, 41, dtype=np.float32)
    y = np.float32(0.013) * i - np.float32(0.2) + np.float32(0.05) * (i % 5).astype(np.float32)
    y[6] = np.float32(3.0e-10)
    y[29] = np.float32(-0.9)
    return y.astype(np.float32)


@pytest.mark.parametrize("k,precision,itype", [(1, "standard", 1), (2, "HIGH", 3)])
def test_smc_write_with_coordinates_identical_to_fortran(k, precision, itype, tmp_path, capsys):
    ch, ih, rh = default_heads()
    ih[15], ih[16] = 3, 40
    rh[1], rh[2], rh[3], rh[10], rh[11] = 100.0, 34.0, -118.0, 34.5, -117.5
    out = tmp_path / f"eq_{k}.smc"
    ch, ih, rh = smc_write(out, series(), ch, itype, ih, rh, COMM, precision)
    want = REF / f"closeout_smc_eq_{'std' if k == 1 else 'high'}.smc"
    assert out.read_bytes() == want.read_bytes()
    screen = capsys.readouterr().out.splitlines()
    ref_screen = (REF / "closeout_smc_screen.txt").read_text().splitlines()[k - 1]
    assert screen[0].split()[:6] == ref_screen.split()[:6] and screen[0].startswith("  nu_out, Output file name =")
    v = numbers(lines("smc")[f"headers_after_write_{k}"])
    np.testing.assert_allclose([rh[16], rh[28], rh[29], rh[30], rh[31], ih[46]], v, rtol=1e-6)
    assert 70.0 < rh[16] < 75.0  # epicentral distance in km, from distaz


SPECS = {1: ("std", 0.0, -1.0), 2: ("std", 0.05, 0.10), 3: ("std", 0.0, 0.0), 4: ("std", 0.1, 10.0),
         5: ("std", 0.255, 0.105), 6: ("high", 0.05, 0.10), 7: ("high", 0.0, 1.0), 8: ("high", 0.38, -1.0)}


@pytest.mark.parametrize("k", list(SPECS))
def test_smc_read(k):
    which, tskip, tlen = SPECS[k]
    y, ch, ih, rh, comments = smc_read(REF / f"closeout_smc_eq_{which}.smc", tskip, tlen)
    d = lines("smc")
    heads = numbers(d[f"smcread_heads_{k}"])
    np.testing.assert_allclose([ih[15], ih[16], ih[46], rh[1], rh[16], rh[28], rh[29]], heads, rtol=1e-6)
    want_y = numbers(d[f"smcread_y_{k}"])
    n = ih[16]
    assert len(y) == n
    np.testing.assert_allclose(y, want_y[:n], rtol=1e-6, atol=1e-12)
    nskip = int(np.floor(abs(np.float32(tskip) * np.float32(100.0)) + 0.5))
    assert np.all(want_y[n + nskip:] == -777.0)  # beyond the values it read, Fortran leaves the array alone
    assert ch[6][33:50] == d[f"smcread_text7_{k}"]
    assert comments[1][:13] == d[f"smcread_comment2_{k}"]


@pytest.mark.parametrize("k,iseed", [(1, -1234567890), (2, -2147483647), (3, -5), (4, -987654321)])
def test_generators_for_clock_sized_seeds(k, iseed):
    d = lines("rngclock")
    np.testing.assert_array_equal(Rng(iseed).ran1_array(30), np.array(numbers(d[f"ran1_{k}"]), dtype=np.float32))
    got = Rng(iseed).gasdev_array(30)
    want = np.array(numbers(d[f"gasdev_{k}"]), dtype=np.float32)
    np.testing.assert_allclose(got, want, rtol=3e-7, atol=0)  # logf in the Windows runtime, see test_rng.py


def test_clock_seed_is_a_negative_count():
    for count in (1, 123456789, 2147483646):
        assert iseed_from_seed(-999, count) == -count
    s = iseed_from_seed(-999)
    assert -2147483647 <= s < 0
