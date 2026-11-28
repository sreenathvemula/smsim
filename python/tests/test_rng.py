"""Rng (ran1, gasdev) against the original functions (reference/harness/test_rng.for)."""

import numpy as np
import pytest

from _ref import REF
from smsim.f32math import CRT_AVAILABLE
from smsim.rng import Rng, iseed_from_seed

SEEDS = {1: 123.0, 2: 987.0, 3: 42.9}  # seed 3 checks truncation of a fractional seed


def _load(k):
    """Return (iseed, ran1 values, gasdev values, mixed values) as float32 arrays."""
    sections, cur, iseed = {}, None, None
    for line in (REF / f"rng_{k}.txt").read_text().splitlines():
        if line.startswith("# iseed"):
            iseed = int(line.split()[2])
        elif line.startswith("#"):
            cur = sections.setdefault(line[2:].strip(), [])
        else:
            cur.append(line)
    arr = {n: np.array(v, dtype=np.float32) for n, v in sections.items()}
    return iseed, arr["ran1"], arr["gasdev"], arr["mixed"]


@pytest.mark.parametrize("k", SEEDS)
def test_iseed_from_seed(k):
    assert iseed_from_seed(SEEDS[k]) == _load(k)[0]


@pytest.mark.parametrize("k", SEEDS)
def test_ran1_exact(k):
    iseed, ran, _, _ = _load(k)
    got = Rng(iseed).ran1_array(len(ran))
    assert len(ran) == 20000
    np.testing.assert_array_equal(got, ran)


def _ulp_diff(a, b):
    """Distance in float32 steps between two float32 arrays."""
    def key(x):  # map the float32 bit pattern to an integer that increases with the value
        i = x.view(np.int32).astype(np.int64)
        return np.where(i < 0, -(2**31) - i, i)
    return np.abs(key(a) - key(b))


def _assert_gasdev_close(got, want):
    """Equal to within 2 float32 ulp, and exactly equal for all but about 0.1 percent of values.

    With the C runtime logf (smsim.f32math.CRT_AVAILABLE) the values are equal bit for bit. Otherwise:
    the Fortran exe takes logf from the Windows C runtime (ucrtbase.dll), which does not always
    return the correctly rounded float32 logarithm. Python then rounds the float64 logarithm. They
    make the log differ by 1 ulp in about 0.3 percent of the accept steps. The factor fac then differs by at most 1 ulp, and a deviate (v * fac) by at most 2 ulp (12 to 20 of 20000 differ by 1 ulp and 2 to 6 by 2 ulp) (checked: calling ucrtbase.logf
    reproduces the Fortran values exactly). The log only scales the pair of deviates, and the
    accept/reject test uses rsq, so the sequence of draws is not shifted.
    """
    d = _ulp_diff(got, want)
    if CRT_AVAILABLE:  # Rng.gasdev calls the same logf as the Fortran exe: equal bit for bit (measured maximum 0 ulp)
        assert d.max() == 0
        return
    assert d.max() <= 2
    assert (d > 0).mean() < 0.005


@pytest.mark.parametrize("k", SEEDS)
def test_gasdev_within_2_ulp(k):
    iseed, _, gas, _ = _load(k)
    got = Rng(iseed).gasdev_array(len(gas))
    assert len(gas) == 20000
    _assert_gasdev_close(got, gas)


@pytest.mark.parametrize("k", SEEDS)
def test_gasdev_then_ran1_share_state(k):
    # 1001 gasdev calls leave one Gaussian pending (gset); ran1 then continues the same stream.
    iseed, _, _, mixed = _load(k)
    r = Rng(iseed)
    g = r.gasdev_array(1001)
    u = r.ran1_array(500)
    _assert_gasdev_close(g, mixed[:1001])
    np.testing.assert_array_equal(u, mixed[1001:])  # ran1 stays exact


def test_clock_seed_is_negative():
    assert iseed_from_seed(-999.0, icount=5551234) == -5551234
    assert iseed_from_seed(-999.0) < 0
