"""realft, four1 and avgsq_realft against the original Fortran (reference/harness/test_td_fft.for).

The Fortran driver writes, for n = 8 ... 131072, a ran1 series x and its transforms to td_fft.bin.
The port repeats the float32 operations of Numerical Recipes, so equality to float32 rounding is
expected and tested with a tight tolerance (not exact equality, because sin in the twiddle
recurrence comes from a different libm).
"""

import numpy as np
import pytest

from _ref import REF
from smsim.fft import avgsq_realft, four1, realft

NS = [8, 16, 64, 256, 1024, 8192, 131072]


def _load():
    raw = (REF / "td_fft.bin").read_bytes()
    pos, out = 0, []
    for _ in NS:
        n = int(np.frombuffer(raw, dtype="<i4", count=1, offset=pos)[0])
        pos += 4
        arrs = []
        for _k in range(5):
            arrs.append(np.frombuffer(raw, dtype="<f4", count=n, offset=pos))
            pos += 4 * n
        out.append((n, *arrs))
    assert pos == len(raw)
    return out


CASES = _load()


@pytest.mark.parametrize("case", CASES, ids=[str(c[0]) for c in CASES])
def test_fft_matches_fortran(case):
    n, x, fwd, inv, c_fwd, c_inv = case
    for got, want, what in [(realft(x, +1), fwd, "realft +1"), (realft(fwd, -1), inv, "realft -1"),
                            (four1(x, +1), c_fwd, "four1 +1"), (four1(x, -1), c_inv, "four1 -1")]:
        assert got.dtype == np.float32
        scale = np.abs(want).max()
        err = np.abs(got - want).max() / scale
        # float32 rounding is 6e-8; the twiddle values may differ by 1 ulp where libm sin differs
        assert err < 2e-6, f"{what} n={n}: max error {err:.2e} of peak"
        np.testing.assert_allclose(got, want, rtol=1e-5, atol=2e-6 * scale, err_msg=f"{what} n={n}")


@pytest.mark.parametrize("case", CASES, ids=[str(c[0]) for c in CASES])
def test_realft_convention(case):
    """isign = +1 gives the conjugate of numpy rfft; the round trip multiplies by n/2."""
    n, x, fwd, inv, _, _ = case
    ref = np.conj(np.fft.rfft(x.astype(float)))
    got = realft(x, +1).astype(float)
    np.testing.assert_allclose(got[0], ref[0].real, rtol=1e-5, atol=1e-5)
    np.testing.assert_allclose(got[1], ref[-1].real, rtol=1e-5, atol=1e-5)
    scale = np.abs(ref).max()
    np.testing.assert_allclose(got[2::2], ref[1:-1].real, atol=3e-6 * scale)
    np.testing.assert_allclose(got[3::2], ref[1:-1].imag, atol=3e-6 * scale)
    np.testing.assert_allclose(realft(fwd, -1), x * (n / 2), atol=3e-6 * np.abs(x).max() * n / 2)


def test_avgsq_realft_matches_float32_loop():
    n, x, fwd = CASES[-1][0], CASES[-1][1], CASES[-1][2]
    s = np.float32(0.0)  # Fortran loop, in float32
    for j in range(2, n // 2 + 1):
        s = np.float32(np.float32(s + fwd[2 * j - 2] ** 2) + fwd[2 * j - 1] ** 2)
    want = np.float32(s / np.float32(n // 2 - 1))
    assert avgsq_realft(fwd) == want
