"""fork (FORK of td_subs_from_make_file.for) against the Fortran driver test_fas_td_fork.for."""

import numpy as np
import pytest

from _ref import REF
from smsim.fft import fork

NS = [8, 16, 64, 1024, 8192, 65536]


def _load():
    raw = (REF / "fas_td_fork.bin").read_bytes()
    pos, out = 0, []
    for _ in NS:
        n = int(np.frombuffer(raw, dtype="<i4", count=1, offset=pos)[0])
        pos += 4
        arrs = []
        for _k in range(3):
            arrs.append(np.frombuffer(raw, dtype="<c8", count=n, offset=pos))
            pos += 8 * n
        out.append((n, *arrs))
    assert pos == len(raw)
    return out


CASES = _load()


@pytest.mark.parametrize("case", CASES, ids=[str(c[0]) for c in CASES])
def test_fork_matches_fortran(case):
    n, x, minus, plus = case
    for got, want, what in [(fork(x, -1.0), minus, "signi -1"), (fork(x, +1.0), plus, "signi +1")]:
        assert got.dtype == np.complex64
        # equal bit for bit (measured maximum difference 0 for n = 8 ... 65536, both signs): the twiddle factors are the correctly
        # rounded float32 cosine and sine, and the complex products are formed in separate float32 operations. Before, with numpy's
        # float32 cos and sin and a complex64 array product, the difference was up to 9.4e-8 of the peak (tolerance 2e-6).
        np.testing.assert_array_equal(got, want, err_msg=f"{what} n={n}")


@pytest.mark.parametrize("n", [8, 1024])
def test_fork_is_scaled_dft(n):
    rng = np.random.default_rng(1)
    y = rng.standard_normal(n).astype(np.float32)
    got = fork(y.astype(np.complex64), -1.0)
    want = np.fft.fft(y.astype(np.float64)) / np.sqrt(n)
    np.testing.assert_allclose(np.abs(got), np.abs(want), rtol=1e-4, atol=1e-5)
