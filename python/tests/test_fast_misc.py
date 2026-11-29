"""Smaller checks of smsim.fast: the random-number stream, the quadrature convergence, the spectrum chain, the oscillator kernel.

These compare with the bit-exact Python port (smsim.rng.Rng, smsim.spectrum.components, smsim.oscillator.rdrvaa), which was
itself tested against Fortran, and with scipy where the exact answer is known.
"""

import numpy as np
import pytest

from _ref import REF
from smsim.fast import GaussStream, QuadGrid, get_fup, peak_rd, read_params, setup_run
from smsim.fast.spectrum import disp_chain
from smsim.oscillator import rdrvaa
from smsim.rng import Rng, iseed_from_seed
from smsim.spectrum import components

PARAMS = REF / "ena_abs_pars.params"


def test_stream_is_the_fortran_sequence():
    n = 30001
    ref = Rng(iseed_from_seed(123.0)).gasdev_array(n)
    exact = GaussStream(iseed_from_seed(123.0), exact_crt_log=True).gasdev(n)
    assert np.array_equal(exact, ref)
    fast = GaussStream(iseed_from_seed(123.0)).gasdev(n)
    ulp = np.abs(fast.view(np.int32).astype(np.int64) - ref.view(np.int32).astype(np.int64))
    assert ulp.max() <= 2 and (ulp > 0).mean() < 0.005  # the float32 logarithm only


def test_stream_chunks_and_uniform():
    ref = Rng(iseed_from_seed(7.0)).gasdev_array(6000)
    g = GaussStream(iseed_from_seed(7.0), exact_crt_log=True)
    parts = [g.gasdev(k) for k in (1, 2, 999, 3, 4995)]  # odd sizes keep the second deviate of a pair
    assert np.array_equal(np.concatenate(parts), ref)
    assert np.array_equal(GaussStream(iseed_from_seed(5.0)).uniform(500), Rng(iseed_from_seed(5.0)).ran1_array(500))


def test_disp_chain_equals_components():
    p = read_params(PARAMS, tdflag=False)
    run = setup_run(p, 6.0, 30.0, rrup=0.0)
    f = np.logspace(-3, 2.5, 500)
    c = components(f, run)
    want = run.gs.freq_indep_factor
    for v in c.values():
        want = want * v
    np.testing.assert_allclose(disp_chain(f, run), want, rtol=1e-12)


@pytest.mark.parametrize("damp", [0.05, 0.005])
def test_quadrature_converged(damp):
    p = read_params(PARAMS, tdflag=False)
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    run = setup_run(p, 6.0, 30.0, rrup=0.0, iaorins=1, idva=0)
    g = QuadGrid(run, fup)
    assert g.error_estimate() < 1e-9
    assert g.error_estimate(1.0 / np.array([0.03, 0.2, 1.0, 4.0, 12.0]), damp) < 1e-9


def test_oscillator_kernel_equals_nigam_jennings_filter():
    rng = np.random.default_rng(3)
    acc = rng.standard_normal((2, 3000)) * 100
    dt = 0.005
    per = np.array([0.02, 0.1, 0.5, 2.0])
    omega = 2 * np.pi / per
    got = peak_rd(acc, dt, omega, 0.05)
    want = np.array([[rdrvaa(a, w, 0.05, dt)[0] for w in omega] for a in acc])
    np.testing.assert_allclose(got, want, rtol=1e-6)  # the reference rounds its result to float32


def test_smc_series_lines():
    """The numba formatter of the SMC series gives the lines of the reference for ES10.4E1 and ES14.7E1.

    2 million random float32 values over the exponents -9 to 9, every exactly representable tie at five digits (values k / 2^j
    with a sixth digit 5), signs, zero, and the cases that go to the reference (two-digit exponents, NaN, Infinity)."""
    from smsim.fast.smc import series_lines_fast
    from smsim.smcio import series_lines

    rng = np.random.default_rng(11)
    v = (rng.uniform(1.0, 10.0, 2_000_000) * 10.0 ** rng.integers(-9, 9, 2_000_000)) * rng.choice([-1.0, 1.0], 2_000_000)
    v = v.astype(np.float32)
    ties = np.array([1.03125, 0.15625, 2.34375, 103.125, -0.0390625, 12345.5, 1.00005, 9.99995, 99999.5, 0.0, 1e-9, 5e-10],
                    dtype=np.float32)
    # exactly representable values k / 2^j: many have a decimal expansion that ends in 5 at the sixth or ninth digit (exact ties)
    dy = np.ldexp(rng.integers(1, 2 ** 24, 2_000_000).astype(np.float32), -rng.integers(0, 27, 2_000_000)).astype(np.float32)
    dy = dy * rng.choice([-1.0, 1.0], 2_000_000).astype(np.float32)
    for width, dec, per_line, vals in ((10, 4, 8, v), (14, 7, 5, v[:200_000]), (10, 4, 8, ties), (14, 7, 5, ties),
                                       (10, 4, 8, dy), (14, 7, 5, dy[:500_000])):
        got = series_lines_fast(vals, width, dec, per_line)
        want = series_lines(vals, width, dec, per_line)
        assert len(got) == len(want)
        bad = [i for i, (a, b) in enumerate(zip(got, want)) if a != b]
        assert not bad, (width, dec, bad[:3], [got[i] for i in bad[:2]], [want[i] for i in bad[:2]])
    for odd in (np.array([1.0e10, 2.0], dtype=np.float32), np.array([np.nan, 1.0], dtype=np.float32),
                np.array([np.inf, -1.0], dtype=np.float32), np.array([1.0e-12, 3.0], dtype=np.float32), np.zeros(0, dtype=np.float32)):
        assert series_lines_fast(odd, 10, 4, 8) == series_lines(odd, 10, 4, 8)


def test_smc_write_with_the_fast_series(tmp_path):
    """smc_write under use_fast writes the same file as the reference (headers from the reference, series from the kernel)."""
    from smsim.fast.drivers import use_fast
    from smsim.smcio import default_heads, smc_write

    y = (np.random.default_rng(2).standard_normal(1001) * 37.0).astype(np.float32)
    ch, ih, rh = default_heads()
    ih[16], rh[1] = y.size, np.float32(100.0)
    ih[15] = 0
    smc_write(tmp_path / "a.smc", y, ch, 1, ih, rh, [], "standard")
    with use_fast():
        smc_write(tmp_path / "b.smc", y, ch, 1, ih, rh, [], "standard")
        smc_write(tmp_path / "c.smc", y, ch, 1, ih, rh, [], "HIGH")
    assert (tmp_path / "a.smc").read_bytes() == (tmp_path / "b.smc").read_bytes()
    smc_write(tmp_path / "d.smc", y, ch, 1, ih, rh, [], "HIGH")
    assert (tmp_path / "c.smc").read_bytes() == (tmp_path / "d.smc").read_bytes()
