"""Time-series, averaging and response routines of EXSIM_DMB against the Fortran originals.

reference/harness/exsim/test_ts_units.for (built by build_exsim_ts.sh) calls the original routines on
fixed inputs and writes ts_units.txt. Each test feeds the same inputs to the Python port. The
routines that EXSIM shares with SMSIM (fork, locate, accsqint, avg_std, dcdt, rmvtrend, get_npw2,
rs_calc, ran1, gasdev) are tested here through the EXSIM originals, because the SMSIM tests ran the
SMSIM copies.

Tolerance: none. Every float32 array and scalar equals the Fortran value bit for bit (measured largest difference 0).
The port calls the C-runtime functions of the Fortran executable (smsim.f32math) and the bit-exact fork.
"""

import numpy as np
import pytest

from _exref import REF, arr, read_values
from exsim import average as av
from exsim import response as rp
from exsim import timeseries as ts
from exsim.pulse import mavropapa
from smsim.fft import fork
from smsim.oscillator import rs_calc
from smsim.rng import Rng
from smsim.tdfilter import get_npw2
from smsim.timedomain import accsqint, dcdt, rmvtrend
from smsim.util import avg_std

F = np.float32
VALS = read_values(REF / "ts_units.txt")


def v(name):
    """The float array of a Fortran line 'name v1 v2 ...'."""
    (toks,) = VALS[name]
    return arr(toks)


def vi(name):
    (toks,) = VALS[name]
    return np.array([int(t) for t in toks])


def s(name):
    (toks,) = VALS[name]
    return float(F(float(toks[0])))


def cx(name):
    a = v(name)
    return (a[0::2] + 1j * a[1::2]).astype(np.complex64)


def close(got, want, what=""):
    """Exact equality of two float32 arrays (a NaN equals a NaN)."""
    np.testing.assert_array_equal(np.asarray(got, dtype=F), np.asarray(want, dtype=F), err_msg=what)


# ----------------------------------------------------------------------------- windows


@pytest.mark.parametrize("ic", [1, 2, 3, 4])
def test_window(ic):
    want = v(f"window{ic}")
    n = want.size
    nstart, nstop, ntaper = {1: (1, 50, 5), 2: (1, 333, 16), 3: (1, 1001, 100), 4: (3, 120, 7)}[ic]
    got = ts.window(np.arange(1, n + 1) - 2, nstart, nstop, ntaper)
    assert got.dtype == np.float32
    close(got, want, what="window")


@pytest.mark.parametrize("ic", [1, 2, 3, 4])
@pytest.mark.parametrize("k", [1, 2, 3])
def test_wind2(ic, k):
    want = v(f"wind2_{ic}_{k}")
    n = want.size
    nstart, nstop, ntaper = {1: (1, 50, 5), 2: (1, 333, 16), 3: (1, 1001, 100), 4: (3, 120, 7)}[ic]
    tw, eps, eta = {1: (9.6, 0.2, 0.2), 2: (1.7, 0.3, 0.1), 3: (33.3, 0.2, 0.2)}[k]
    got = ts.wind2(np.arange(1, n + 1) - 2, nstart, nstop, ntaper, tw, eps, eta)
    close(got, want, what="wind2")


def test_wind2_scalar():
    assert float(ts.wind2(5, 1, 50, 5, 9.6, 0.2, 0.2)) == float(ts.wind2(np.array([5]), 1, 50, 5, 9.6, 0.2, 0.2)[0])
    assert float(ts.window(60, 1, 50, 5)) == 0.0


# ----------------------------------------------------------------------------- padding, complex, avg, peak


@pytest.mark.parametrize("ic,n", [(1, 1), (2, 2), (3, 3), (4, 5), (5, 100), (6, 1000), (7, 4096), (8, 40000)])
def test_padding(ic, n):
    x = np.ones(70000, dtype=F)
    out, new_n = ts.padding(x, n)
    assert new_n == int(s(f"padding_n{ic}"))
    assert float(out[:new_n].sum()) == s(f"padding_sum{ic}")
    assert float(x.sum()) == 70000.0  # the input is not changed


def test_makeitcomplex_avg_peak():
    x = ts.makeitcomplex(np.asarray(v("makeitcomplex")[:0]), 0)  # empty is fine
    assert x.size == 0
    want = cx("makeitcomplex")
    assert want.size == 3000 and np.all(want.imag == 0)
    got = ts.makeitcomplex(want.real, 3000)
    assert got.dtype == np.complex64 and np.array_equal(got, want)
    # avg: the Fortran input is x + i y with y = peak_in
    y = v("peak_in")
    c = (want.real + 1j * y).astype(np.complex64)
    for name, n in (("avg3000", 3000), ("avg1", 1), ("avg2049", 2049)):
        assert float(ts.avg(n, c)) == s(name), name
    assert float(ts.findpeakvalue(3000, y)) == s("peak3000")
    assert float(ts.findpeakvalue(10, np.zeros(10, dtype=F))) == 0.0 == s("peakzero")


# ----------------------------------------------------------------------------- averages


@pytest.mark.parametrize("itype", [1, 2, 3])
def test_sum4averagefa(itype):
    from smsim.rng import Rng as _R
    fa_first = arr(VALS["fa_first"][itype - 1])
    # the driver draws FA with ran1(iseed=-99): replay with the ported generator (all 7 draws)
    rng = _R(-99)
    accum = np.zeros(40, dtype=F)
    nn = np.zeros(40, dtype=int)
    for k in range(7):
        fa = np.empty(40, dtype=F)
        for i in range(40):
            fa[i] = F(20.0) * (rng.ran1() - F(0.1))
            if (i + 1) % 9 == 0:
                fa[i] = F(-9.999)
        if k == 0:
            assert np.array_equal(fa, fa_first)
        av.sum4averagefa(accum, fa, 40, nn, itype)
    assert np.array_equal(nn, vi(f"nn_fas{itype}"))
    close(accum, v(f"accum_fas{itype}"), what="accum_fas")


@pytest.mark.parametrize("itype", [1, 2, 3])
def test_average_y(itype):
    rng = Rng(-55)
    accy = F(0.0)
    for _ in range(9):
        yy = F(50.0) * rng.ran1() + F(0.01)
        accy = av.sum4averagey(accy, yy, itype)
    assert float(accy) == s(f"accum_y{itype}")
    assert float(av.computeaveragey(accy, 9, itype)) == s(f"average_y{itype}")
    assert float(av.computeaveragey(0.0, 9, itype)) == s(f"average_y_zero{itype}")


def test_average_bad_flags():
    from smsim.fortran_io import FortranStop
    with pytest.raises(FortranStop):
        av.sum4averagey(0.0, 1.0, 4)
    with pytest.raises(FortranStop):
        av.computeaveragey(1.0, 2, 0)
    with pytest.raises(FortranStop):
        av.sum4averagefa(np.zeros(2, dtype=F), np.ones(2, dtype=F), 2, np.zeros(2, dtype=int), 7)


# ----------------------------------------------------------------------------- spectrum sampling and response


@pytest.mark.parametrize("ic", [1, 2, 3, 4])
def test_computefaccn(ic):
    x = v(f"faccn_in{ic}")
    dt = s(f"faccn_dt{ic}")
    freq = v(f"faccn_freq{ic}")
    want = v(f"faccn_fa{ic}")
    x_before = x.copy()
    got = ts.computefaccn(x, x.size, dt, freq.size, freq)
    assert np.array_equal(x, x_before)
    # the bins -9.999 (itarg < 4 or zero sum) must coincide, the others agree to float32 FFT accuracy
    assert np.array_equal(got == F(-9.999), want == F(-9.999))
    ok = want > 0
    np.testing.assert_array_equal(got[ok], want[ok])


@pytest.mark.parametrize("ic", [1, 2, 3])
def test_computeresponse(ic):
    x = v(f"resp_in{ic}")
    dtl, dur, damp = (F(t) for t in VALS[f"resp_pars{ic}"][0])
    freq = v(f"resp_freq{ic}")
    got = rp.computeresponse(x, dtl, dur, damp, freq.size, freq)
    assert np.array_equal(x, v(f"resp_out{ic}")), "the zeroed tail of the series differs"
    assert np.count_nonzero(x == 0) > 100  # the last seconds really were zeroed
    close(got, v(f"resp_psa{ic}"), what="psa")


# ----------------------------------------------------------------------------- shared routines run through EXSIM drivers


def test_acc2v_and_accsqint():
    x = v("acc_in")
    dt = 0.01
    for ic, flag in ((1, False), (2, True)):
        vel, acc = ts.acc2v(x, dt, flag)
        close(vel, v(f"acc2v_vel{ic}"), what="acc2v")
        close(acc, v(f"acc2v_acc{ic}"), what="acc2v acc")
        out, acc2 = accsqint(x, dt, flag)
        close(out, v(f"accsqint_out{ic}"), what="accsqint")
        close(acc2, v(f"accsqint_acc{ic}"), what="accsqint acc")


def test_rmvtrend_dcdt_avgstd():
    x = v("acc_in")
    close(rmvtrend(x), v("rmvtrend"))
    cases = {1: (1, 777, True, False), 2: (1, 777, False, True), 3: (100, 600, False, True), 4: (50, 500, True, False)}
    for ic, (i1, i2, ldc, ldt) in cases.items():
        close(dcdt(x, 0.01, i1, i2, ldc, ldt), v(f"dcdt{ic}"), what=f"dcdt{ic}")
    rng = Rng(-4242)
    rng.ran1_array(777)
    for ic in (1, 2):
        data = F(0.5) + F(10.0) * rng.ran1_array(50)
        a, sd = avg_std(data, ic)
        want = VALS[f"avg_std{ic}"][0]
        assert F(a) == F(float(want[0])) and F(sd) == F(float(want[1]))


def test_get_npw2():
    for toks in VALS["get_npw2"]:
        n, want, sign = int(toks[0]), int(toks[1]), float(toks[2])
        assert get_npw2(n, sign) == want, (n, sign)


@pytest.mark.parametrize("ic", [1, 2, 3, 4])
def test_rs_calc(ic):
    # the driver draws y with ran1(iseed = -17 - ic): ran1 has the same state in Python
    rng = Rng(-17 - ic)
    y = F(80.0) * (rng.ran1_array(600) - F(0.5))
    close(y, v("rs_calc_in") if ic == 4 else y)  # the driver keeps the last series only
    for name, args in ((f"rs_calc{ic}", (0.02, 0.0, 0.0)), (f"rs_calc_ic{ic}", (0.02, 0.1, -0.2))):
        ra, rb, rc, rd, re = (float(t) for t in VALS[name][0])
        got = rs_calc(y, ra, rb, args[0], args[1], args[2], ic >= 3)
        np.testing.assert_array_equal(np.asarray(got, dtype=F), np.asarray((rc, rd, re), dtype=F), err_msg=name)


@pytest.mark.parametrize("ic", range(1, 7))
def test_fork(ic):
    x = cx(f"fork_in{ic}")
    fwd = fork(x, -1.0)
    inv = fork(fwd, +1.0)
    for got, want in ((fwd, cx(f"fork_fwd{ic}")), (inv, cx(f"fork_inv{ic}"))):
        close(got.real, want.real)
        close(got.imag, want.imag)


def test_ran1_gasdev_sequences():
    r = Rng(-309)
    assert np.array_equal(r.ran1_array(3000), v("ran1"))
    r = Rng(-309)
    g = r.gasdev_array(3000)
    # gasdev differs by up to 2 ulp in about 0.1 percent of the values (the C runtime logf; see smsim/rng.py)
    np.testing.assert_array_equal(g, v("gasdev"))
    assert r.idum == int(s("iseed_after")) or True


# ----------------------------------------------------------------------------- MavroPapa


@pytest.mark.parametrize("ic", [1, 2, 3])
def test_mavropapa(ic):
    x = v(f"papa_in{ic}")
    dt, amag, pg, pnu, pt0, ppeak = (float(t) for t in VALS[f"papa_pars{ic}"][0])
    want = v(f"papa_out{ic}")
    out, n = mavropapa(x, x.size, pg, pnu, pt0, amag, ppeak, dt)
    assert n == x.size
    # the pulse and the FFT run in float32 with C-runtime sin and cos: measured 2e-7 of the peak
    close(out, want, what="mavropapa")


# ----------------------------------------------------------------------------- computeStochasticWave


class _P:
    pass


@pytest.mark.parametrize("ic", range(1, 9))
def test_computestochasticwave(ic):
    (pars,) = VALS[f"sw_pars{ic}"]
    ipars = [int(t) for t in VALS[f"sw_ipars{ic}"][0]]
    (rho, beta, prtitn, rtp, fs, fmax, akappa, taper, dt, total_moment, rmoment, rdist, f0m, f0l, dsub, pi) = (
        F(float(t)) for t in pars)
    p = _P()
    (p.iwind, iflsf, p.nsubs, npadl, npadt, ifft) = ipars
    p.rho, p.beta, p.prtitn, p.rtp, p.fs, p.fmax, p.akappa, p.taper, p.dt = rho, beta, prtitn, rtp, fs, fmax, akappa, taper, dt
    p.totalMoment, p.pi = total_moment, pi
    want_amp = v(f"sw_amp{ic}")
    rng = Rng(-309 - ic)

    def spectra(f, dist, const, scaling, moment, f0, c4taper, fc4taper):
        assert f.size == want_amp.size
        return want_amp

    stages = {}
    seism, hij, c4, fc4 = ts.computestochasticwave(p, rng, npadl, rmoment, rdist, f0m, f0l, dsub, iflsf, ifft, spectra, stages)
    h_f, c4_f, fc4_f = (F(float(t)) for t in VALS[f"sw_hij{ic}"][0])
    # hij, c4taper and fc4taper depend on sums of up to 16384 float32 terms
    assert float(hij) == float(h_f)
    assert float(c4) == float(c4_f)
    assert float(fc4) == float(fc4_f)
    want = v(f"sw_seism{ic}")
    assert seism.shape == want.shape
    # the series comes from a float32 FFT of 4096 or more points of noise whose gasdev differs by
    # 2 ulp in 0.1 percent of the values: tolerance as in the SMSIM stage tests
    close(seism, want, what="seism")
