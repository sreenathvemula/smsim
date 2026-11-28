"""Small routines and Fortran side effects against the original Fortran (driver: harness/test_closeout.for,
built by build_closeout.sh). Each test names the Fortran routine or behaviour it covers.

misc      spinsf, BJFV1V2F, cubic, mean, trapzd, midpnt, qromb, qmidpnt, sort, sort2 (equal keys in Fortran
          quicksort order), error
q         SAVE cache of q: a second params file read in the same process uses the first file's qt1, st
stress    istress_model with no CASE: stress keeps its previous value (0 at program start)
gsprd     gsprd_freq overwrites r_ref (option 2) and r1_dmb_gsprd (option 1) in COMMON when spect_amp calls it
iaorins5  WWSSN-SP branch of spect_amp, commented out in the Fortran: h = 1 as shipped, h = 17.1 spinsf with
          the lines uncommented in a copy of the source
"""

import numpy as np
import pytest

from _ref import REF, SMSIM
from smsim.fortran_io import FortranStop
from smsim.integrate import midpnt, qmidpnt, qromb, trapzd
from smsim.site import bjfv1v2f, cubic
from smsim.fortran_io import error
from smsim.util import mean
from smsim.response import spinsf
from smsim.params import read_params
from smsim.path import QCache, q
from smsim.source import spect_scale
from smsim.spectrum import gsprd_freq_side_effects, setup_run, spect_amp
from smsim.util import sort, sort2

RTOL = 1e-5


def read_lines(name):
    out = []
    for line in (REF / f"closeout_{name}.txt").read_text().splitlines():
        parts = line.split()
        out.append((parts[0], np.array(parts[1:], dtype=float)))
    return out


def get(name, key):
    return dict(read_lines(name))[key]


FREQS = [0.05, 0.1, 0.3, 0.75, 1.0, 1.7, 3.0, 5.0, 10.0, 20.0]
SPIN_SETS = [(1.0, 0.75, 0.0, 0.49, 1.0), (1.2, 0.8, 0.1, 0.6, 0.9), (1.0, 1.0, 0.5, 0.3, 0.7),
             (0.8, 0.75, 0.0, 0.1, 2.0), (1.0, 0.75, 0.25, 0.49, 1.0)]
PERS = [0.0, 0.05, 0.1, 0.3, 1.0, 2.0, 5.0]
VV = [(760.0, 300.0), (300.0, 760.0), (0.0, 500.0), (500.0, 0.0), (400.0, 400.0)]


@pytest.mark.parametrize("k", range(5))
def test_spinsf(k):
    got = [spinsf(f, *SPIN_SETS[k]) for f in FREQS]
    np.testing.assert_allclose(got, get("misc", f"spinsf_{k + 1}"), rtol=RTOL)


def test_cubic():
    np.testing.assert_allclose([cubic(max(p, 0.1)) for p in PERS], get("misc", "cubic"), rtol=RTOL, atol=1e-6)


@pytest.mark.parametrize("k", range(5))
def test_bjfv1v2f(k):
    got = [bjfv1v2f(p, *VV[k]) for p in PERS]
    np.testing.assert_allclose(got, get("misc", f"bjfv1v2f_{k + 1}"), rtol=RTOL)


def test_mean():
    a = np.array([0.37 * i ** 1.5 - 2.0 * (i % 3) for i in range(1, 13)], dtype=np.float32)
    got = [mean(a, 1, 12), mean(a, 3, 9), mean(a, 5, 5)]
    np.testing.assert_allclose(got, get("misc", "mean"), rtol=RTOL)


def fx(x):
    return np.exp(-x) * np.cos(3.0 * x) + x * x


def fy(x):
    return np.exp(-x) + 1.0 / (1.0 + x * x)


def test_trapzd_levels():
    s, got = 0.0, []
    for n in range(1, 8):
        s = trapzd(fx, 0.0, 2.0, s, n)
        got.append(s)
    np.testing.assert_allclose(got, get("misc", "trapzd"), rtol=RTOL)


def test_midpnt_levels():
    s, got = 0.0, []
    for n in range(1, 7):
        s = midpnt(fx, 0.1, 2.0, s, n)
        got.append(s)
    np.testing.assert_allclose(got, get("misc", "midpnt"), rtol=RTOL)


def test_qromb():
    # qromb stops when successive estimates agree to 1e-6, which float32 sums cannot resolve beyond ~1e-6
    np.testing.assert_allclose([qromb(fx, 0.0, 2.0), qromb(fx, -1.0, 3.0)], get("misc", "qromb"), rtol=5e-6)


def test_qmidpnt():
    np.testing.assert_allclose([qmidpnt(fy, 0.1, 2.0), qmidpnt(fy, 0.5, 4.0)], get("misc", "qmidpnt"), rtol=5e-6)


@pytest.mark.parametrize("n", [1, 2, 3])
def test_sort_and_sort2_with_equal_keys(n):
    nn = 10 * n + 11 * (n - 1)
    i = np.arange(1, nn + 1)
    a = ((i * 37 + 11) % 9 + 0.5 * (i % 2) * (n - 1)).astype(np.float32)
    b = i.astype(np.float32)
    sa, sb = sort2(a, b)
    np.testing.assert_array_equal(sa, get("misc", f"sort2_arr_{n}"))
    np.testing.assert_array_equal(sb, get("misc", f"sort2_brr_{n}"))
    np.testing.assert_array_equal(sort(a), get("misc", f"sort_{n}"))


def test_error_prints_and_stops(capsys):
    with pytest.raises(FortranStop):
        error("some text")
    assert capsys.readouterr().out == " some text\n"


FR_Q = [0.0, 0.05, 0.5, 1.0, 1.5, 3.0, 9.0, 40.0]


def test_q_save_cache_across_params_files():
    p1 = read_params(SMSIM / "run_ena" / "ena.params")
    p2 = read_params(REF / "variants" / "co_q_transition.params")
    cache = QCache()
    np.testing.assert_allclose(q(FR_Q, p1, 5.0, cache), get("q", "q_first_file"), rtol=RTOL)
    got2 = q(FR_Q, p2, 5.0, cache)
    np.testing.assert_allclose(got2, get("q", "q_second_file"), rtol=RTOL)
    # without the cache Python recomputes the transition for the second file: a different Q between ft1 and ft2
    assert not np.allclose(q(FR_Q, p2, 5.0), got2, rtol=1e-3)


def test_q_first_call_with_only_f_zero_does_not_set_the_cache():
    p1 = read_params(SMSIM / "run_ena" / "ena.params")
    cache = QCache()
    q(0.0, p1, 5.0, cache)
    assert not cache.done
    q(2.0, p1, 5.0, cache)
    assert cache.done


def test_stress_without_branch_keeps_previous_value():
    p1 = read_params(SMSIM / "run_ena" / "ena.params")
    p2 = read_params(REF / "variants" / "co_stress5.params")
    valid = get("stress", "valid")
    sc = spect_scale(p1, 5.0)
    np.testing.assert_allclose([sc.stress, sc.fa, sc.fb, sc.am0], valid, rtol=RTOL)
    rows = [v for k, v in read_lines("stress") if k == "nobranch"]
    for im, want in enumerate(rows, 1):
        s2 = spect_scale(p2, 4.0 + im, prev_stress=sc.stress)
        np.testing.assert_allclose([s2.stress, s2.fa, s2.fb, s2.am0], want[:4], rtol=RTOL)
    fresh = [v for k, v in read_lines("stressfresh") if k == "nobranch"]
    for im, want in enumerate(fresh, 1):
        s2 = spect_scale(p2, 4.0 + im)
        np.testing.assert_allclose([s2.stress, s2.fa, s2.fb], want[:3], rtol=RTOL)
        assert s2.stress == 0.0 and s2.fa == 0.0


@pytest.mark.parametrize("opt", [1, 2])
def test_gsprd_freq_overwrites_common(opt):
    p = read_params(REF / "variants" / f"co_gsprd{opt}_rref2.params")
    rows = read_lines(f"gsprd{opt}")
    assert len(rows) == 3
    for im, (_, want) in enumerate(rows, 1):
        run = setup_run(p, 4.0 + im, 20.0, rrup=0.0)
        got = [run.gs.const, run.gs.freq_indep_factor, p.r_ref, p.r1_dmb_gsprd, spect_amp(1.0, run)]
        gsprd_freq_side_effects(run)  # spect_amp does this to COMMON in Fortran (rv.gm_rv and acc_ts call it)
        got += [spect_amp(5.0, run), p.r_ref, p.r1_dmb_gsprd]
        np.testing.assert_allclose(got, want, rtol=RTOL)
    if opt == 2:
        assert p.r_ref == 1.0  # the params file said 2.0


def test_iaorins5_wwssn_sp_branch():
    p = read_params(SMSIM / "run_ena" / "ena.params")
    run = setup_run(p, 6.0, 20.0, rrup=0.0, iaorins=1, idva=2)
    shipped = dict(read_lines("iaorins5_as_shipped"))
    spin = dict(read_lines("iaorins5_spinsf"))
    run5 = setup_run(p, 6.0, 20.0, rrup=0.0, iaorins=5, idva=2)
    f = np.array(FREQS)
    np.testing.assert_allclose(spect_amp(f, run), shipped["amp_iaorins_1"], rtol=RTOL)
    np.testing.assert_allclose(spect_amp(f, run5), shipped["amp_iaorins_5"], rtol=RTOL)  # h = 1 as shipped
    np.testing.assert_allclose(spect_amp(f, run5, spinsf_branch=True), spin["amp_iaorins_5"], rtol=RTOL)
    np.testing.assert_allclose(spect_amp(f, run), spin["amp_iaorins_1"], rtol=RTOL)


def test_rkck_and_rkqs_steps():
    """One Cash-Karp step and three error-controlled steps (a loose, a tight and an unreachable tolerance, the
    last one shrinking the step) of a two-equation system."""
    from smsim.integrate import rkck, rkqs

    def dsys(x, y):
        return np.array([y[1], -y[0] - 0.1 * y[1] + x])

    y0 = np.array([1.0, -0.5])
    x = 0.3
    dydx = dsys(x, y0)
    yout, yerr = rkck(dsys, y0, dydx, x, 0.4)
    # REAL arithmetic in the Fortran order: equal to the 10 printed digits of the reference (measured maximum 8.8e-11; was rtol 1e-4,
    # atol 1e-8 when rkck was float64).
    np.testing.assert_allclose([*yout, *yerr], get("misc", "rkck"), rtol=1e-9, atol=0)
    # Case 3 (eps = 1e-12) is below the float32 round-off of the error estimate: Fortran shrinks the step until noise passes the test
    # (hdid 3.7e-5). The float32 port takes the same steps (the float64 port accepted hdid 1.5e-2 and the case was left out).
    for k, eps in enumerate((1e-2, 1e-6, 1e-12), 1):
        yscal = np.abs(y0) + np.abs(0.4 * dydx) + 1e-30
        ynew, xnew, hdid, hnext = rkqs(dsys, y0, dydx, x, 0.4, eps, yscal)
        want = get("misc", f"rkqs_{k}")
        # measured maxima over the three cases: ynew, xnew, hdid 1.3e-10; hnext 1.7e-10 (was 1e-4 and 2e-3 for hdid, 2e-3 and 1e-2 for hnext)
        np.testing.assert_allclose([*ynew, xnew, hdid], want[:4], rtol=1e-9, atol=0)
        np.testing.assert_allclose(hnext, want[4], rtol=1e-9, atol=0)


def test_trapezoidal_integration():
    from smsim.timedomain import trapezoidal_integration
    i = np.arange(1, 31, dtype=np.float32)
    a = np.float32(0.013) * i - np.float32(0.2) + np.float32(0.05) * (i % 5).astype(np.float32)
    np.testing.assert_allclose(trapezoidal_integration(a, 0.01, 0.5), get("misc", "trapezoidal_integration"),
                               rtol=1e-6, atol=1e-9)


def test_smsimfas():
    """SMSIMFAS: spect_scale, const_am0_gsprd and spect_amp on a frequency array (iaorins 1, idva 2)."""
    from smsim.spectrum import smsimfas
    p = read_params(SMSIM / "run_ena" / "ena.params")
    fr = [0.1 * 1.8 ** k for k in range(12)]
    for im in (1, 2):
        run = setup_run(p, 4.5 + 2.0 * (im - 1), 15.0 + 60.0 * (im - 1), rrup=0.0, iaorins=1, idva=2)
        np.testing.assert_allclose(smsimfas(fr, run), get("smsimfas", f"smsimfas_{im}"), rtol=RTOL)


def test_gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct():
    from smsim.path import delta_gma_nov2011, gsprd_optimal_stafford, gsprd_pwr_dmb
    got = [gsprd_optimal_stafford(5.0 * k ** 2, 4.0 * k ** 2, 1.0, -1.16, 50.0, -0.5) for k in range(1, 7)]
    np.testing.assert_allclose(got, get("misc", "gsprd_optimal_stafford"), rtol=RTOL)
    got = [gsprd_pwr_dmb(f, 30.0, 40.0, -1.0, -1.5, -0.5, 1.0, 4.0) for f in FREQS]
    got += [gsprd_pwr_dmb(f, 60.0, 40.0, -1.0, -1.5, -0.5, 1.0, 4.0) for f in FREQS]
    np.testing.assert_allclose(got, get("misc", "gsprd_pwr_dmb"), rtol=RTOL)
    got = [delta_gma_nov2011(f, 10.0) for f in FREQS] + [delta_gma_nov2011(f, 80.0) for f in FREQS]
    np.testing.assert_allclose(got, get("misc", "delta_gma_nov2011"), rtol=RTOL, atol=1e-7)
