"""Bit-for-bit comparison of the REAL (float32) computations of the spectrum chain with the Fortran values.

The Fortran driver of test_spect.py (reference/harness/test_spect.for) writes every REAL with es17.9e3, which round-trips
float32. Here the values that the Python code computes with float32 operations in the Fortran order are compared as
float32 numbers, with no tolerance:

  rmod_calc            rmod, f_ff                                     (all nlines and iflag options of the cases)
  spect_scale          am0, stress, fa, fb, am0b_m0                    (numsource 1 to 13, istress_model 1 to 4)
  const_am0_gsprd      const, freq_indep_factor, gsprd, slope
  Spect32              buttrlcf, high_cut_filter, spect_shape, crustal_amp_factor, q, dimin, gsprd_freq and the whole
                       spect_amp at 100 frequencies (iaorins 1 with idva 0, 1, 2, iaorins 2 with idva 0, 2, and iaorins 3
                       and 4, Wood-Anderson and WWSSN-SP from complex poles and zeros)

powf, expf, logf, log10f, cosf, tanhf and coshf are called in the C runtime that the Fortran executable uses
(smsim.f32math, through ctypes), so a last-bit error of that library is reproduced. Without that library
(SMSIM_NO_CRT set, or no C library found) the functions round a float64 result once to float32, and the cases whose C
runtime result is one ulp away from the correctly rounded one differ by one ulp. The test then allows 1 ulp.
"""

import dataclasses

import numpy as np
import pytest

from smsim import f32math
from smsim.f32math import CRT_AVAILABLE
from smsim.path import GsprdConst, const_am0_gsprd, rmod_calc
from smsim.source import spect_scale
from smsim.spect32 import Spect32
from smsim.spectrum import setup_run
from test_spect import LABELS, each_mr, load

F = np.float32
MAX_ULP = 0 if CRT_AVAILABLE else 1


def ulps(got, want):
    """Distance in float32 steps (0 for equal values, equal infinities and two NaN)."""
    got, want = np.atleast_1d(F(got)), np.atleast_1d(F(want))
    bad = np.isnan(got) != np.isnan(want)
    same = (got == want) | (np.isnan(got) & np.isnan(want))
    d = np.abs(got.view(np.int32).astype(np.int64) - want.view(np.int32).astype(np.int64))
    return np.where(bad, 1 << 30, np.where(same, 0, d))


def check(got, want, what):
    u = ulps(got, want)
    assert u.max() <= MAX_ULP, f"{what}: {int(u.max())} ulp, got {np.atleast_1d(got)[u.argmax()]!r} want {np.atleast_1d(want)[u.argmax()]!r}"


@pytest.mark.parametrize("label", LABELS)
def test_rmod_calc_exact(label):
    p, d = load(label)
    for im, ir, m, s in each_mr(d):
        rmod, f_ff = rmod_calc(s[1], m, p)
        check(f_ff, s[3], f"{label} f_ff M{m} ir{ir}")
        check(rmod, s[2], f"{label} rmod M{m} ir{ir}")


@pytest.mark.parametrize("label", LABELS)
def test_spect_scale_exact(label):
    p, d = load(label)
    for im, ir, m, s in each_mr(d):
        sc = spect_scale(p, m)
        for name, got, want in (("am0", sc.am0, s[4]), ("stress", sc.stress, s[5]), ("fa", sc.fa, s[6]),
                                ("fb", sc.fb, s[7]), ("am0b_m0", sc.am0b_m0, s[8])):
            check(got, want, f"{label} {name} M{m}")


@pytest.mark.parametrize("label", LABELS)
def test_const_am0_gsprd_exact(label):
    p, d = load(label)
    for im, ir, m, s in each_mr(d):
        gs = const_am0_gsprd(p, s[4], m, s[2], s[1])  # Fortran am0, rmod, rrup
        for name, got, want in (("const", gs.const, s[11]), ("freq_indep_factor", gs.freq_indep_factor, s[12]),
                                ("gsprd", gs.gsprd, s[13]), ("slope", gs.slope, s[14])):
            check(got, want, f"{label} {name} M{m} ir{ir}")


def fortran_run(p, m, s, iaorins=1, idva=2, fosc=0.0, damp=0.0):
    """RunState with the Fortran values of rmod, rrup, am0, stress, fa, fb, am0b_m0 and freq_indep_factor."""
    run = setup_run(p, m, s[1])
    sc = dataclasses.replace(run.scale, am0=s[4], fa=s[6], fb=s[7], am0b_m0=s[8], stress=s[5])
    gs = GsprdConst(s[11], s[12], s[13], s[14])
    return dataclasses.replace(run, scale=sc, gs=gs, rmod=s[2], rrup=s[1], iaorins=iaorins, idva=idva, fosc=fosc,
                               damp=damp)


@pytest.mark.parametrize("label", LABELS)
def test_spect32_factors_and_amp_exact(label):
    p, d = load(label)
    freqs = d["freqs"]
    for im, ir, m, s in each_mr(d):
        S = Spect32(fortran_run(p, m, s))
        got = {k: [] for k in ("butt", "hcut", "shape", "crust", "dimin", "q", "gsf", "amp")}
        for f in freqs:
            fc = S.factors(f)
            got["butt"].append(fc["buttrlcf"])
            got["hcut"].append(fc["high_cut_filter"])
            got["shape"].append(fc["spect_shape"])
            got["crust"].append(fc["crustal_amp_factor"])
            got["dimin"].append(fc["dimin"])
            got["gsf"].append(fc["gsprd_freq"])
            got["q"].append(S.q(F(f)))
            got["amp"].append(S(f))
        for k, v in got.items():
            check(np.array(v, dtype=np.float32), d[f"{k}_{im}_{ir}"], f"{label} {k} M{m} ir{ir}")


@pytest.mark.parametrize("label", LABELS)
def test_spect32_instrument_options_exact(label):
    """iaorins 1 with idva 0 and 1 and the oscillator (iaorins 2, fosc 1 Hz, damping 0.05) with idva 0 and 2, at M 6 and 20 km."""
    p, d = load(label)
    s = d["scal_3_3"]
    freqs = d["freqs"]
    for iaorins, idvas, key in ((1, (0, 1), "amp_i1_d{}"), (2, (0, 2), "amp_i2_d{}")):
        for idva in idvas:
            run = fortran_run(p, 6.0, s, iaorins=iaorins, idva=idva, fosc=1.0, damp=0.05)
            S = Spect32(run)
            got = np.array([S(f) for f in freqs], dtype=np.float32)
            check(got, d[key.format(idva)], f"{label} {key.format(idva)}")
    for iaorins in (3, 4):  # complex REAL arithmetic: libgcc __powisc2, Smith division, hypot
        S = Spect32(fortran_run(p, 6.0, s, iaorins=iaorins, idva=2))
        check(np.array([S(f) for f in freqs], dtype=np.float32), d[f"amp_i{iaorins}"], f"{label} amp_i{iaorins}")


# ----------------------------------------------------------------------------------------------------- array versions
SPECIAL = np.array([0.0, -0.0, 1e-40, 1e-30, 1e-3, 0.5, 1.0, 1.0000001, 2.0, 10.0, 1e3, 1e30, 3e38, np.inf, -1.0, -np.inf,
                    np.nan], dtype=np.float32)


@pytest.mark.parametrize("name", ["powf", "expf", "logf", "log10f", "cosf", "sinf", "atanf"])
def test_array_c_functions_equal_scalar(name):
    """f32math.v<name> equals the scalar C-runtime function element by element: random arguments (the near-midpoint
    elements go to the C library) and the special values."""
    rng = np.random.default_rng(12345)
    n = 60000
    x = (10.0 ** rng.uniform(-6, 6, n)).astype(np.float32)
    if name == "powf":
        y = rng.uniform(-10, 10, n).astype(np.float32)
        y[: n // 3] = rng.choice(np.array([0.25, 0.75, 2, 4, 8, 1.3, 0.5, -0.2], dtype=np.float32), n // 3)
        got, want = f32math.vpowf(x, y), np.array([f32math.powf(a, b) for a, b in zip(x, y)], dtype=np.float32)
        a, b = np.meshgrid(SPECIAL, SPECIAL)
        sp_got = f32math.vpowf(a.ravel(), b.ravel())
        sp_want = np.array([f32math.powf(u, v) for u, v in zip(a.ravel(), b.ravel())], dtype=np.float32)
    else:
        arg = {"expf": rng.uniform(-90, 80, n), "cosf": rng.uniform(-8, 8, n), "sinf": rng.uniform(-8, 8, n),
               "atanf": rng.uniform(-50, 50, n)}.get(name, x)
        arg = arg.astype(np.float32)
        vfn, sfn = getattr(f32math, "v" + name), getattr(f32math, name)
        got, want = vfn(arg), np.array([sfn(a) for a in arg], dtype=np.float32)
        sp_got, sp_want = vfn(SPECIAL), np.array([sfn(a) for a in SPECIAL], dtype=np.float32)
    assert ulps(got, want).max() <= MAX_ULP
    assert ulps(sp_got, sp_want).max() <= MAX_ULP


def vec_frequencies():
    f = np.concatenate((10.0 ** np.linspace(-2.5, 2.5, 400), [0.0, 1e-30, 0.001, 1.0, 3.162, 1e3, 1e5]))
    return f.astype(np.float32)


@pytest.mark.parametrize("label", LABELS)
def test_spect32_vec_equals_scalar_and_fortran(label):
    p, d = load(label)
    f = vec_frequencies()
    for im, ir, m, s in each_mr(d):
        if (im, ir) not in ((1, 1), (2, 3), (3, 6), (4, 4)):
            continue
        for iaorins, idva in ((1, 2), (1, 0), (2, 0), (3, 2), (4, 2)):
            S = Spect32(fortran_run(p, m, s, iaorins=iaorins, idva=idva, fosc=1.5, damp=0.05))
            got = S.vec(f)
            want = np.array([S(x) for x in f], dtype=np.float32)
            check(got, want, f"{label} vec M{m} ir{ir} iaorins{iaorins} idva{idva}")
        fr = d["freqs"]
        S = Spect32(fortran_run(p, m, s))
        check(S.vec(fr), d[f"amp_{im}_{ir}"], f"{label} vec amp_{im}_{ir} against Fortran")


def test_spect32_vec_special_frequencies():
    """0, negative, NaN, infinite and huge frequencies give the scalar result (NaN as NaN)."""
    p, d = load("ena")
    s = d["scal_2_3"]
    S = Spect32(fortran_run(p, 5.0, s))
    f = np.array([0.0, -1.0, np.nan, np.inf, -np.inf, 1e30, 1e-30, 0.01, 100.0], dtype=np.float32)
    check(S.vec(f), np.array([S(x) for x in f], dtype=np.float32), "special frequencies")


def test_acosf_atan2f_c_runtime():
    """acosf and atan2f (used by exsim.geometry) are float32 scalars within 1 ulp of the rounded float64 value."""
    rng = np.random.default_rng(7)
    x = rng.uniform(-1.0, 1.0, 20000).astype(np.float32)
    y = rng.uniform(-50.0, 50.0, 20000).astype(np.float32)
    z = rng.uniform(-50.0, 50.0, 20000).astype(np.float32)
    got = np.array([f32math.acosf(a) for a in x], dtype=np.float32)
    assert ulps(got, np.arccos(x.astype(np.float64)).astype(np.float32)).max() <= 1
    got = np.array([f32math.atan2f(a, b) for a, b in zip(y, z)], dtype=np.float32)
    assert ulps(got, np.arctan2(y.astype(np.float64), z.astype(np.float64)).astype(np.float32)).max() <= 1
    assert f32math.atan2f(F(0.0), F(-1.0)) == F(np.pi) and np.isnan(f32math.acosf(F(2.0)))
