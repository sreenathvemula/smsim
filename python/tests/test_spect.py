"""Spectrum routines against the original Fortran (reference/harness/test_spect.for).

Each case is one params file (the ENA, OFR, Stafford and WNA files of the reference set, plus
ena.params variants made by make_spect_cases.py that switch on every option branch). The Fortran
driver evaluates, for M in 3.5, 5, 6, 7.5 and Rjb in 1, 10, 20, 50, 150, 400 km on 100 log-spaced
frequencies from 0.01 to 100 Hz: rmod_calc, spect_scale, dursource, durpath, const_am0_gsprd,
spect_amp and each factor spect_amp multiplies. Routines are tested one by one with the Fortran
values of their inputs, then spect_amp end to end from setup_run.
"""

from functools import lru_cache

import numpy as np
import pytest

from _ref import REF, SMSIM, read_name_values
from smsim.duration import dursource, durpath
from smsim.filters import buttrlcf, high_cut_filter
from smsim.params import read_params
from smsim.path import const_am0_gsprd, gsprd_freq, q, rmod_calc
from smsim.site import crustal_amp_factor, dimin, kappa_f
from smsim.source import spect_scale, spect_shape
from smsim.spectrum import setup_run, spect_amp

HARNESS = REF.parent / "harness"
RTOL = 1e-5  # guide default; Fortran is float32


def _cases():
    out = {}
    for line in (HARNESS / "test_spect.cases").read_text().split("\n"):
        if line.strip():
            label, loc = line.split()
            kind, rel = loc.split(":", 1)
            out[label] = (SMSIM if kind == "smsim" else REF) / rel
    return out


CASES = _cases()
LABELS = list(CASES)


@lru_cache(maxsize=None)
def load(label):
    p = read_params(CASES[label], tdflag=True)
    d = {k: np.array(v, dtype=float) for k, v in read_name_values(REF / f"spect_{label}.txt").items()}
    return p, d


def grid(d):
    nm, nr, nf = (int(x) for x in d["dims"])
    return nm, nr, nf


def check(actual, expected, what, rtol=RTOL):
    np.testing.assert_allclose(actual, expected, rtol=rtol, atol=0, err_msg=what)


def each_mr(d):
    nm, nr, _ = grid(d)
    for im in range(1, nm + 1):
        for ir in range(1, nr + 1):
            yield im, ir, d["mags"][im - 1], d[f"scal_{im}_{ir}"]


@pytest.mark.parametrize("label", LABELS)
def test_rmod_calc(label):
    p, d = load(label)
    for im, ir, m, s in each_mr(d):
        rmod, f_ff = rmod_calc(s[1], m, p)  # r = rrup in the driver
        check(f_ff, s[3], f"{label} f_ff M{m} {ir}")
        check(rmod, s[2], f"{label} rmod M{m} {ir}")


@pytest.mark.parametrize("label", LABELS)
def test_spect_scale(label):
    p, d = load(label)
    for im, ir, m, s in each_mr(d):
        sc = spect_scale(p, m)
        for name, got, want in (("am0", sc.am0, s[4]), ("stress", sc.stress, s[5]),
                                ("fa", sc.fa, s[6]), ("fb", sc.fb, s[7])):
            check(got, want, f"{label} {name} M{m}")
        assert sc.am0b_m0 == pytest.approx(s[8], rel=RTOL, abs=1e-12), f"{label} am0b_m0 M{m}"


@pytest.mark.parametrize("label", LABELS)
def test_durations(label):
    p, d = load(label)
    for im, ir, m, s in each_mr(d):
        sc = spect_scale(p, m)
        check(dursource(p, sc), s[9], f"{label} dursource M{m}")
        check(durpath(s[2], p), s[10], f"{label} durpath rmod {s[2]}")


@pytest.mark.parametrize("label", LABELS)
def test_const_am0_gsprd(label):
    p, d = load(label)
    for im, ir, m, s in each_mr(d):
        sc = spect_scale(p, m)
        gs = const_am0_gsprd(p, s[4], m, s[2], s[1])  # Fortran am0, rmod, rrup
        check(gs.const, s[11], f"{label} const")
        check(gs.freq_indep_factor, s[12], f"{label} freq_indep_factor M{m} ir{ir}")
        check(gs.gsprd, s[13], f"{label} gsprd")
        assert gs.slope == pytest.approx(s[14], rel=RTOL, abs=1e-12), f"{label} slope"


def _factor_test(label, key, fn):
    p, d = load(label)
    f = d["freqs"]
    for im, ir, m, s in each_mr(d):
        sc = spect_scale(p, m)
        # Fortran's fa, fb, am0b_m0 and distances are the inputs of each factor.
        sc.am0, sc.fa, sc.fb, sc.am0b_m0 = s[4], s[6], s[7], s[8]
        check(fn(p, f, m, s, sc), d[f"{key}_{im}_{ir}"], f"{label} {key} M{m} ir{ir}")


@pytest.mark.parametrize("label", LABELS)
def test_spect_shape(label):
    _factor_test(label, "shape", lambda p, f, m, s, sc: spect_shape(f, sc))


@pytest.mark.parametrize("label", LABELS)
def test_crustal_amp_factor(label):
    _factor_test(label, "crust", lambda p, f, m, s, sc: crustal_amp_factor(f, p.famp, p.amp, 2))


@pytest.mark.parametrize("label", LABELS)
def test_buttrlcf_and_high_cut(label):
    _factor_test(label, "butt", lambda p, f, m, s, sc: buttrlcf(f, p.fcut, p.norder))
    _factor_test(label, "hcut", lambda p, f, m, s, sc: high_cut_filter(f, p))


@pytest.mark.parametrize("label", LABELS)
def test_q_kappa_dimin(label):
    _factor_test(label, "q", lambda p, f, m, s, sc: q(f, p, m))
    _factor_test(label, "dimin", lambda p, f, m, s, sc: dimin(f, p, m, s[2], s[1]))
    p, d = load(label)
    for im, ir, m, s in each_mr(d):
        check(kappa_f(m, p), d[f"kappa_{im}_{ir}"][0], f"{label} kappa_f")


@pytest.mark.parametrize("label", LABELS)
def test_gsprd_freq(label):
    p, _ = load(label)

    def fn(p, f, m, s, sc):
        if 0 < p.i_gsprd_option < 6:
            return gsprd_freq(f, s[2], p.r_ref, p.i_gsprd_option, p.r1_dmb_gsprd,
                              p.pgsprd_r_le_r1_lf, p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1,
                              p.ft1_dmb_gsprd, p.ft2_dmb_gsprd)
        return np.ones_like(f)

    _factor_test(label, "gsf", fn)


@pytest.mark.parametrize("label", LABELS)
def test_spect_amp_end_to_end(label):
    p, d = load(label)
    f = d["freqs"]
    for im, ir, m, s in each_mr(d):
        run = setup_run(p, m, s[1])  # r = rrup, as in the driver
        check(run.rmod, s[2], f"{label} rmod")
        check(spect_amp(f, run), d[f"amp_{im}_{ir}"], f"{label} spect_amp M{m} ir{ir}")


@pytest.mark.parametrize("label", LABELS)
def test_spect_amp_instruments(label):
    """iaorins 1 with idva 0 and 1, oscillator (iaorins 2, fosc 1 Hz, damping 0.05), WA and WWSSN-SP,
    at M 6 and Rrup of the 20 km case."""
    p, d = load(label)
    f = d["freqs"]
    s = d["scal_3_3"]
    run = setup_run(p, 6.0, s[1])
    for idva in (0, 1):
        run.iaorins, run.idva = 1, idva
        check(spect_amp(f, run), d[f"amp_i1_d{idva}"], f"{label} iaorins 1 idva {idva}")
    for idva in (0, 1, 2):
        run.iaorins, run.idva, run.fosc, run.damp = 2, idva, 1.0, 0.05
        want = d[f"amp_i2_d{idva}"]
        # idva 1 gives harmoscf = 0 exactly
        check(spect_amp(f, run), want, f"{label} iaorins 2 idva {idva}")
    run.iaorins, run.idva = 3, 2
    check(spect_amp(f, run), d["amp_i3"], f"{label} Wood-Anderson")
    run.iaorins, run.idva = 4, 2
    check(spect_amp(f, run), d["amp_i4"], f"{label} WWSSN-SP")
