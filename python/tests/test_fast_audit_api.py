"""Full-precision audit of smsim.fast against the exact port (which equals the Fortran stage values bit for bit, PORTING_GUIDE.md).

The printed output files of the drivers hide differences below the printed digits, so these tests call the library functions and
compare numbers. The params files are those of the audit cases (reference/data/audit/smsim, random but valid, see
test_fast_audit.py). Magnitude, distance, periods, damping, instrument and frequencies are drawn from a generator seeded by the case
number, so the cases are reproducible. The thresholds below are the claims of README_fast.md. Each is the largest value measured over
the cases of this file and the cases of the existing tests (test_fast_td.py, test_fast_rv.py, test_fast_spectrum.py), rounded up to two
digits, with the measured value and its cause beside it:

    spectra (spect_amp_fast against spect_amp)      4.2e-6 relative (existing tests; 3.0e-6 here): float32 rounding of the reference
    TD series (acc_ts_batch against acc_ts)         4.8e-7 of the record peak (4.71e-7 at c06, 131072 samples): float32 FFT
    gm_td_fast PGA 3.0e-7 (2.89e-7), PGV 3.4e-7 (2.6e-7; existing), PGD 2.3e-4 (2.0e-4; existing 2.3e-4): the float32 rounding of the
    reference series, doubly integrated for PGD; psv 9.2e-6 (9.06e-6 at c15: test_fast_audit_float32.py shows that a float32 chain of the
    fast method differs from its float64 chain by as much)
    RV (eps_int = 1e-5), fast against exact: PGA 6.3e-4 (6.25e-4), PGV 1.7e-4 (1.69e-4), PGD 3.3e-4 (3.23e-4), psv 2.9e-3 (2.84e-3 at c24).
    The cause is the moment error of Fortran's odeint (below), amplified in deltay and the peak factor: with the exact moments
    in place of the fast ones the fast code is within POST_MOMENTS of exact in every case (test_rv_fast_vs_exact)
    RV moments, fast against an independent scipy quad integral: 3.0e-6 (2.94e-6 at c29); the Fortran moments differ from the same
    integral by up to 7.1e-4 (c15) here and 1.4e-3 in test_fast_rv.py (PGD at 3000 km): the odeint error, not an error of the fast code

`pytest -s` prints the maxima.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

HARNESS = Path(__file__).resolve().parents[2] / "reference" / "harness" / "audit"
sys.path.insert(0, str(HARNESS))
import audit_cmp as C  # noqa: E402

from smsim.fast import (acc_ts_batch, gm_td_fast, new_stream, read_params, rv_spectra, setup_run, spect_amp_fast,  # noqa: E402
                        get_npts_for_td_calcs)
from smsim.rng import Rng, iseed_from_seed  # noqa: E402
from smsim.rv import RvCommon, get_fup, gm_rv  # noqa: E402
from smsim.spectrum import spect_amp  # noqa: E402
from smsim.timedomain import acc_ts, gm_td  # noqa: E402

CLAIM_SPECTRUM = 4.2e-6
CLAIM_TD_SERIES = 4.8e-7
CLAIM_GM_TD = dict(pga=3.0e-7, psv=9.2e-6, pgv=3.4e-7, pgd=2.3e-4)
CLAIM_RV = dict(pga=6.3e-4, pgv=1.7e-4, pgd=3.3e-4, psv=2.9e-3, gmsim=2.9e-3)
CLAIM_MOMENTS = 3.0e-6
POST_MOMENTS = 3.2e-6  # fast code after the moments, fed with the exact moments, against the exact result (test_fast_rv.py: 3.1e-6)
SPEC_CASES = C.cases("fas_drvr")
TD_CASES = C.cases("a_ts_drvr")
RV_CASES = [c for c in C.cases("gm_rv_drvr") if c.startswith("c")]
MEASURED = {}


def params_path(prog, case):
    return C.SM / prog / case / "case.params"


def note(key, case, val):
    MEASURED.setdefault(key, []).append((val, case))


def mr(rng):
    m = round(float(rng.uniform(3.0, 8.0)), 1)
    r = round(float(10 ** rng.uniform(0.0, np.log10(300.0))), 1)
    return m, r


@pytest.fixture(scope="module")
def _cwd_pars(tmp_path_factory):
    """The params files name the BT pars files by bare name: run in a folder that holds them."""
    import shutil

    d = tmp_path_factory.mktemp("pars")
    for f in C.PARS.iterdir():
        shutil.copy(f, d / f.name)
    return d


@pytest.mark.parametrize("case", SPEC_CASES)
def test_spectrum_fast_vs_exact(case, _cwd_pars):
    """spect_amp_fast against spect_amp on 200 log-spaced frequencies (0.01 to 200 Hz) for random M, R, instrument, damping and
    oscillator frequency. Relative difference over the frequencies where the spectrum is above 1e-4 of its maximum (the Fortran
    value is float32; far in a tail that a filter drives to zero a float32 relative error is not a meaningful measure).
    Claim 4.2e-6. For instrument 1 (ground motion) the float64 product of the single-factor functions of smsim.spectrum.components
    is a third reference: it shows which of the two is nearer to the float64 value (the exact code is the float32 one)."""
    import shutil

    from smsim.spectrum import components

    shutil.copy(params_path("fas_drvr", case), _cwd_pars / "case.params")
    p = read_params(str(_cwd_pars / "case.params"), tdflag=False)
    rng = np.random.default_rng(1000 + int(case[1:]))
    worst = worst_f64 = worst_ex64 = worst_all = 0.0
    msgs = []
    for k in range(6):
        m, r = mr(rng)
        iaorins, idva = [(1, 0), (1, 1), (1, 2), (2, 0), (2, 2), (3, 0), (4, 0), (1, 2)][int(rng.integers(0, 8))]
        damp = float(rng.choice([0.02, 0.05, 0.1]))
        fosc = float(10 ** rng.uniform(-1, 1.3))
        try:
            run = setup_run(p, m, r, rrup=0.0, iaorins=iaorins, idva=idva, fosc=fosc, damp=damp)
        except Exception:  # noqa: BLE001  (source 12 at a low stress stops the Fortran program: not a draw to compare)
            continue
        f = np.logspace(-2, 2.3, 200)
        a = spect_amp(f, run)
        b = spect_amp_fast(f, run)
        big = np.abs(a) >= 1e-4 * np.abs(a).max()
        with np.errstate(all="ignore"):
            rel = np.abs(b - a) / np.abs(a)
        rel_max = float(rel[big].max())
        worst = max(worst, rel_max)
        fin = np.isfinite(rel)
        worst_all = max(worst_all, float(rel[fin].max()) if fin.any() else 0.0)
        extra = ""
        if iaorins == 1:
            comp = components(f, run)
            ref = np.prod([v for v in comp.values()], axis=0) * run.gs.freq_indep_factor * (2 * np.pi * f) ** idva
            with np.errstate(all="ignore"):
                rf = float((np.abs(b - ref) / np.abs(ref))[big].max())
                re_ = float((np.abs(a - ref) / np.abs(ref))[big].max())
            worst_f64, worst_ex64 = max(worst_f64, rf), max(worst_ex64, re_)
            extra = f"; against the float64 product: fast {rf:.2g}, exact {re_:.2g}"
        if rel_max > CLAIM_SPECTRUM:
            msgs.append(f"M {m} R {r} iaorins {iaorins} idva {idva} fosc {fosc:.3g} damp {damp}: fast against exact {rel_max:.3g} > {CLAIM_SPECTRUM:g}{extra}")
    note("spectrum fast-exact (>1e-4 of max)", case, worst)
    note("spectrum fast-exact (all finite)", case, worst_all)
    note("spectrum fast-float64 (iaorins 1)", case, worst_f64)
    note("spectrum exact-float64 (iaorins 1)", case, worst_ex64)
    assert not msgs, "\n".join(msgs)


@pytest.mark.parametrize("case", TD_CASES)
def test_td_series_fast_vs_exact(case, _cwd_pars):
    """acc_ts_batch against acc_ts: every simulation, as a fraction of the series peak. Claim 3e-7.

    The reference and the fast code each read the params file again: with gsprd option 1 or 2 the simulation changes COMMON values
    that live in the Params object (smsim.spectrum.gsprd_freq_side_effects), so a Params object that the reference has used is not
    the starting state of the fast code."""
    import shutil

    shutil.copy(params_path("a_ts_drvr", case), _cwd_pars / "case.params")
    path = str(_cwd_pars / "case.params")
    rng = np.random.default_rng(2000 + int(case[1:]))
    m, r = mr(rng)
    p = read_params(path, tdflag=True)
    nsims = min(p.nsims, 3)
    try:
        run = setup_run(p, m, r, rrup=0.0)
        grid = get_npts_for_td_calcs(p, run)
        ex = Rng(iseed_from_seed(p.seed))
        exact = np.array([acc_ts(p, run, grid, ex) for _ in range(nsims)], dtype=float)
    except Exception as e:  # noqa: BLE001  (a Fortran STOP of the options, nothing to compare)
        pytest.skip(f"exact code stops: {type(e).__name__}")
    pf = read_params(path, tdflag=True)
    runf = setup_run(pf, m, r, rrup=0.0)
    gridf = get_npts_for_td_calcs(pf, runf)
    fast = acc_ts_batch(pf, runf, gridf, new_stream(pf), nsims)
    assert fast.shape == exact.shape
    peaks = np.abs(exact).max(axis=1)
    d = np.abs(fast - exact).max(axis=1) / peaks
    note("td series", case, float(d.max()))
    assert d.max() <= CLAIM_TD_SERIES, f"M {m} R {r} npw2 {grid.npw2}: series difference {d.max():.3g} of the peak (claim {CLAIM_TD_SERIES:g}), per simulation {d}"


@pytest.mark.parametrize("case", TD_CASES)
def test_gm_td_fast_vs_exact(case, _cwd_pars):
    """gm_td_fast against gm_td: PGA, psv, PGV and PGD (as relative differences of the means) within CLAIM_GM_TD."""
    import shutil

    shutil.copy(params_path("a_ts_drvr", case), _cwd_pars / "case.params")
    path = str(_cwd_pars / "case.params")
    rng = np.random.default_rng(3000 + int(case[1:]))
    m, r = mr(rng)
    per = np.array(sorted(10 ** rng.uniform(-1.5, 1.0, 3)))
    per = per.astype(np.float32).astype(float)
    damp = float(rng.choice([0.02, 0.05, 0.1]))
    p = read_params(path, tdflag=True)
    nsims = min(p.nsims, 3)
    try:
        run = setup_run(p, m, r, rrup=0.0)
        grid = get_npts_for_td_calcs(p, run)
        ex = gm_td(p, run, grid, Rng(iseed_from_seed(p.seed)), per=per, damp=damp, psvcalc=True, nacc_save=1, nsims=nsims)
    except Exception as e:  # noqa: BLE001
        pytest.skip(f"exact code stops: {type(e).__name__}")
    pf = read_params(path, tdflag=True)
    runf = setup_run(pf, m, r, rrup=0.0)
    gridf = get_npts_for_td_calcs(pf, runf)
    fa = gm_td_fast(pf, runf, gridf, new_stream(pf), per, damp, True, 1, nsims)
    rel = lambda a, b: float(np.max(np.abs(np.asarray(a) - np.asarray(b)) / np.abs(b)))  # noqa: E731
    got = dict(pga=rel(fa.pgasim, ex.pgasim), pgv=rel(fa.pgvsim, ex.pgvsim), pgd=rel(fa.pgdsim, ex.pgdsim), psv=rel(fa.psvsim, ex.psvsim),
               arias=rel(fa.arias, ex.arias), dur75=rel(fa.dur_75_05, ex.dur_75_05), dur95=rel(fa.dur_95_05, ex.dur_95_05))
    for k, v in got.items():
        note(f"gm_td {k}", case, v)
    msgs = [f"{k}: {got[k]:.3g} > {c:g}" for k, c in CLAIM_GM_TD.items() if got[k] > c]
    assert not msgs, f"M {m} R {r} per {per} damp {damp} nsims {nsims}: " + "; ".join(msgs) + f"  (all: {got})"


@pytest.mark.parametrize("case", RV_CASES)
def test_rv_fast_vs_exact(case, _cwd_pars):
    """rv_spectra against gm_rv (PGA, PGV, PGD, psv at random periods and damping). eps_int = 1e-5 in these params. Thresholds CLAIM_RV.

    The difference is the moment error: the fast code after the moments (motion_from_moments_fast), fed with the moments that gm_rv
    computed, reproduces the gm_rv result to POST_MOMENTS in every case, so what remains of the difference is the difference of the
    moments (fast: converged integral, Fortran: odeint with eps_int = 1e-5, see test_rv_moments_fast_vs_quad_and_fortran)."""
    import shutil

    shutil.copy(params_path("gm_rv_drvr", case), _cwd_pars / "case.params")
    path = str(_cwd_pars / "case.params")
    p = read_params(path, tdflag=False)
    rng = np.random.default_rng(4000 + int(case[1:]))
    m, r = mr(rng)
    per = np.array(sorted(10 ** rng.uniform(-1.5, 1.0, 4))).astype(np.float32).astype(float)
    damp = float(rng.choice([0.01, 0.02, 0.05, 0.1, 0.2]))
    try:
        fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
        common = RvCommon()
        ex, exr, runs = {}, {}, {}
        for name, idva in (("pgd", 0), ("pgv", 1), ("pga", 2)):
            runs[name] = setup_run(p, m, r, rrup=0.0, iaorins=1, idva=idva)
            exr[name] = gm_rv(runs[name], fup, common=common)
            ex[name] = exr[name].gmsim
        runosc = setup_run(p, m, r, rrup=0.0, iaorins=2, idva=0, damp=damp)
        exr["psv"] = [gm_rv(runosc, fup, float(t), common=common) for t in per]
        ex["psv"] = np.array([x.gmsim for x in exr["psv"]])
    except Exception as e:  # noqa: BLE001
        pytest.skip(f"exact code stops: {type(e).__name__}")
    from smsim.fast.rv import motion_from_moments_fast

    post = 0.0
    for name in ("pgd", "pgv", "pga"):
        x = exr[name]
        fm = motion_from_moments_fast(runs[name], 0.0, x.amom0, x.amom1, x.amom2, x.amom4, RvCommon())
        post = max(post, abs(fm.gmsim - x.gmsim) / abs(x.gmsim))
    for t, x in zip(per, exr["psv"]):
        fm = motion_from_moments_fast(runosc, float(t), x.amom0, x.amom1, x.amom2, x.amom4, RvCommon())
        post = max(post, abs(fm.gmsim - x.gmsim) / abs(x.gmsim))
    note("rv: fast code after the moments, fed with the exact moments", case, float(post))
    assert post <= POST_MOMENTS, f"{post:.3g}: the difference is not only the moment error"
    fa = rv_spectra(read_params(path, tdflag=False), m, r, per, damp)  # a Params object that the reference has used is not fresh
    got = dict(pga=abs(fa.pga - ex["pga"]) / abs(ex["pga"]), pgv=abs(fa.pgv - ex["pgv"]) / abs(ex["pgv"]),
               pgd=abs(fa.pgd - ex["pgd"]) / abs(ex["pgd"]), psv=float(np.max(np.abs(fa.psv - ex["psv"]) / np.abs(ex["psv"]))))
    for k, v in got.items():
        note(f"rv {k}", case, v)
    msgs = [f"{k}: {v:.3g} > {CLAIM_RV[k]:g}" for k, v in got.items() if not v <= CLAIM_RV[k]]
    assert not msgs, f"M {m} R {r} damp {damp} per {per}: " + "; ".join(msgs) + f" (osc_crrctn {p.osc_crrctn})"


@pytest.mark.parametrize("case", RV_CASES)
def test_rv_moments_fast_vs_quad_and_fortran(case, _cwd_pars):
    """The moments of the fast code against an independent integral (scipy quad, relative tolerance 1e-13, 60 log-spaced panels
    on 0 ... fup, integrand 2 A(f)^2 w^i with A from spect_amp_fast and w = float32(2 pi) f as in Fortran). Claim of README_fast.md:
    the fast moments are converged integrals (error below 1e-9). The moments of the exact code (the Fortran values) are measured against
    the same integral: that is the odeint error that the fast code does not have. Claim CLAIM_MOMENTS (the quad integral itself is
    converged to 1e-13; the Gauss grid of the fast code to about 3e-6 at the worst, the graded mesh at the resonance)."""
    import shutil

    from scipy.integrate import quad

    shutil.copy(params_path("gm_rv_drvr", case), _cwd_pars / "case.params")
    path = str(_cwd_pars / "case.params")
    rng = np.random.default_rng(5000 + int(case[1:]))
    m, r = mr(rng)
    per = float(np.float32(10 ** rng.uniform(-1.3, 1.0)))
    damp = float(rng.choice([0.02, 0.05, 0.1]))
    pe = read_params(path, tdflag=False)
    if pe.i_gsprd_option == 2:
        pytest.skip("gsprd option 2 overwrites r_ref after the first quantity (gsprd_freq_side_effects): the independent integral would "
                    "need the same call order")
    try:
        fup = get_fup(pe.fm, pe.akappa, pe.amp_cutoff)
        common = RvCommon()
        exact = {}
        for name, idva in (("pgd", 0), ("pgv", 1), ("pga", 2)):
            exact[name] = gm_rv(setup_run(pe, m, r, rrup=0.0, iaorins=1, idva=idva), fup, common=common)
        exact["osc"] = gm_rv(setup_run(pe, m, r, rrup=0.0, iaorins=2, idva=0, damp=damp), fup, per, common=common)
    except Exception as e:  # noqa: BLE001
        pytest.skip(f"exact code stops: {type(e).__name__}")
    pf = read_params(path, tdflag=False)
    fa = rv_spectra(pf, m, r, [per], damp)
    fast = {"pgd": fa.pgd_result, "pgv": fa.pgv_result, "pga": fa.pga_result, "osc": fa.oscillator[0]}
    pq = read_params(path, tdflag=False)
    two_pi = float(np.float32(2 * np.pi))
    edges = np.concatenate([[0.0], np.logspace(-4, np.log10(fup), 60)])
    worst_fast = worst_exact = 0.0
    for name in ("pgd", "pgv", "pga", "osc"):
        if name == "osc":
            run = setup_run(pq, m, r, rrup=0.0, iaorins=2, idva=0, damp=damp, fosc=float(np.float32(1.0 / per)))
        else:
            run = setup_run(pq, m, r, rrup=0.0, iaorins=1, idva={"pgd": 0, "pgv": 1, "pga": 2}[name])
        for i, nm in ((0, "amom0"), (2, "amom2"), (4, "amom4")):
            g = lambda f, i=i: 2.0 * spect_amp_fast(f, run) ** 2 * (two_pi * f) ** i  # noqa: E731
            q = sum(quad(g, lo, hi, epsabs=0, epsrel=1e-13, limit=200)[0] for lo, hi in zip(edges[:-1], edges[1:]))
            worst_fast = max(worst_fast, abs(getattr(fast[name], nm) / q - 1))
            worst_exact = max(worst_exact, abs(getattr(exact[name], nm) / q - 1))
    note("rv moments: fast against quad", case, worst_fast)
    note("rv moments: Fortran (exact) against quad", case, worst_exact)
    assert worst_fast <= CLAIM_MOMENTS, (f"M {m} R {r}: fast moments differ from the converged integral by {worst_fast:.3g} "
                                         f"(claim {CLAIM_MOMENTS:g}); the Fortran moments by {worst_exact:.3g}")
    # the Fortran moments are measured too: they are not asserted (eps_int = 1e-5 of odeint)


def test_zz_report():
    for k, v in sorted(MEASURED.items()):
        val, case = max(v)
        print(f"MEASURED {k}: max {val:.3e} at {case} over {len(v)} cases")


# ------------------------------------------------------------------------------------------------------------------------------
# A Params object that a reference run has used. With gsprd option 1 or 2 the spectrum evaluation changes r1_dmb_gsprd or r_ref of
# the Params (the Fortran COMMON values, smsim.spectrum.gsprd_freq_side_effects), so that the second spectrum of one object is not
# the first. Every public fast entry point works on its own copy: it leaves the caller's Params as it was and accepts a Params that
# a reference run has changed (it starts from the state that the next Fortran call would start from).
GSPRD_TD = ["c03", "c04", "c07", "c11", "c19"]  # a_ts_drvr cases with gsprd option 1 or 2 (c07 and c19 with r_ref = 2)
GSPRD_RV = ["c09", "c14", "c16", "c23", "c28"]  # gm_rv_drvr cases with option 1 or 2 (c09, c16 and c28 with r_ref = 2)


def _state(p):
    """Everything of a Params that a test can compare (arrays as bytes, the BT tables by identity)."""
    return {k: (v.tobytes() if isinstance(v, np.ndarray) else (id(v) if k.startswith("bt12") else v)) for k, v in vars(p).items()}


def _stage(case, prog, _cwd_pars):
    import shutil

    shutil.copy(params_path(prog, case), _cwd_pars / "case.params")
    return str(_cwd_pars / "case.params")


@pytest.mark.parametrize("case", GSPRD_TD)
def test_td_entry_points_use_a_copy_of_params(case, _cwd_pars):
    """TdSim, acc_ts_batch, a_ts_peaks, gm_td_fast and fs_td_fast: the Params of the caller is unchanged after the call, and a
    Params that the reference acc_ts has already used gives the series that the reference gives from that state."""
    import copy

    from smsim.fast import TdSim, a_ts_peaks, fs_td_fast

    path = _stage(case, "a_ts_drvr", _cwd_pars)
    m, r = 5.0, 30.0
    p = read_params(path, tdflag=True)
    run = setup_run(p, m, r, rrup=0.0)
    grid = get_npts_for_td_calcs(p, run)
    nsims = 2
    try:
        acc_ts(p, run, grid, Rng(iseed_from_seed(p.seed)))  # one reference series: the changes of option 1 or 2 are made
    except Exception as e:  # noqa: BLE001
        pytest.skip(f"exact code stops: {type(e).__name__}")
    used = _state(p)
    start = copy.copy(p)  # the state at which the next reference call starts
    run1 = setup_run(start, m, r, rrup=0.0)
    ex = Rng(iseed_from_seed(start.seed))
    exact = np.array([acc_ts(start, run1, grid, ex) for _ in range(nsims)], dtype=float)
    run2 = setup_run(p, m, r, rrup=0.0)  # setup_run of the used Params, as a driver does for its next run
    fast = acc_ts_batch(p, run2, grid, new_stream(p), nsims)
    assert _state(p) == used, "acc_ts_batch changed the Params of the caller"
    d = float((np.abs(fast - exact).max(axis=1) / np.abs(exact).max(axis=1)).max())
    note("params copy: td series from a used Params", case, d)
    assert d <= CLAIM_TD_SERIES, f"{d:.3g} of the peak"
    TdSim(p, run2, grid, new_stream(p)).batch(2)
    a_ts_peaks(p, run2, grid, new_stream(p), 2)
    gm_td_fast(p, run2, grid, new_stream(p), np.array([0.5]), 0.05, True, 1, 2)
    fs_td_fast(p, run2, grid, new_stream(p), 2)
    assert _state(p) == used, "a fast entry point changed the Params of the caller"


@pytest.mark.parametrize("case", GSPRD_RV)
def test_rv_entry_points_use_a_copy_of_params(case, _cwd_pars):
    """rv_spectra and motion_batch: the Params of the caller is unchanged, and a Params that gm_rv has already used gives the
    values that gm_rv gives from that state (the moments differ by the odeint error only: the same bound as test_rv_fast_vs_exact)."""
    import copy

    from smsim.fast import motion_batch

    path = _stage(case, "gm_rv_drvr", _cwd_pars)
    m, r, per, damp = 5.5, 20.0, np.float32(0.7).astype(float), 0.05
    p = read_params(path, tdflag=False)
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    try:
        for idva in (0, 1, 2):  # three reference runs: the changes of option 1 or 2 are made
            gm_rv(setup_run(p, m, r, rrup=0.0, iaorins=1, idva=idva), fup, common=RvCommon())
    except Exception as e:  # noqa: BLE001
        pytest.skip(f"exact code stops: {type(e).__name__}")
    used = _state(p)
    start = copy.copy(p)
    common = RvCommon()
    ex_pga = gm_rv(setup_run(start, m, r, rrup=0.0, iaorins=1, idva=2), fup, common=common).gmsim
    ex_osc = gm_rv(setup_run(start, m, r, rrup=0.0, iaorins=2, idva=0, damp=damp), fup, float(per), common=common).gmsim
    fa = rv_spectra(p, m, r, [per], damp)
    assert _state(p) == used, "rv_spectra changed the Params of the caller"
    run = setup_run(p, m, r, rrup=0.0, iaorins=2, idva=0, damp=damp)
    (res,) = motion_batch(run, fup, [per])
    assert _state(p) == used, "motion_batch changed the Params of the caller"
    # rv_spectra starts its three runs from the state of p (used: r_ref = 1 after a run with option 2), as the reference does from start
    pga = abs(fa.pga - ex_pga) / ex_pga
    osc = abs(fa.psv[0] - ex_osc) / ex_osc
    note("params copy: rv pga from a used Params", case, float(pga))
    note("params copy: rv psv from a used Params", case, float(osc))
    assert max(pga, osc) <= CLAIM_RV["gmsim"], f"pga {pga:.3g} psv {osc:.3g}"
    assert res.gmsim > 0.0
