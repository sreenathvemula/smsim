"""Where the fast time-domain code differs from Fortran by more than the series difference, the cause is Fortran's float32 arithmetic.

The audit (test_fast_audit.py, test_fast_audit_api.py) found three differences larger than the 1e-7 of the record peak that separates a
fast series from a Fortran series:

    displacement and PGD   gm_td_drvr c14 (M 3.9 at 5.2 km): 4.2e-4 of the displacement peak; c23 (M 3.1 at 212 km): PGD 3.7e-3
    psv                    gm_td_fast against gm_td, c15 (M 3.4 at 4.2 km, 7.6 s oscillator in a 10 s record): 9.1e-6
    standard deviation     fas_td_drvr c16: sem/Arias of 2 simulations 1.48e-3 (fast) against 1.44e-3 (Fortran)

Each is a quantity that amplifies a float32 rounding error: a double integral and a long-period oscillator both act on the lowest bins
of the spectrum, where the rounding noise of a float32 transform (1e-7 of the series peak) is as large as the signal, and the standard
deviation of Fortran is the difference of two nearly equal float32 numbers. The tests below show that the fast code is not the cause.
For the first two they run the method of the fast code with a float32 transform (scipy's single precision FFT, same random numbers,
same window and spectrum) and measure how far that float32 chain is from the float64 chain: it differs by the same amount as Fortran
does (within a factor of 4, test limit). For the third they apply Fortran's formula in float32 to the fast series and obtain the
value that Fortran printed.

Measured (fast against exact | float32 chain against float64 chain), largest over the simulations of the case:
    c14 displacement 2.3e-4 | 8.4e-5 of the PGD     c23 displacement 8.2e-3 | 6.1e-3     c15 psv (7.6 s) 1.05e-5 | 9.8e-6
    fas_td_drvr c16 sem/Arias: Fortran 1.44e-3, Fortran formula on the fast series 1.436e-3, float64 formula 1.48e-3
"""

import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

HARNESS = Path(__file__).resolve().parents[2] / "reference" / "harness" / "audit"
sys.path.insert(0, str(HARNESS))
import audit_cmp as C  # noqa: E402

from smsim.fast import acc_ts_batch, get_npts_for_td_calcs, new_stream, read_params, setup_run  # noqa: E402
from smsim.fast.td import TdSim, peak_psv  # noqa: E402
from smsim.rng import Rng, iseed_from_seed  # noqa: E402
from smsim.timedomain import acc_ts  # noqa: E402

FACTOR = 4.0  # the fast difference may be at most this many times the difference of the float32 chain (measured at most 2.8)


@pytest.fixture(scope="module")
def workdir(tmp_path_factory):
    d = tmp_path_factory.mktemp("f32")
    for f in C.PARS.iterdir():
        shutil.copy(f, d / f.name)
    return d


def _series(prog, case, m, r, nsims, workdir):
    """(exact series, fast series, float32-chain series, float64-chain series, dt) for the first nsims simulations."""
    import scipy.fft as sf

    shutil.copy(C.SM / prog / case / "case.params", workdir / "case.params")
    path = str(workdir / "case.params")
    cwd = os.getcwd()
    os.chdir(workdir)
    try:
        p = read_params(path, tdflag=True)
        run = setup_run(p, m, r, rrup=0.0)
        grid = get_npts_for_td_calcs(p, run)
        ex = Rng(iseed_from_seed(p.seed))
        exact = np.array([acc_ts(p, run, grid, ex) for _ in range(nsims)], dtype=float)
        pf = read_params(path, tdflag=True)
        runf = setup_run(pf, m, r, rrup=0.0)
        fast = acc_ts_batch(pf, runf, get_npts_for_td_calcs(pf, runf), new_stream(pf), nsims)
        pc = read_params(path, tdflag=True)
        runc = setup_run(pc, m, r, rrup=0.0)
        gridc = get_npts_for_td_calcs(pc, runc)
        sim = TdSim(pc, runc, gridc, new_stream(pc))
        N = gridc.npw2
        work = np.zeros((nsims, N))
        work[:, gridc.nstart - 1:gridc.nstop] = sim._noise(nsims) * sim._window
        _, amp = sim._spectrum()
        dt = sim.dt
    finally:
        os.chdir(cwd)

    def chain(dtype):
        X = sf.rfft(work.astype(dtype), axis=1)
        sq = np.sqrt(np.mean(np.abs(X[:, 1:N // 2]) ** 2, axis=1))
        X = X.copy()
        X[:, 1:-1] *= (amp[None, :-1] / sq[:, None]).astype(dtype)
        X[:, -1] *= (amp[-1] / sq).astype(dtype)
        X[:, 0] = 0
        return sf.irfft(X, n=N, axis=1).astype(float) / dt

    return exact, fast, chain(np.float32), chain(np.float64), dt


def _dis(a, dt):
    v = np.zeros_like(a)
    v[:, 1:] = np.cumsum((a[:, :-1] + a[:, 1:]) * 0.5 * dt, axis=1)
    x = np.zeros_like(a)
    x[:, 1:] = np.cumsum((v[:, :-1] + v[:, 1:]) * 0.5 * dt, axis=1)
    return x


@pytest.mark.parametrize("case,m,r", [("c14", 3.9, 5.2), ("c23", 3.1, 212.4)])
def test_displacement_difference_is_float32_rounding(case, m, r, workdir):
    """gm_td_drvr c14 and c23: the displacement of the fast series differs from the exact (Fortran) one by about what a float32
    chain of the fast method differs from its float64 chain."""
    exact, fast, c32, c64, dt = _series("gm_td_drvr", case, m, r, 5, workdir)
    xe, xf, x32, x64 = (_dis(a, dt) for a in (exact, fast, c32, c64))
    pk = np.abs(xf).max(axis=1)
    d_fast = float((np.abs(xf - xe).max(axis=1) / pk).max())
    d_f32 = float((np.abs(x32 - x64).max(axis=1) / pk).max())
    print(f"MEASURED displacement {case}: fast against exact {d_fast:.3g}, float32 chain against float64 chain {d_f32:.3g} of the PGD")
    assert d_fast <= FACTOR * d_f32, (d_fast, d_f32)
    assert float(np.abs(fast - exact).max(axis=1).max() / np.abs(exact).max()) < 1e-6  # the accelerations agree to 1e-6 of the peak


def test_psv_difference_is_float32_rounding(workdir):
    """gm_td_fast against gm_td, c15: the 7.6 s oscillator in a 10 s record has the largest psv difference (9.1e-6)."""
    exact, fast, c32, c64, dt = _series("a_ts_drvr", "c15", 3.4, 4.2, 3, workdir)
    per = np.array([0.23786323, 0.9414379, 7.57539082])
    damp = 0.02
    pe, pf, p32, p64 = (peak_psv(a, dt, per, damp) for a in (exact, fast, c32, c64))

    def rel(a, b):
        return np.max(np.abs(a - b) / np.abs(b), axis=0)

    d_fast, d_f32 = rel(pf, pe), rel(p32, p64)
    print(f"MEASURED psv c15: fast against exact {d_fast}, float32 chain against float64 chain {d_f32}")
    assert d_fast[2] <= FACTOR * d_f32[2], (d_fast, d_f32)  # the 7.6 s oscillator: 1.05e-5 against 9.6e-6
    assert np.all(d_fast[:2] <= 1.1e-6)  # the shorter periods (measured 1.9e-7 and 1.0e-6)
    assert d_fast[2] > 5.0 * d_fast[0]  # it is the long period that is affected


def _fortran_sd(vals, nsims):
    """The standard deviation of fs_td in REAL arithmetic: sqrt(n/(n-1) (sum(x^2)/n - mean^2)) with the float32 mean."""
    F = np.float32
    avg = F(0.0)
    for v in vals:
        avg = F(avg + F(v))
    mean = F(avg / F(nsims))
    cum = sum(float(F(v) * F(v)) for v in vals)
    factr = float(F(nsims) / F(nsims - 1))
    return float(np.sqrt(factr * (cum / nsims - float(mean * mean)))), float(mean)


def test_std_difference_is_float32_cancellation(workdir):
    """fas_td_drvr c16, M 4.1 at 6.1 km, 2 simulations: the sem/Arias of Fortran (1.44e-3) is the float32 formula applied to the same
    Arias values that the fast code gets; the float64 value is the printed value of the fast code (1.48e-3)."""
    exact, fast, _, _, dt = _series("fas_td_drvr", "c16", 4.1, 6.1, 2, workdir)
    asq = []
    for a in fast:
        asq.append(float(np.sum((a[:-1] ** 2 + a[:-1] * a[1:] + a[1:] ** 2) * dt / 3.0)))
    fctr = np.pi / (2.0 * 981.0)
    sd32, mean = _fortran_sd(asq, 2)
    sem32 = sd32 * fctr / np.sqrt(2) / (mean * fctr)
    sem64 = float(np.std(asq, ddof=1)) / np.sqrt(2) / float(np.mean(asq))
    lines = (C.SM / "fas_td_drvr" / "c16" / "fortran" / "case.fas_td_drvr.sum").read_text().splitlines()
    k = next(i for i, ln in enumerate(lines) if "Arias intensity" in ln)
    want = float(lines[k + 1].split()[1])
    print(f"MEASURED c16 sem/Arias: Fortran {want:.3g}, Fortran formula on the fast series {sem32:.4g}, float64 formula {sem64:.4g}")
    assert abs(sem32 - want) <= 0.6e-5 * 1.0 + 1e-9, (sem32, want)  # 3 printed digits: half a unit of 1e-5
    assert sem64 > sem32 * 1.02  # the float64 value is 2.6 percent higher
