"""smsim.fast time-domain code against the gfortran stage dumps of reference/data (ats_<label>.bin and .txt).

The Fortran driver ran six cases (ENA M 5 and M 6 with the exponential window, box window, uniform noise, low-cut pad,
coarser dt) with seed 123 at R = 20 km and wrote the noise, windowed noise, FFT, target spectrum, the series of the three
simulations, the response spectrum of simulation 1 and the gm_td outputs. Nothing here uses the float32 emulation of the
port.

Measured maxima (2026-11-29, all six cases; the tolerances are 1.5 to 3 times these):
  series, difference / peak of the series:  3.0e-7  (float32 FFT of the Fortran program against float64 FFT)
  PGA of the simulations:                    2.0e-7
  window against Fortran windowed noise:     see test_window
  target spectrum at the bins:               1.6e-6 (Fortran evaluates it at float32 frequencies, the fast code at float64 ones)
  psv of the oscillators on the Fortran series 1.2e-7;  gm_td psvsim 7e-7, psvsimgm 8e-7
  velocity / peak 3.4e-7;  displacement / peak 2.3e-4 (a double integral of the 3e-7 series difference over 131072 samples)
  gm_td scalars: PGA, PGV, Arias and their geometric means 2e-7; standard deviations and factors of those 6e-6;
  PGD and its std 5e-5 and 4.6e-4 (3 values, the std cancels digits); durations 1.3e-7.
"""

from functools import lru_cache

import numpy as np
import pytest

from _ref import REF, read_name_values
from smsim.fast import (TdSim, acc_ts_batch, get_npts_for_td_calcs, gm_td_fast, new_stream, peak_psv, read_params,
                        setup_run)

HARNESS = REF.parent / "harness"


def _cases():
    out = {}
    for line in (HARNESS / "test_ats_stages.cases").read_text().split("\n"):
        if line.strip():
            label, loc = line.split()
            out[label] = REF / loc.split(":", 1)[1]
    return out


CASES = _cases()


@lru_cache(maxsize=None)
def setup(label):
    mag = float(label.rsplit("_", 1)[1])
    p = read_params(CASES[label], tdflag=True)
    run = setup_run(p, mag, 20.0, rrup=0.0)
    return p, run, get_npts_for_td_calcs(p, run)


@lru_cache(maxsize=None)
def fortran(label):
    p, run, grid = setup(label)
    n, nn = grid.npw2, grid.nstop - grid.nstart + 1
    sizes = dict(noise=nn, windowed=n, fft=n, spect=n // 2, scaled=n, acc1=n, acc2=n, acc3=n,
                 acc_save=n, vel_save=n, dis_save=n)
    raw = np.fromfile(REF / f"ats_{label}.bin", dtype="<f4").astype(float)
    off, out = 0, {}
    for k, s in sizes.items():
        out[k] = raw[off:off + s]
        off += s
    txt = {k: np.array(v, dtype=float) for k, v in read_name_values(REF / f"ats_{label}.txt").items()}
    return out, txt


def frac_of_peak(a, b):
    return np.abs(a - b).max() / np.abs(b).max()


@pytest.mark.parametrize("label", list(CASES))
def test_window(label):
    p, run, grid = setup(label)
    f, _ = fortran(label)
    sim = TdSim(p, run, grid, new_stream(p))
    w = f["windowed"][grid.nstart - 1:grid.nstop]
    if p.iran_type == 0:  # the noise is stored, so the window can be isolated
        mask = np.abs(f["noise"]) > 1e-3
        np.testing.assert_allclose(w[mask] / f["noise"][mask], sim._window[mask], rtol=5e-6, atol=3e-8)  # box taper ends: float32 sin near pi, absolute 1.1e-8


@pytest.mark.parametrize("label", list(CASES))
def test_target_spectrum(label):
    p, run, grid = setup(label)
    f, _ = fortran(label)
    sim = TdSim(p, run, grid, new_stream(p))
    _, amp = sim._spectrum()
    np.testing.assert_allclose(amp, f["spect"], rtol=3e-6, atol=0)


@pytest.mark.parametrize("label", list(CASES))
def test_series_and_pga(label):
    p, run, grid = setup(label)
    f, t = fortran(label)
    acc = acc_ts_batch(p, run, grid, new_stream(p), 3)
    for k in range(3):
        assert frac_of_peak(acc[k], f[f"acc{k + 1}"]) < 5e-7, f"simulation {k + 1}"
    np.testing.assert_allclose(np.abs(acc).max(axis=1), t["scalars"][12:15], rtol=4e-7)


@pytest.mark.parametrize("label", list(CASES))
def test_gm_td(label):
    p, run, grid = setup(label)
    f, t = fortran(label)
    per = t["per"].astype(np.float32).astype(float)
    res = gm_td_fast(p, run, grid, new_stream(p), per, 0.05, True, 2, nsims=3)
    g = t["gm_scalars"]
    got = np.array([res.pgasim, res.pgasim_std, res.pgvsim, res.pgvsim_std, res.pgdsim, res.pgdsim_std, res.arias,
                    res.arias_std, res.pgasimgm, res.pgasimgm_fctr, res.pgvsimgm, res.pgvsimgm_fctr, res.pgdsimgm,
                    res.pgdsimgm_fctr, res.ariasgm, res.ariasgm_fctr, res.dur_75_05, res.dur_75_05gm, res.dur_95_05,
                    res.dur_95_05gm])
    tol = np.full(20, 1e-5)
    tol[[0, 2, 6, 8, 10, 14]] = 1e-6  # means of PGA, PGV, Arias and their geometric means
    tol[[4, 5, 12, 13]] = 1e-3  # PGD: a double integral; its std cancels digits
    tol[16:] = 1e-6  # durations are multiples of dt
    rel = np.abs(got / g - 1)
    assert np.all(rel <= tol), f"relative differences {rel}, tolerances {tol}"
    np.testing.assert_allclose(res.psvsim, t["gm_psvsim"], rtol=3e-6)
    np.testing.assert_allclose(res.psvsimgm, t["gm_psvsimgm"], rtol=3e-6)
    np.testing.assert_allclose(res.psvsim_std, t["gm_psvsim_std"], rtol=3e-5)
    np.testing.assert_allclose(res.psvsimgm_fctr, t["gm_psvsimgm_fctr"], rtol=3e-6)
    assert frac_of_peak(res.acc_save, f["acc_save"]) < 5e-7
    assert frac_of_peak(res.vel_save, f["vel_save"]) < 1e-6
    assert frac_of_peak(res.dis_save, f["dis_save"]) < 5e-4


@pytest.mark.parametrize("label", list(CASES)[:2])
def test_oscillator_response_on_fortran_series(label):
    """The exact recurrence on the Fortran series 1 gives the psv that rs_calc of Fortran wrote."""
    p, run, grid = setup(label)
    f, t = fortran(label)
    per = t["per"].astype(np.float32).astype(float)
    psv = peak_psv(f["acc1"][None, :], float(np.float32(p.dt)), per, 0.05)[0]
    np.testing.assert_allclose(psv, t["psv"], rtol=3e-7)
