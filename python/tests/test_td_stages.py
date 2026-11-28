"""Stage-by-stage comparison of the time-domain pipeline with an instrumented a_ts_drvr.

reference/harness/test_ats_stages.for is a copy of a_ts_drvr whose acc_ts copy dumps, for a fixed
seed and R = 20 km, the Gaussian noise, the windowed noise, its FFT, the target spectrum, the
shaped spectrum and the acceleration of three simulations (ats_<label>.bin), then the response
spectrum of simulation 1 and the gm_td outputs (ats_<label>.txt). Six cases: ENA at M5 and M6 (the
exponential window), and ENA variants with the box window, uniform noise, a low-cut pad and a
coarser dt.

Tolerances, stage by stage. The stages are equal to the Fortran arrays bit for bit (measured maximum difference 0 for every
stage of every case): the Gaussian noise (rng.py calls the logf of the C runtime), the window and the target spectrum
(window.py and spectrum.spect_amp evaluate the Fortran operations in float32 with the C-runtime powf, expf, sinf, logf), the FFT
and the series. Scalars that the Fortran driver printed (10 digits, es17.9e3) are compared with rtol 1e-9 (PRINT; measured maximum 4.7e-10,
which is the rounding of the print). Before 2026-11-28 the stages had these tolerances and measured differences:
    noise      rtol 1e-6   (gasdev with a float64 logarithm differed by up to 2 float32 ulp; measured 1.7e-7)
    windowed   rtol 1e-5   (float32 pow and exp from numpy, not the C runtime; measured 1.5e-6)
    spect      rtol 1e-5   (spect_amp in float64, Fortran float32; measured 1.6e-6)
    fft, scaled, acc   2e-6 of the stage's peak (measured 6e-7), and displacement 2e-4 of its peak (measured 1.1e-4), the double
        integral of the series difference.
"""

from functools import lru_cache

import numpy as np
import pytest

from _ref import REF, read_name_values
from smsim.oscillator import rs_calc
from smsim.params import read_params
from smsim.rng import Rng, iseed_from_seed
from smsim.spectrum import setup_run
from smsim.timedomain import acc2vd, acc_ts, gm_td
from smsim.window import get_npts_for_td_calcs

HARNESS = REF.parent / "harness"
TWOPI = np.float32(6.2831853072)
PRINT = 1e-9  # the Fortran values have 10 significant digits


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
    run = setup_run(p, mag, 20.0, rrup=0.0)  # a_ts_drvr leaves rrup = 0
    grid = get_npts_for_td_calcs(p, run)
    return p, run, grid


@lru_cache(maxsize=None)
def fortran(label):
    p, run, grid = setup(label)
    n, nn = grid.npw2, grid.nstop - grid.nstart + 1
    sizes = dict(noise=nn, windowed=n, fft=n, spect=n // 2, scaled=n, acc1=n, acc2=n, acc3=n,
                 acc_save=n, vel_save=n, dis_save=n)
    raw = np.fromfile(REF / f"ats_{label}.bin", dtype="<f4")
    off, out = 0, {}
    for k, s in sizes.items():
        out[k] = raw[off:off + s]
        off += s
    assert off == raw.size
    txt = {k: np.array(v, dtype=float) for k, v in read_name_values(REF / f"ats_{label}.txt").items()}
    return out, txt


@lru_cache(maxsize=None)
def python(label):
    p, run, grid = setup(label)
    rng = Rng(iseed_from_seed(p.seed))
    stages = {}
    acc = [acc_ts(p, run, grid, rng, stages)]
    acc += [acc_ts(p, run, grid, rng) for _ in range(2)]
    return stages, acc


def peak_close(got, want, what):
    """Equal as float32 arrays (the Fortran arrays are binary float32 files)."""
    np.testing.assert_array_equal(np.asarray(got, dtype=np.float32), np.asarray(want, dtype=np.float32), err_msg=what)


@pytest.mark.parametrize("label", list(CASES))
def test_sample_counts(label):
    p, run, g = setup(label)
    f, t = fortran(label)
    s = t["scalars"]
    assert (g.nstart, g.nstop, g.npw2, g.ntaper) == (s[0], s[1], s[2], s[4])
    np.testing.assert_allclose([g.te, run.rmod, run.scale.am0, run.scale.fa, run.scale.fb, g.dursource, g.durpath,
                                g.tshift], s[[3, 5, 6, 7, 8, 9, 10, 11]], rtol=PRINT)  # measured 3.0e-10


@pytest.mark.parametrize("label", list(CASES))
def test_noise_and_window(label):
    f, _ = fortran(label)
    st, _ = python(label)
    peak_close(st["noise"], f["noise"], "noise")
    peak_close(st["windowed"], f["windowed"], "windowed")


@pytest.mark.parametrize("label", list(CASES))
def test_spectrum_stages(label):
    f, t = fortran(label)
    st, _ = python(label)
    peak_close(st["fft"], f["fft"], "fft of windowed noise")
    np.testing.assert_allclose(st["sqrt_avgsqamp"], t["avgsq"][1], rtol=PRINT, err_msg="sqrt(avgsqamp)")  # measured 2.0e-10
    peak_close(st["spect"], f["spect"], "spect_amp at bins")
    peak_close(st["scaled"], f["scaled"], "shaped spectrum")


@pytest.mark.parametrize("label", list(CASES))
def test_acceleration_series_and_pga(label):
    f, t = fortran(label)
    _, acc = python(label)
    for k in range(3):
        peak_close(acc[k], f[f"acc{k + 1}"], f"acc sim {k + 1}")
    pga = np.array([np.abs(a).max() for a in acc])
    np.testing.assert_allclose(pga, t["scalars"][12:15], rtol=PRINT, err_msg="peak acceleration")  # measured 2.1e-10


@pytest.mark.parametrize("label", list(CASES)[:2])
def test_response_spectrum(label):
    """rs_calc (rdrvaa) at 20 periods on the Fortran acc1, then on the Python acc1."""
    p, run, grid = setup(label)
    f, t = fortran(label)
    _, acc = python(label)
    per = t["per"].astype(np.float32)
    omega = TWOPI / per
    want = np.array([t["rd"], t["rv"], t["aa"], t["psv"]])
    from_fortran_acc = np.array([rs_calc(f["acc1"], om, 0.05, p.dt, 0.0, 0.0, False) for om in omega]).T
    np.testing.assert_allclose(from_fortran_acc, want[:3], rtol=PRINT, err_msg="rs_calc on the Fortran series")  # measured 4.0e-10
    from_python_acc = np.array([rs_calc(acc[0], om, 0.05, p.dt, 0.0, 0.0, False) for om in omega]).T
    np.testing.assert_allclose(from_python_acc, want[:3], rtol=PRINT, err_msg="rs_calc on the Python series")  # measured 4.0e-10


@pytest.mark.parametrize("label", list(CASES)[:2])
def test_gm_td(label):
    p, run, grid = setup(label)
    f, t = fortran(label)
    per = t["per"].astype(np.float32)
    res = gm_td(p, run, grid, Rng(iseed_from_seed(p.seed)), per, 0.05, True, 2, nsims=3)
    g = t["gm_scalars"]
    got = [res.pgasim, res.pgasim_std, res.pgvsim, res.pgvsim_std, res.pgdsim, res.pgdsim_std, res.arias,
           res.arias_std, res.pgasimgm, res.pgasimgm_fctr, res.pgvsimgm, res.pgvsimgm_fctr, res.pgdsimgm,
           res.pgdsimgm_fctr, res.ariasgm, res.ariasgm_fctr, res.dur_75_05, res.dur_75_05gm, res.dur_95_05,
           res.dur_95_05gm]
    # measured maxima: scalars 4.0e-10 (including the standard deviations of 3 values, which cancel digits), psvsim 4.5e-10, psvsimgm 4.7e-10,
    # psvsim_std 4.1e-10, psvsimgm_fctr 3.8e-10
    np.testing.assert_allclose(got, g, rtol=PRINT, err_msg="gm_td scalars")
    np.testing.assert_allclose(res.psvsim, t["gm_psvsim"], rtol=PRINT)
    np.testing.assert_allclose(res.psvsimgm, t["gm_psvsimgm"], rtol=PRINT)
    np.testing.assert_allclose(res.psvsim_std, t["gm_psvsim_std"], rtol=PRINT)
    np.testing.assert_allclose(res.psvsimgm_fctr, t["gm_psvsimgm_fctr"], rtol=PRINT)
    peak_close(res.acc_save, f["acc_save"], "acc_save")
    peak_close(res.vel_save, f["vel_save"], "vel_save")
    # The series are equal, so the displacement, a double integral of the series, is equal too (the former 2e-4 of its peak was that
    # double integral of a series difference of 2.5e-7 of the acceleration peak).
    peak_close(res.dis_save, f["dis_save"], "dis_save")
    # With the Fortran series as input, velocity and displacement are identical to float32.
    _, vel, dis = acc2vd(f["acc_save"], p.dt)
    np.testing.assert_array_equal(vel, f["vel_save"])
    np.testing.assert_array_equal(dis, f["dis_save"])


@pytest.mark.parametrize("label", list(CASES)[:2])
def test_gm_td_sd_sims_file(label, tmp_path):
    """SD_sims.out, the per-simulation file that gm_td writes: headings and the psv/omega rows, token by token.

    Every row is divided by the omega of the last period, as the Fortran statement does. Numbers may differ by
    1 unit of the last printed digit (measured maximum 1.0; 5 numbers of several hundred differ by that). Before, the
    series differed from Fortran at 1e-6 of the peak and the allowance was 1.5 units plus 3e-5 relative.
    """
    from _cmp import compare_text, ulp
    p, run, grid = setup(label)
    f, t = fortran(label)
    per = t["per"].astype(np.float32)
    out = tmp_path / "SD_sims.out"
    gm_td(p, run, grid, Rng(iseed_from_seed(p.seed)), per, 0.05, True, 2, nsims=3, sd_sims=out)
    want = (REF / f"ats_{label}_SD_sims.out").read_text()
    compare_text(out.read_text(), want, "SD_sims.out",
                 tol=lambda n, k, tok: (1.001 * ulp(tok) if n > 1 and k > 0 else None),
                 skip=("zzz",))
    assert out.read_text().splitlines()[0].split()[:3] == ["isim", "SD__0.050", "SD__0.066"]
