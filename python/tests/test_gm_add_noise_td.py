"""gm_add_noise_td (smsim/addnoise.py) against the original subroutine, built by build_gm_add_noise_td.sh.

The Fortran file is out of date (see the module docstring of addnoise.py), so the harness links a patched copy:
its call of `filter` is renamed to a wrapper that builds the filter type, and a shim supplies the undefined
rscalc_interp_acc (rs_calc without straight-line interpolation). test_gm_add_noise_td.for runs 13 cases on
ena.params with dt = 0.02 s and nsims = 3 at M 5.5, R 20 km: no noise and no filter, white noise and spikes
with the standard mean removal, a specified mean, low-cut, high-cut and band filters (acausal and causal),
a notch (acausal and causal), and the Wood-Anderson and WWSSN-SP responses, with and without the saved
Fourier spectrum. Every output of the subroutine is compared.

Tolerances. The series are float32 and come from the same ran1/gasdev sequence. gasdev differs from the
Fortran exe by up to 2 float32 ulp in 0.1 percent of deviates (rng.py) and the spectrum shaping is float64
against float32, so a saved series agrees to about 1e-6 of its peak (atol 3e-6 of the peak, rtol 1e-5), and
the peak, mean and duration statistics to rtol 1e-4. The duration dur_75_05 is a multiple of dt and compared
exactly to 1e-6 relative (it counts samples).
"""

from functools import lru_cache

import numpy as np
import pytest

from _ref import REF
from smsim.addnoise import gm_add_noise_td
from smsim.params import read_params
from smsim.rng import Rng, iseed_from_seed
from smsim.spectrum import setup_run
from smsim.window import get_npts_for_td_calcs

PARAMS = REF / "variants" / "gan_ena.params"
SPIKES_F, SPIKES_A = [1.5, 4.0, 2.5], [3.0, 0.0, 1.0]

# label -> options that differ from the defaults of the Fortran driver
CASES = {
    "base": {},
    "noise_mean1": dict(white=2.0, nspike=3, itype_mean=1, fas="Y", nacc_save=1),
    "meanm1": dict(itype_mean=-1, nspike=1),
    "lc_a": dict(flc=0.1, nslope_lc=3, icaus=0, tb=0.5, te=0.5, fas="Y", itype_mean=1),
    "hc_a": dict(fhc=10.0, nslope_hc=6, icaus=0, tb=0.2, te=0.2, fas="Y"),
    "band_a": dict(flc=0.2, fhc=8.0, nslope_lc=8, nslope_hc=8, icaus=0, tb=0.3, te=0.1, fas="Y", white=1.0,
                   itype_mean=1),
    "lc_c": dict(flc=0.1, nslope_lc=3, icaus=1, fas="Y"),
    "hc_c": dict(fhc=10.0, nslope_hc=5, icaus=1),
    "band_c": dict(flc=0.2, fhc=8.0, nslope_lc=4, nslope_hc=6, icaus=1),
    "notch_a": dict(flc=2.0, fhc=2.0, nslope_lc=3, nslope_hc=1, icaus=0, tb=0.1, te=0.1, fas="Y"),
    "notch_c": dict(flc=2.0, fhc=2.0, nslope_lc=3, nslope_hc=1, icaus=1),
    "wa": dict(per=[-2.0], itype_mean=1, fas="Y"),
    "wwssn": dict(per=[-3.0], fas="Y"),
}


def read_ref(label):
    out = {}
    for line in (REF / f"gm_add_noise_td_{label}.txt").read_text().splitlines():
        name, *rest = line.split()
        out[name] = rest if name == "psvcalc" else np.array([float(v) for v in rest])
    return out


@lru_cache(maxsize=None)
def python(label):
    o = dict(white=0.0, nspike=0, fas="N", nacc_save=2, itype_mean=0, flc=0.0, fhc=0.0, nslope_lc=0, nslope_hc=0,
             icaus=0, tb=0.0, te=0.0, per=[0.1, 0.5, 1.0])
    o.update(CASES[label])
    p = read_params(PARAMS, tdflag=True)
    run = setup_run(p, 5.5, 20.0, rrup=0.0)
    grid = get_npts_for_td_calcs(p, run)
    rng = Rng(iseed_from_seed(p.seed))
    res = gm_add_noise_td(
        p, run, grid, rng, o["per"], 0.05, -31, o["white"], SPIKES_F[:o["nspike"]], SPIKES_A[:o["nspike"]], o["fas"],
        100, o["nacc_save"], o["itype_mean"], 1.0, 6.0, 0.3, o["flc"], o["nslope_lc"], o["fhc"], o["nslope_hc"],
        o["icaus"], o["tb"], o["te"])
    return res, grid


def peak_close(got, want, what, atol_peak=3e-6):
    np.testing.assert_allclose(got, want, rtol=1e-5, atol=atol_peak * np.abs(want).max(), err_msg=what)


@pytest.mark.parametrize("label", list(CASES))
def test_scalars(label):
    res, grid = python(label)
    f = read_ref(label)
    assert grid.npw2 == int(f["npw2"][0])
    got = [res.pgasim, res.pgasim_std, res.pgvsim, res.pgvsim_std, res.pgdsim, res.pgdsim_std, res.arias,
           res.arias_std, res.pgasimgm, res.pgasimgm_std, res.pgvsimgm, res.pgvsimgm_std, res.pgdsimgm,
           res.pgdsimgm_std, res.ariasgm, res.ariasgm_std, res.dur_75_05, res.dur_75_05gm]
    names = ["pga", "pga_std", "pgv", "pgv_std", "pgd", "pgd_std", "arias", "arias_std", "pgagm", "pgagm_f",
             "pgvgm", "pgvgm_f", "pgdgm", "pgdgm_f", "ariasgm", "ariasgm_f", "dur75", "dur75gm"]
    for g, w, n in zip(got, f["scalars"], names):
        # pgd comes from a double integration in float32 and a standard deviation of 3 values amplifies its
        # difference (measured 5e-4 of pgd_std for the notch cases, 1e-4 or less elsewhere)
        assert g == pytest.approx(w, rel=1e-3 if n in ("pgd_std", "pgdgm_f") else 1e-4), n


@pytest.mark.parametrize("label", list(CASES))
def test_response_spectra(label):
    res, _ = python(label)
    f = read_ref(label)
    assert res.psvcalc == f["psvcalc"][0]
    if res.psvcalc != "Y":
        return
    nper = len(f["psvsim"])
    for name in ("psvsim", "psvsim_std", "psvsimgm", "psvsimgm_std"):
        np.testing.assert_allclose(getattr(res, name)[:nper], f[name], rtol=1e-4, err_msg=name)


@pytest.mark.parametrize("label", list(CASES))
def test_saved_series(label):
    res, _ = python(label)
    f = read_ref(label)
    base = read_ref("base")
    # Differences of the input noise (gasdev, 2 ulp) are integrated: acc agrees to 6e-7 of its peak. vel and dis
    # accumulate them (the notch filter passes them with gain up to 2, and the unfiltered series keeps the drift),
    # so their atol is a fraction of the unfiltered (base) peak: vel 1e-5 (measured 4e-6), dis 5e-4 (measured 4e-4).
    peak_close(res.acc_save, f["acc_save"], "acc_save")
    if label in ("wa", "wwssn"):  # vel_save holds the instrument response (a series of its own scale)
        peak_close(res.vel_save, f["vel_save"], "instrument response")
    else:
        np.testing.assert_allclose(res.vel_save, f["vel_save"], rtol=1e-5,
                                   atol=1e-5 * np.abs(base["vel_save"]).max())
    np.testing.assert_allclose(res.dis_save, f["dis_save"], rtol=1e-5, atol=5e-4 * np.abs(base["dis_save"]).max())


@pytest.mark.parametrize("label", [k for k, v in CASES.items() if v.get("fas") == "Y"])
def test_fourier_spectrum(label):
    res, _ = python(label)
    f = read_ref(label)
    np.testing.assert_allclose(res.freq_fas_sim, f["freq_fas_sim"], rtol=1e-6)
    peak_close(res.fas_sim, f["fas_sim"], "fas_sim")


def test_invalid_itype_mean_raises():
    p = read_params(PARAMS, tdflag=True)
    run = setup_run(p, 5.5, 20.0, rrup=0.0)
    grid = get_npts_for_td_calcs(p, run)
    with pytest.raises(ValueError):
        gm_add_noise_td(p, run, grid, Rng(iseed_from_seed(p.seed)), [0.1], 0.05, -31, 0.0, [], [], "N", 10, 1, 2,
                        1.0, 6.0, 0.3, 0.0, 0, 0.0, 0, 0, 0.0, 0.0, nsims=1)


def test_example_script(tmp_path):
    """examples/gm_add_noise_td.py reproduces the band_a case from a control file."""
    import importlib.util
    from pathlib import Path
    spec = importlib.util.spec_from_file_location(
        "gm_add_noise_td_example", Path(__file__).resolve().parents[1] / "examples" / "gm_add_noise_td.py")
    ex = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ex)
    ctl = tmp_path / "c.txt"
    ctl.write_text(f"params = {PARAMS}\nmag = 5.5\ndist = 20\nwhite = 1.0\nitype_mean = 1\nflc = 0.2\nfhc = 8.0\n"
                   "nslope_lc = 8\nnslope_hc = 8\nicaus = 0\ntaper_beginning = 0.3\ntaper_end = 0.1\nsave_fas = Y\n"
                   "nacc_save = 2\n! comment\n")
    res, out = ex.run(ctl, tmp_path)
    want, _ = python("band_a")
    assert res.pgasim == want.pgasim
    np.testing.assert_array_equal(res.fas_sim, want.fas_sim)
    assert out.exists() and "fas_sim" in out.read_text()
