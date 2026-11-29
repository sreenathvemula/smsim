"""Every SMSIM program of python/examples with the fast numerics (smsim.fast.drivers.use_fast) against the gfortran files.

The cases are those of the tests of the exact programs: the same control files, the same params files and the same Fortran output
files (reference/data/<program>_fortran, reference/data/loops, reference/data/ratios and so on). The fast program must write the
same files, with the same lines and the same non-numeric tokens, and every number must agree with the Fortran number to the
tolerance written next to the program (REL_*). A number passes if it differs by at most 1.001 units of its last printed digit (the
noise of the printing) or by the relative tolerance, or, for time series and Fourier spectra (norm 'col'), by the tolerance times
the largest value of its column. The largest differences measured on 2026-11-29 are in the comments of the constants, and
`test_report` prints all of them (pytest -s).

Where Fortran itself stops (a wrong date, a missing file, an invalid option) the fast program raises the same stop with the same
message, because the control logic is that of the example program and only the numerical routines and the output editing are
replaced.
"""

import shutil
import numpy as np
import sys
from pathlib import Path

import pytest

from _drv1cmp import output_names, stage
from _fast_cmp import diff_stats
from _loopcmp import compare_case, fortran_dir, load_example, output_files, run_case
from _ref import REF, RUN_ENA, stage_ena_rv_params
from smsim.fast.drivers import use_fast

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
sys.path.insert(0, str(EXAMPLES))
HARNESS = REF.parent / "harness"
MEASURED = {}


def check_files(tag, names, py_dir, fo_dir, rel_tol, series_tol=None):
    """Compare the files in names; rel_tol for tables, series_tol (default rel_tol) for series and Fourier spectra."""
    for fname in names:
        py = (Path(py_dir) / fname).read_text()
        fo = (Path(fo_dir) / fname).read_text()
        col = ("avd" in fname) or ("freq(hz)" in fo)
        # first data line of a Fourier-spectra file, token 10: E(fa^2)^1/2 / E(fa) of the f = 0 bin, a ratio of round-off sized
        # numbers (the mean of the series is zero to 1e-7 of its rms), anywhere between 1 and sqrt(nsims)
        ignore = {(4, 10)} if "freq(hz)" in fo else ()
        rel, ulps = diff_stats(py, fo, f"{tag}/{fname}", norm="col" if col else None, ignore=ignore)
        MEASURED[f"{tag}/{fname}"] = (rel, ulps, "series and spectra (of column maximum)" if col else "tables")
        tol = (series_tol if series_tol is not None else rel_tol) if col else rel_tol
        assert rel <= tol, f"{tag}/{fname}: relative difference {rel:.3g} above {tol:.3g}"


# ------------------------------------------------------------------------------------------------ fas_drvr
import fas_drvr  # noqa: E402

FAS = HARNESS / "fas_drvr_ctl"
FAS_FO = REF / "fas_drvr_fortran"
# measured 2.6e-6 (float32 against float64 evaluation of the spectrum), tables only
REL_FAS = 5e-6


@pytest.mark.parametrize("name", sorted(p.stem for p in FAS.glob("*.ctl")))
def test_fas_drvr(name, tmp_path):
    stage(REF / "drv1_params", FAS_FO / name, tmp_path)
    with use_fast(fas_drvr):
        fas_drvr.run_driver((FAS / f"{name}.ctl").read_text().splitlines(), workdir=tmp_path, echo=False)
    want = output_names(FAS_FO / name)
    assert output_names(tmp_path) == want
    check_files(f"fas_drvr {name}", want, tmp_path, FAS_FO / name, REL_FAS)


# ------------------------------------------------------------------------------------------------ fas_td_drvr
import fas_td_drvr  # noqa: E402

FASTD = HARNESS / "fas_td_drvr_ctl"
FASTD_FO = REF / "fas_td_drvr_fortran"
# measured: tables 0 (every number within 1 printed unit), series and Fourier spectra 4.4e-5 of the column maximum
REL_FASTD = 1e-5
REL_FASTD_COL = 1e-4


@pytest.mark.parametrize("name", sorted(p.stem for p in FASTD.glob("*.ctl")))
def test_fas_td_drvr(name, tmp_path):
    stage(REF / "drv1_params", FASTD_FO / name, tmp_path)
    with use_fast(fas_td_drvr):
        fas_td_drvr.run_driver((FASTD / f"{name}.ctl").read_text().splitlines(), workdir=tmp_path, echo=False)
    want = output_names(FASTD_FO / name)
    assert output_names(tmp_path) == want
    check_files(f"fas_td_drvr {name}", want, tmp_path, FASTD_FO / name, REL_FASTD, REL_FASTD_COL)


# ------------------------------------------------------------------------------------------------ gm_td_drvr
import gm_td_drvr  # noqa: E402

GMTD = HARNESS / "gm_td_drvr_ctl"
GMTD_FO = REF / "gm_td_drvr_fortran"
# measured: tables 2.1e-6 (SD_sims.out), saved series 4.4e-5 of the column maximum
REL_GMTD = 1e-5
REL_GMTD_COL = 1e-4


@pytest.mark.parametrize("name", sorted(p.stem for p in GMTD.glob("*.ctl")))
def test_gm_td_drvr(name, tmp_path):
    stage(REF / "drv1_params", GMTD_FO / name, tmp_path)
    with use_fast(gm_td_drvr):
        gm_td_drvr.run_driver((GMTD / f"{name}.ctl").read_text().splitlines(), workdir=tmp_path, echo=False)
    want = output_names(GMTD_FO / name)
    assert output_names(tmp_path) == want
    check_files(f"gm_td_drvr {name}", want, tmp_path, GMTD_FO / name, REL_GMTD, REL_GMTD_COL)


# ------------------------------------------------------------------------------------------------ tbl_rv_drvr
import tbl_rv_drvr  # noqa: E402

TBL = HARNESS / "tbl_rv_drvr_ctl"
TBL_FO = REF / "tbl_rv_drvr_fortran"
# measured 9.96e-4 (tbl_1p00.tbl of pga_pgv_psa: the moments are converged integrals, Fortran stops at eps_int = 1e-5)
REL_TBL = 2e-3


@pytest.mark.parametrize("name", sorted(p.stem for p in TBL.glob("*.ctl")))
def test_tbl_rv_drvr(name, tmp_path):
    stage(REF / "drv1_params", TBL_FO / name, tmp_path)
    shutil.copy(TBL / f"{name}.ctl", tmp_path / "tbl_rv_drvr.ctl")
    stdin = TBL / f"{name}.stdin"
    lines = stdin.read_text().splitlines() if stdin.exists() else [""]
    with use_fast(tbl_rv_drvr):
        tbl_rv_drvr.run_driver(lines, workdir=tmp_path, echo=False)
    want = [w for w in output_names(TBL_FO / name) if w not in ("tbl_rv_drvr.ctl", "stdin.txt")]
    got = [g for g in output_names(tmp_path) if g != "tbl_rv_drvr.ctl"]
    assert got == want
    check_files(f"tbl_rv_drvr {name}", want, tmp_path, TBL_FO / name, REL_TBL)


# ------------------------------------------------------------------------------------------------ loop programs
def loop_case(prog, group, name, tmp_path, rel_tol):
    ex = load_example(prog)
    with use_fast(ex):
        err = run_case(ex, group, name, tmp_path)
    assert err is None, repr(err)
    check_files(f"{prog} {name}", output_files(group, name), tmp_path, fortran_dir(group, name), rel_tol)


def loop_stop(prog, group, name, tmp_path, rel_tol):
    ex = load_example(prog)
    with use_fast(ex):
        err = run_case(ex, group, name, tmp_path)
    assert isinstance(err, ex.StopRun), repr(err)
    screen = (fortran_dir(group, name) / "screen.txt").read_text()
    for line in str(err).splitlines():
        assert " ".join(line.split()) in " ".join(screen.split()), f"{line!r} not in the Fortran screen output"
    check_files(f"{prog} {name}", output_files(group, name), tmp_path, fortran_dir(group, name), rel_tol)


FMRSK_CASES = ["fas_freq_ind", "fas_period_ind", "fas_freq_log", "fas_period_log", "fas_zero", "fas_wna"]
FMRSK_STOPS = ["fas_baddate", "fas_neg_freq", "fas_zero_period"]
# measured 3.6e-7
REL_FMRSK = 1e-6


@pytest.mark.parametrize("name", FMRSK_CASES)
def test_fmrsk_loop_fas_drvr(name, tmp_path):
    loop_case("fmrsk_loop_fas_drvr", "fmrsk_fas", name, tmp_path, REL_FMRSK)


@pytest.mark.parametrize("name", FMRSK_STOPS)
def test_fmrsk_loop_fas_drvr_stop(name, tmp_path):
    loop_stop("fmrsk_loop_fas_drvr", "fmrsk_fas", name, tmp_path, REL_FMRSK)


TD_CASES = ["td_basic", "td_full", "td_nper0", "td_uniform", "td_sumname_is_params", "td_wna", "td_ofr", "td_stafford",
            "td_staffordc", "td_longper"]
TD_STOPS = ["td_baddate", "td_badperlog", "td_perneg", "td_nopars"]
# measured 7.4e-6 (SD_sims.out of td_longper)
REL_TMRSK_TD = 2e-5


@pytest.mark.parametrize("name", TD_CASES)
def test_tmrsk_loop_td_drvr(name, tmp_path):
    loop_case("tmrsk_loop_td_drvr", "tmrsk_td", name, tmp_path, REL_TMRSK_TD)


@pytest.mark.parametrize("name", TD_STOPS)
def test_tmrsk_loop_td_drvr_stop(name, tmp_path):
    loop_stop("tmrsk_loop_td_drvr", "tmrsk_td", name, tmp_path, REL_TMRSK_TD)


RV_CASES = ["sktmr_less", "perosc_all", "perosc_all_full", "sktrm_full", "stkmr_params_stress", "skmrt_rs", "ktmrs",
            "wna_params", "wna_xfff", "stafford_optimal", "stafford_convenience", "ena_k006", "ofr", "sumname_is_params",
            "colname_is_params"]
RV_STOPS = ["badorder", "badperosc", "baddate", "noparams"]
# measured 5.9e-4 (wna_params.col: deltay and the quantities built on it, see README_fast.md)
REL_RV = 1.2e-3


@pytest.mark.parametrize("name", RV_CASES)
def test_tmrsk_loop_rv_drvr(name, tmp_path):
    loop_case("tmrsk_loop_rv_drvr", "tmrsk_rv", name, tmp_path, REL_RV)


@pytest.mark.parametrize("name", RV_STOPS)
def test_tmrsk_loop_rv_drvr_stop(name, tmp_path):
    loop_stop("tmrsk_loop_rv_drvr", "tmrsk_rv", name, tmp_path, REL_RV)


TSK_CASES = ["tsk_kst", "tsk_kts", "tsk_skt", "tsk_stk", "tsk_tks", "tsk_tsk", "tsk_perosc", "tsk_log_params",
             "tsk_log_stress"]
TSK_STOPS = ["tsk_baddate", "tsk_badorder"]
# measured 3.5e-4 (tsk_log_params.col)
REL_TSK = 7e-4


@pytest.mark.parametrize("name", TSK_CASES)
def test_tsk_rv_drvr(name, tmp_path):
    loop_case("TSKfromLoop_MRfromFile_rv_drvr", "tsk", name, tmp_path, REL_TSK)


@pytest.mark.parametrize("name", TSK_STOPS)
def test_tsk_rv_drvr_stop(name, tmp_path):
    loop_stop("TSKfromLoop_MRfromFile_rv_drvr", "tsk", name, tmp_path, REL_TSK)


def test_tsk_rv_drvr_missing_mr_file(tmp_path):
    ex = load_example("TSKfromLoop_MRfromFile_rv_drvr")
    with use_fast(ex):
        err = run_case(ex, "tsk", "tsk_nomrfile", tmp_path)
    assert isinstance(err, EOFError), repr(err)
    compare_case("tsk", "tsk_nomrfile", tmp_path, lambda f: 0.0)


SEA = "tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params"
SEA_CASES = ["sea_stkmr", "sea_sktmr_full", "sea_sktrm", "sea_skmrt", "sea_ktmrs", "sea_logperiods"]
SEA_STOPS = ["sea_badorder", "sea_nosamples"]
# measured 4.0e-3 (sea_sktmr_full.col, columns dk-delta and avib_lp99, which amplify the moment error: deltay = sqrt(1 - m1^2/(m0 m2)))
REL_SEA = 8e-3


@pytest.mark.parametrize("name", SEA_CASES)
def test_sea22_rv_drvr(name, tmp_path):
    loop_case(SEA, "sea22", name, tmp_path, REL_SEA)


@pytest.mark.parametrize("name", SEA_STOPS)
def test_sea22_rv_drvr_stop(name, tmp_path):
    loop_stop(SEA, "sea22", name, tmp_path, REL_SEA)


# ------------------------------------------------------------------------------------------------ gm_rv_drvr
import gm_rv_drvr  # noqa: E402

GMRV = {
    "ind": ["ind.sum", "ind_m5.col", "ind_m6.col"],
    "logsp": ["logsp.sum", "logsp_m6.col", "logsp_m6_pavd.col", "logsp_m5.col", "logsp_m5_pavd.col"],
    "nospec": ["nospec.sum"],
    "dots": ["ena.v2.test.gmrv.sum", "ena.v2.test.m5.00r005.4_rs.rv.col", "ena.v2.test.m5.00r050.0_rs.rv.col",
             "ena.v2.test.m6.00r300.1_rs.rv.col", "ena.v2.test.m6.00r02000_rs.rv.col",
             "ena.v2.test.m5.00r12000_rs.rv.col"],
    "retry": ["retry.sum", "ena.v2.test.m6.00r020.8_rs.rv.col", "ena.v2.test.m6.00r020.8_pavd.rv.col"],
}
# measured: see test_report
REL_GMRV = 2e-4
REL_GMRV_DOTS = 8e-3  # measured 5.9e-3: PGD of M 5 at 12000 km (amom0 1.1e-3, nz 2.8e-3; the Fortran integral stops at eps_int)


@pytest.mark.parametrize("name", list(GMRV))
def test_gm_rv_drvr(name, tmp_path):
    stage_ena_rv_params(tmp_path)  # ena.v2.test.params with the pars files named without a folder, as the Fortran run had them
    lines = (HARNESS / "gm_rv_drvr_ctl" / f"{name}.ctl").read_text().splitlines()
    with use_fast(gm_rv_drvr):
        gm_rv_drvr.run_driver(lines, workdir=tmp_path, echo=False)
    check_files(f"gm_rv_drvr {name}", GMRV[name], tmp_path, REF / "gmrv_fortran" / name, REL_GMRV_DOTS if name == "dots" else REL_GMRV)


# ------------------------------------------------------------------------------------------------ a_ts_drvr
ATS_FO = REF / "ats_fortran"
ATS_CASES = sorted(p.name for p in ATS_FO.iterdir() if p.is_dir())
REL_ATS = 1e-5
REL_ATS_SMC = 1.1e-3  # the smc file holds four significant digits: a difference of one printed unit is 1e-3 of a value


def read_smc_data(path):
    lines = Path(path).read_text().splitlines()
    ints = [int(lines[11 + i][k:k + 10]) for i in range(6) for k in range(0, 80, 10)]
    data = []
    for ln in lines[27 + ints[15]:]:
        data += [float(ln[k:k + 10]) for k in range(0, len(ln), 10) if ln[k:k + 10].strip()]
    return np.array(data)


@pytest.mark.parametrize("name", ATS_CASES)
def test_a_ts_drvr(name, tmp_path):
    import a_ts_drvr

    extra = list((REF / "variants").glob("*.params")) + [REF / "ena_abs_pars.params"] + list(RUN_ENA.glob("*"))
    for f in extra + list((REF / "variants").glob("*.pars")):
        shutil.copy(f, tmp_path / f.name)
    shutil.copy(HARNESS / "a_ts_drvr_ctl" / f"{name}.ctl", tmp_path / "a_ts_drvr.ctl")
    with use_fast(a_ts_drvr):
        res = a_ts_drvr.run(str(tmp_path / "a_ts_drvr.ctl"), tmp_path)
    rel, ulps = diff_stats(Path(res.sum_file).read_text(), (ATS_FO / name / "a_ts_drvr.sum").read_text(), f"{name}/summary")
    MEASURED[f"a_ts_drvr {name}/summary"] = (rel, ulps, "tables")
    assert rel <= REL_ATS, rel
    for smc in sorted((ATS_FO / name).glob("*.smc")):
        a, b = read_smc_data(tmp_path / smc.name), read_smc_data(smc)
        assert a.size == b.size
        d = np.abs(a - b).max() / np.abs(b).max()
        MEASURED[f"a_ts_drvr {name}/{smc.name}"] = (d, 0, "series and spectra (of column maximum)")
        assert d <= REL_ATS_SMC, d


# ------------------------------------------------------------------------------------------------ gm_add_noise_td
import test_gm_add_noise_td as gan_exact  # noqa: E402
from smsim.fast.addnoise import gm_add_noise_td_fast  # noqa: E402
from smsim.params import read_params  # noqa: E402
from smsim.rng import Rng, iseed_from_seed  # noqa: E402
from smsim.spectrum import setup_run  # noqa: E402
from smsim.window import get_npts_for_td_calcs  # noqa: E402

# measured: see test_report (gm_add_noise_td lines)
REL_GAN = 1e-3


def gan_fast(label):
    o = dict(white=0.0, nspike=0, fas="N", nacc_save=2, itype_mean=0, flc=0.0, fhc=0.0, nslope_lc=0, nslope_hc=0,
             icaus=0, tb=0.0, te=0.0, per=[0.1, 0.5, 1.0])
    o.update(gan_exact.CASES[label])
    p = read_params(gan_exact.PARAMS, tdflag=True)
    run = setup_run(p, 5.5, 20.0, rrup=0.0)
    grid = get_npts_for_td_calcs(p, run)
    return gm_add_noise_td_fast(
        p, run, grid, Rng(iseed_from_seed(p.seed)), o["per"], 0.05, -31, o["white"], gan_exact.SPIKES_F[:o["nspike"]],
        gan_exact.SPIKES_A[:o["nspike"]], o["fas"], 100, o["nacc_save"], o["itype_mean"], 1.0, 6.0, 0.3, o["flc"],
        o["nslope_lc"], o["fhc"], o["nslope_hc"], o["icaus"], o["tb"], o["te"]), grid


def rel_err(got, want):
    got, want = np.atleast_1d(np.asarray(got, float)), np.atleast_1d(np.asarray(want, float))
    if not want.size:
        return 0.0
    d = np.abs(got - want)
    return float(np.max(np.where(want == 0.0, d, d / np.where(want == 0.0, 1.0, np.abs(want)))))  # a zero Fortran value: absolute


@pytest.mark.parametrize("label", list(gan_exact.CASES))
def test_gm_add_noise_td(label):
    res, grid = gan_fast(label)
    f = gan_exact.read_ref(label)
    base = gan_exact.read_ref("base")
    assert grid.npw2 == int(f["npw2"][0])
    got = [res.pgasim, res.pgasim_std, res.pgvsim, res.pgvsim_std, res.pgdsim, res.pgdsim_std, res.arias, res.arias_std,
           res.pgasimgm, res.pgasimgm_std, res.pgvsimgm, res.pgvsimgm_std, res.pgdsimgm, res.pgdsimgm_std, res.ariasgm,
           res.ariasgm_std, res.dur_75_05, res.dur_75_05gm]
    e = {"scalars": rel_err(got, f["scalars"])}
    assert res.psvcalc == f["psvcalc"][0]
    if res.psvcalc == "Y":
        nper = len(f["psvsim"])
        e["psv"] = max(rel_err(getattr(res, n)[:nper], f[n]) for n in ("psvsim", "psvsim_std", "psvsimgm", "psvsimgm_std"))
    # saved series: peak-normalised for acc (and the instrument response), against the unfiltered peak for vel and dis
    # (the notch filter and the unfiltered drift carry the difference of the noise), as in test_gm_add_noise_td.py
    e["acc_save"] = float(np.abs(res.acc_save - f["acc_save"]).max() / np.abs(f["acc_save"]).max())
    vel_norm = np.abs(f["vel_save"]).max() if label in ("wa", "wwssn") else np.abs(base["vel_save"]).max()
    e["vel_save"] = float(np.abs(res.vel_save - f["vel_save"]).max() / vel_norm)
    e["dis_save"] = float(np.abs(res.dis_save - f["dis_save"]).max() / np.abs(base["dis_save"]).max())
    if gan_exact.CASES[label].get("fas") == "Y":
        e["fas_sim"] = float(np.abs(res.fas_sim - f["fas_sim"]).max() / np.abs(f["fas_sim"]).max())
        e["freq"] = rel_err(res.freq_fas_sim, f["freq_fas_sim"])
    for k, v in e.items():
        MEASURED[f"gm_add_noise_td {label}/{k}"] = (v, 0, k)
    bad = {k: v for k, v in e.items() if v > REL_GAN}
    assert not bad, bad


def test_gm_add_noise_td_example_script(tmp_path):
    """examples/gm_add_noise_td.py with use_fast reproduces the band_a case from a control file."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("gm_add_noise_td_example_fast", EXAMPLES / "gm_add_noise_td.py")
    ex = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ex)
    ctl = tmp_path / "c.txt"
    ctl.write_text(f"params = {gan_exact.PARAMS}\nmag = 5.5\ndist = 20\nwhite = 1.0\nitype_mean = 1\nflc = 0.2\nfhc = 8.0\n"
                   "nslope_lc = 8\nnslope_hc = 8\nicaus = 0\ntaper_beginning = 0.3\ntaper_end = 0.1\nsave_fas = Y\n"
                   "nacc_save = 2\n! comment\n")
    with use_fast(ex):
        res, out = ex.run(ctl, tmp_path)
    want, _ = gan_fast("band_a")
    assert res.pgasim == pytest.approx(want.pgasim, rel=1e-12)
    np.testing.assert_array_equal(res.fas_sim, want.fas_sim)
    assert out.exists() and "fas_sim" in out.read_text()


# ------------------------------------------------------------------------------------------------ ratios, reff, crustal
# These three programs do no heavy numerics. The fast path is the fast text editing and reading (smsim.fast.fmt), and the
# files must be the same as Fortran's, token for token.
import ratios_of_loop_program_output as ratios_ex  # noqa: E402
from smsim.fortran_io import FortranRuntimeError, StopRun  # noqa: E402

RATIOS_DATA = REF / "ratios"
RATIOS_CTLS = sorted(p.stem for p in (HARNESS / "ratios_ctl").glob("*.ctl"))
RATIOS_RUNTIME = {"r_nofile1", "r_nofile2"}
RATIOS_STOPS = {"r_badprog", "r_prog0", "r_baddate"}


def squash(text):
    return " ".join(text.split())


@pytest.mark.parametrize("name", RATIOS_CTLS)
def test_ratios_of_loop_program_output(name, tmp_path):
    fo = RATIOS_DATA / name
    for f in (RATIOS_DATA / "inputs").iterdir():
        (tmp_path / f.name).write_bytes(f.read_bytes())
    (tmp_path / f"{name}.ctl").write_bytes((HARNESS / "ratios_ctl" / f"{name}.ctl").read_bytes())
    lines, err = [], None
    with use_fast(ratios_ex):
        try:
            ratios_ex.run(f"{name}.ctl", tmp_path, out=lines.append)
        except (StopRun, FortranRuntimeError) as e:
            err = e
    screen = squash((fo / "screen.txt").read_text())
    if name in RATIOS_STOPS:
        assert isinstance(err, StopRun) and squash(str(err)) in screen
    elif name in RATIOS_RUNTIME:
        assert isinstance(err, FortranRuntimeError) and "End of file" in screen
    else:
        assert err is None, repr(err)
    for ln in lines:
        assert squash(ln) in screen
    inputs = {f.name for f in (RATIOS_DATA / "inputs").iterdir()}
    expected = sorted(f.name for f in fo.iterdir() if f.name not in inputs | {f"{name}.ctl", "screen.txt"})
    mine = sorted(f.name for f in tmp_path.iterdir() if f.name not in inputs | {f"{name}.ctl"})
    assert mine == expected
    for fname in expected:
        assert [ln.split() for ln in (tmp_path / fname).read_text().splitlines()] == \
            [ln.split() for ln in (fo / fname).read_text().splitlines()], f"{name}/{fname}"


REFF_RUNS = REF / "reff_runs"
REFF_CASES = [ln.split() for ln in (REF / "reff_cases.list").read_text().split("\n") if ln.strip()]
# measured: see test_report
REL_REFF = 1e-5


@pytest.mark.parametrize("name,expect", REFF_CASES, ids=[c[0] for c in REFF_CASES])
def test_reff(name, expect, tmp_path):
    from smsim.reff import run_reff

    ctl = tmp_path / f"c_{name}.ctl"
    shutil.copy(REFF_RUNS / f"c_{name}.ctl", ctl)
    stem = "reff_" + name if name != "shipped" else "reff_m7.0_140b_dip_90_fl_29.4_fw_9.0_dl_dw_1.5"
    with use_fast():
        if expect == "stop":
            with pytest.raises(ValueError):
                run_reff(ctl, tmp_path, echo=False)
            assert list(tmp_path.glob("*.out")) == []
            return
        if expect == "pause":
            with pytest.raises(RuntimeError, match="bracketed"):
                run_reff(ctl, tmp_path, echo=False)
        else:
            run_reff(ctl, tmp_path, echo=False)
    check_files(f"reff {name}", [f"{stem}_parameters.out", f"{stem}_distances.out"], tmp_path, REFF_RUNS, REL_REFF)


CA_RUNS = REF / "crustal_amps_runs"
CA_CASES = [ln.split() for ln in (REF / "crustal_amps_cases.list").read_text().split("\n") if ln.strip()]


@pytest.mark.parametrize("name,expect", CA_CASES, ids=[c[0] for c in CA_CASES])
def test_crustal_amps_interpolate(name, expect, tmp_path):
    from smsim.crustal_amps import run_crustal_amps_interpolate

    for t in CA_RUNS.glob("amps_*.txt"):
        shutil.copy(t, tmp_path / t.name)
    ctl = tmp_path / f"c_{name}.ctl"
    shutil.copy(CA_RUNS / f"c_{name}.ctl", ctl)
    out_name = f"out_{name}.txt"
    with use_fast():
        if expect in ("stop", "interp5"):
            with pytest.raises(ValueError):
                run_crustal_amps_interpolate(ctl, tmp_path)
            if expect == "stop":
                assert not (tmp_path / out_name).exists()
                return
        else:
            run_crustal_amps_interpolate(ctl, tmp_path)
    assert (tmp_path / out_name).read_text().splitlines() == (CA_RUNS / out_name).read_text().splitlines()


def test_report():
    worst = {}
    for k, (rel, ulps, kind) in MEASURED.items():
        key = (k.split(" ")[0], kind)
        w = worst.setdefault(key, [0.0, ""])
        if rel > w[0]:
            w[0], w[1] = rel, k.split("/", 1)[1]
    for (prog, kind), (rel, where) in sorted(worst.items()):
        print(f"MEASURED {prog} {kind}: largest relative difference {rel:.2e} ({where})")
