"""The example programs run with the fast numerics (smsim.fast.drivers.use_fast) against the gfortran output files.

Cases: gm_rv_drvr (control files of reference/harness/gm_rv_drvr_ctl), the random-vibration loop program tmrsk_loop_rv_drvr
(reference/harness/loops_ctl/tmrsk_rv) and a_ts_drvr (reference/data/ats_fortran). The files must have the same lines and the
same non-numeric tokens. A number may differ from the Fortran token by the larger of REL_<kind> of its value and 1.001 units of its
last printed digit. The measured maxima (2026-11-29) are in the comments of the constants.
"""

import shutil
import sys
from pathlib import Path

import numpy as np
import pytest

from _ref import REF, RUN_ENA, stage_ena_rv_params
from _loopcmp import CTL, fortran_dir, load_example, output_files, run_case
from smsim.fast.drivers import use_fast

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
sys.path.insert(0, str(EXAMPLES))
SKIP = (" Time Start", " Date:", " Time Stop", " Total elapsed", " Elapsed time", "Time Start:", "Date:", "Elapsed time",
        "Time Stop:")


def _num(tok):
    try:
        return float(tok.replace("D", "E").replace("d", "e"))
    except ValueError:
        return None


def ulp(tok):
    t = tok.upper()
    if "E" in t:
        mant, exp = t.split("E")
        nd = len(mant.split(".")[1]) if "." in mant else 0
        return 10.0 ** (int(exp) - nd)
    return 10.0 ** -len(t.split(".")[1]) if "." in t else 1.0


def diff_stats(py_text, fo_text, what):
    """(largest relative difference, largest difference in printed units) over the numeric tokens that differ."""
    keep = lambda t: [ln for ln in t.splitlines() if not ln.strip().startswith(tuple(s.strip() for s in SKIP))]  # noqa: E731
    g, w = keep(py_text), keep(fo_text)
    assert len(g) == len(w), f"{what}: {len(g)} lines in Python, {len(w)} in Fortran"
    rel = ulps = 0.0
    for n, (a, b) in enumerate(zip(g, w), 1):
        ta, tb = a.split(), b.split()
        assert len(ta) == len(tb), f"{what} line {n}: token counts differ\n{a}\n{b}"
        for x, y in zip(ta, tb):
            if x == y:
                continue
            xv, yv = _num(x), _num(y)
            assert xv is not None and yv is not None, f"{what} line {n}: {x!r} against {y!r}"
            d = abs(xv - yv)
            ulps = max(ulps, d / ulp(y))
            if d > 1.001 * ulp(y):
                rel = max(rel, d / abs(yv) if yv else np.inf)
    return rel, ulps


MEASURED = {}


# ---------------------------------------------------------------------------------------- gm_rv_drvr
import gm_rv_drvr  # noqa: E402

GMRV = {
    "ind": ["ind.sum", "ind_m5.col", "ind_m6.col"],
    "logsp": ["logsp.sum", "logsp_m6.col", "logsp_m6_pavd.col", "logsp_m5.col", "logsp_m5_pavd.col"],
    "nospec": ["nospec.sum"],
}
# measured: column files equal to within 1 printed unit; summary tables 9.3e-5 (PGD, PGV, PGA and moments of the first period)
REL_GMRV = 2e-4


@pytest.mark.parametrize("name", list(GMRV))
def test_gm_rv_drvr(name, tmp_path):
    stage_ena_rv_params(tmp_path)  # ena.v2.test.params with the pars files named without a folder, as the Fortran run had them
    lines = (CTL.parent / "gm_rv_drvr_ctl" / f"{name}.ctl").read_text().splitlines()
    with use_fast(gm_rv_drvr):
        gm_rv_drvr.run_driver(lines, workdir=tmp_path, echo=False)
    for fname in GMRV[name]:
        rel, ulps = diff_stats((tmp_path / fname).read_text(), (REF / "gmrv_fortran" / name / fname).read_text(),
                               f"{name}/{fname}")
        MEASURED[f"gm_rv_drvr {name}/{fname}"] = (rel, ulps)
        assert rel < REL_GMRV, f"{name}/{fname}: {rel}"


# ---------------------------------------------------------------------------------------- tmrsk_loop_rv_drvr
LOOP_CASES = ["sktmr_less", "perosc_all", "perosc_all_full", "sktrm_full", "stkmr_params_stress", "skmrt_rs", "ktmrs",
              "wna_params", "wna_xfff", "stafford_optimal", "stafford_convenience", "ena_k006", "ofr"]
REL_LOOP = 1e-3  # measured maximum 5.9e-4 (wna_params.col); the others 1.4e-5 to 3.9e-4; test_report prints all


@pytest.mark.parametrize("name", LOOP_CASES)
def test_tmrsk_loop_rv_drvr(name, tmp_path):
    ex = load_example("tmrsk_loop_rv_drvr")
    with use_fast(ex):
        err = run_case(ex, "tmrsk_rv", name, tmp_path)
    assert err is None, repr(err)
    for fname in output_files("tmrsk_rv", name):
        rel, ulps = diff_stats((tmp_path / fname).read_text(), (fortran_dir("tmrsk_rv", name) / fname).read_text(),
                               f"{name}/{fname}")
        MEASURED[f"tmrsk_loop_rv_drvr {name}/{fname}"] = (rel, ulps)
        assert rel < REL_LOOP, f"{name}/{fname}: {rel}"


# ---------------------------------------------------------------------------------------- a_ts_drvr
def read_smc_data(path):
    """Data values of an smc file written with the standard format (header of 27 lines plus the comment lines)."""
    lines = Path(path).read_text().splitlines()
    ints = [int(lines[11 + i][k:k + 10]) for i in range(6) for k in range(0, 80, 10)]
    ncomm = ints[15]
    data = []
    for ln in lines[27 + ncomm:]:
        data += [float(ln[k:k + 10]) for k in range(0, len(ln), 10) if ln[k:k + 10].strip()]
    return np.array(data)


@pytest.mark.parametrize("name,label", [("ena_m6", "ena_m6"), ("ena_m5", "ena_m5"), ("box_m5", "box_m5"),
                                         ("exp_lowcut_m5", "exp_lowcut_m5"), ("uniform_m5", "uniform_m5")])
def test_a_ts_drvr(name, label, tmp_path):
    """a_ts_drvr with the fast series: summary file (peak accelerations) and the smc files of the saved simulations."""
    import a_ts_drvr

    src = REF / "ats_fortran" / name
    ctl_text = (src / "a_ts_drvr.ctl").read_text()
    # the control files name params files of reference/data; copy what they need
    for f in list(REF.glob("variants/*.params")) + [REF / "ena_abs_pars.params"] + list(RUN_ENA.glob("*")):
        shutil.copy(f, tmp_path / f.name)
    for f in (REF / "variants").glob("*.pars"):
        shutil.copy(f, tmp_path / f.name)
    (tmp_path / "a_ts_drvr.ctl").write_text(ctl_text)
    with use_fast(a_ts_drvr):
        res = a_ts_drvr.run(str(tmp_path / "a_ts_drvr.ctl"), tmp_path)
    fort_sum = (src / "a_ts_drvr.sum").read_text()
    py_sum = Path(res.sum_file).read_text()
    rel, ulps = diff_stats(py_sum, fort_sum, f"{name}/summary")
    MEASURED[f"a_ts_drvr {name}/summary"] = (rel, ulps)
    assert rel < 1e-5, rel
    for smc in sorted(src.glob("*.smc")):
        a, b = read_smc_data(tmp_path / smc.name), read_smc_data(smc)
        assert a.size == b.size
        d = np.abs(a - b).max() / np.abs(b).max()  # the file holds 4 significant digits: one printed unit is 1e-3 of a value
        MEASURED[f"a_ts_drvr {name}/{smc.name}"] = (d, 0)
        assert d < 1.1e-3, d


def test_report():
    for k, v in sorted(MEASURED.items()):
        print(f"MEASURED {k}: rel {v[0]:.2e}, printed units {v[1]:.2f}")
