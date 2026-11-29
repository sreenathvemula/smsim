"""End to end: examples/a_ts_drvr.py against the Fortran a_ts_drvr outputs in run_ena.

run_ena holds the .sum and .smc files that the Fortran executable wrote for the ENA params at
M5 and M6, R = 20 km, three simulations, seed 123 (a_ts_M5.0.sum, a_ts_M6.0.sum,
ena_m5.0_r20_0000[1-3].smc, ena_m6.0_r20_0000[1-3].smc). The Python run uses a control file with
the same content (the M6 one is run_ena/a_ts_drvr.ctl itself) and writes into a temporary folder.

Tolerances. Against the gfortran build (test_summary_file_whole, test_smc_files_whole): none, every token equal (measured
largest difference 0), because the time-domain series equal the Fortran series bit for bit (test_td_stages.py).
Against the run_ena files that Boore's executable wrote (a different compiler), the tests above them: te, peak accelerations,
the arithmetic mean and all smc header values except the peak values are equal. Measured and allowed: geometric mean one
printed unit (0.01, M5.0; was rtol 2e-3), smc header peak values relative 1.57e-5 (allowed 1.6e-5; was 2e-4), series samples
6.2e-5 of the file peak (allowed 7e-5; was rtol 2e-4 plus 3e-6 of the peak), te was within 0.006 and is now equal.
"""

import importlib.util
import re
import shutil
from pathlib import Path

import numpy as np
import pytest

from _cmp import compare_text, ulp
from _ref import REF, SMSIM

RUN = SMSIM / "run_ena"
SPEC = importlib.util.spec_from_file_location(
    "a_ts_drvr_example", Path(__file__).resolve().parents[1] / "examples" / "a_ts_drvr.py")
example = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(example)


def parse_sum(path):
    text = Path(path).read_text()
    out = {}
    m = re.search(r"nstart, nstop =\s+(\d+)\s+(\d+)", text)
    out["nstart"], out["nstop"] = int(m[1]), int(m[2])
    m = re.search(r"npw2, te =\s+(\d+)\s+([\d.]+)", text)
    out["npw2"], out["te"] = int(m[1]), float(m[2])
    block = text.split("index")[1].split("arithmetic")[0]
    rows = re.findall(r"^\s*(\d+)\s+([-+\d.Ee]+)\s*$", block, re.M)
    out["index"] = [int(a) for a, _ in rows]
    out["pga"] = [float(b) for _, b in rows]
    out["arith"] = float(re.search(r"arithmetic mean =\s+([-+\d.Ee]+)", text)[1])
    out["geom"] = float(re.search(r"geometric mean =\s+([-+\d.Ee]+)", text)[1])
    return out


def read_smc(path):
    """Header lines, comments and the data values of an smc file written with the standard format."""
    lines = Path(path).read_text().splitlines()
    ints = [int(lines[11 + i][k:k + 10]) for i in range(6) for k in range(0, 80, 10)]
    reals = [float(lines[17 + i][k:k + 15]) for i in range(10) for k in range(0, 75, 15)]
    ncomm, npts = ints[15], ints[16]
    comments = lines[27:27 + ncomm]
    data = []
    for ln in lines[27 + ncomm:]:
        data += [float(ln[k:k + 10]) for k in range(0, len(ln), 10) if ln[k:k + 10].strip()]
    return dict(title=lines[0], text=lines[1:11], ints=ints, reals=reals, comments=comments, data=np.array(data), npts=npts)


def make_ctl(tmp_path, mag):
    """Control file for the example, the same as run_ena/a_ts_drvr.ctl but for the given magnitude."""
    text = (RUN / "a_ts_drvr.ctl").read_text()
    text = text.replace("ena_m6.0_r20_", f"ena_m{mag:.1f}_r20_").replace(" 6.0 20.0", f" {mag:.1f} 20.0")
    text = text.replace(" ena.params", f" {RUN / 'ena.params'}")
    ctl = tmp_path / "a_ts_drvr.ctl"
    ctl.write_text(text)
    return ctl


@pytest.fixture(scope="module", params=[5.0, 6.0])
def case(request, tmp_path_factory):
    mag = request.param
    tmp = tmp_path_factory.mktemp(f"m{mag}")
    res = example.run(make_ctl(tmp, mag), tmp)
    return mag, tmp, res


def test_summary_numbers(case):
    mag, tmp, res = case
    want = parse_sum(RUN / f"a_ts_M{mag:.1f}.sum")
    got = parse_sum(res.sum_file)
    assert (got["nstart"], got["nstop"], got["npw2"]) == (want["nstart"], want["nstop"], want["npw2"])
    assert got["te"] == want["te"]
    assert got["index"] == want["index"]  # same order of the three simulations by peak
    assert got["pga"] == want["pga"]
    assert got["arith"] == want["arith"]
    unit = 10 ** (np.floor(np.log10(want["geom"])) - 3)  # last printed digit of four significant digits
    assert abs(got["geom"] - want["geom"]) <= 1.01 * unit  # measured: one unit (M5.0)


def test_smc_files(case):
    mag, tmp, res = case
    assert len(res.smc_files) == 3
    for k in range(1, 4):
        name = f"ena_m{mag:.1f}_r20_{k:05d}.smc"
        want = read_smc(RUN / name)
        got = read_smc(tmp / name)
        assert got["title"] == want["title"]
        assert got["text"][:5] == want["text"][:5]
        assert got["ints"] == want["ints"]
        assert got["npts"] == want["npts"] == 131072
        # real header: sps, then the peak times and values (rows 29 to 32 of real_head)
        peaks = (29, 31)  # the peak values come from the series: measured relative difference 1.57e-5
        assert [v for i, v in enumerate(got["reals"]) if i not in peaks] == [v for i, v in enumerate(want["reals"]) if i not in peaks]
        np.testing.assert_allclose([got["reals"][i] for i in peaks], [want["reals"][i] for i in peaks], rtol=1.6e-5, atol=0)
        # comment lines except the three that hold the date, time or control file name
        skip = ("|   on ", "|    using control", "|    and params")
        wc = [c for c in want["comments"] if not c.startswith(skip)]
        gc = [c for c in got["comments"] if not c.startswith(skip)]
        assert gc == wc
        peak = np.abs(want["data"]).max()
        assert np.abs(got["data"] - want["data"]).max() <= 7e-5 * peak  # measured 6.2e-5 of the peak


def test_python_pga_matches_summary_in_order(case):
    mag, tmp, res = case
    want = parse_sum(RUN / f"a_ts_M{mag:.1f}.sum")
    by_index = dict(zip(want["index"], want["pga"]))
    # res.pga is the unrounded float; the file prints four significant digits, so it lies within half a printed unit
    for got, i in zip(res.pga, (1, 2, 3)):
        tok = f"{by_index[i]:.4g}"
        assert abs(float(got) - by_index[i]) <= 0.5 * 10 ** (np.floor(np.log10(abs(by_index[i]))) - 3) * 1.001, (got, by_index[i])


# ---- whole summary file and smc files against the original a_ts_drvr built with gfortran -------------
# build_a_ts_drvr.sh runs the original program on harness/a_ts_drvr_ctl/<case>.ctl and leaves
# data/ats_fortran/<case>/{a_ts_drvr.sum, <stem>NNNNN.smc}. Every line of the Python summary file (banner,
# write_params echo, tables, headings) must match token by token apart from the date, time and elapsed
# lines. The peak accelerations and means are compared to 1.5 units of the last printed digit: the
# series differ from Fortran by a few float32 ulp (the logf of the Windows runtime, test_td_stages.py) and
# four significant digits are printed.
FORTRAN = REF / "ats_fortran"
CTL = REF.parent / "harness" / "a_ts_drvr_ctl"
FULL_CASES = sorted(p.name for p in FORTRAN.iterdir() if p.is_dir())


@pytest.fixture(scope="module")
def full_runs(tmp_path_factory):
    runs = {}
    for name in FULL_CASES:
        tmp = tmp_path_factory.mktemp(name)
        shutil.copy(CTL / f"{name}.ctl", tmp / "a_ts_drvr.ctl")
        for f in (FORTRAN / name).glob("*.params"):  # the control file names the params file without a folder
            shutil.copy(f, tmp / f.name)
        runs[name] = (tmp, example.run(tmp / "a_ts_drvr.ctl", tmp))
    return runs


@pytest.mark.parametrize("name", FULL_CASES)
def test_summary_file_whole(name, full_runs):
    tmp, res = full_runs[name]
    ref = (FORTRAN / name / "a_ts_drvr.sum").read_text()
    got = Path(res.sum_file).read_text()
    start = ref.splitlines().index(" index       pga") + 1  # table of peak accelerations and the means

    compare_text(got, ref, name)  # no tolerance: every token equal


@pytest.mark.parametrize("name", FULL_CASES)
def test_smc_files_whole(name, full_runs):
    tmp, res = full_runs[name]
    want_files = sorted((FORTRAN / name).glob("*.smc"))
    assert [Path(f).name for f in res.smc_files] == [f.name for f in want_files]
    for wf in want_files:
        want, got = read_smc(wf), read_smc(tmp / wf.name)
        assert got["title"] == want["title"] and got["ints"] == want["ints"]
        assert got["text"][:5] == want["text"][:5]
        assert got["reals"] == want["reals"]
        skip = ("|   on ", "|    using control", "|    and params")
        assert [c for c in got["comments"] if not c.startswith(skip)] == [c for c in want["comments"] if not c.startswith(skip)]
        np.testing.assert_array_equal(got["data"], want["data"])
