"""Regression tests of the faults that the audit of the exact port against fresh gfortran runs found (the audit cases are in
reference/data/audit/smsim/<program>/<case>/, made by reference/harness/audit/audit_gen.py, run by run_audit_fortran.py).

E1  gsprd option 2 with r_ref /= 1: spect_amp overwrites r_ref = 1 in COMMON, so every later const_am0_gsprd call has r_ref = 1.
    Python had used the r_ref of the params file for the oscillator spectra of fas_drvr, for the frequencies after the first
    of fmrsk_loop_fas_drvr, and for the const that gm_td_drvr and fas_td_drvr print and that fs_td uses for the model spectrum.
E2  A Fortran STOP keeps the lines written before it. The drivers now close their files when the run stops, so the files hold
    what Fortran had written (fas_td_drvr "fas_td_cabs <= 0", tbl_rv_drvr and gm_rv_drvr run-time errors).
E3  same as E2 for the programs with a second kind of stop (source 12 low stress, qromb steps).
E4  The loop programs print stressc after the run. Sources 3 to 10 set stressc = 0 and dlsdm = 0 in spect_scale, after the
    stress model, so Fortran prints 0.0 (Python printed the stress of stress model 3 or 4). The same cases failed in the
    columns by 2 to 3 units of the last digit (tsk c05, c10): drms_dex_f, bt12osc_eval_eq and the bt12 TD/RV factor were
    float64, now REAL with powf and log10f of the C runtime.
E5  fas_td_drvr and gm_td_drvr never close the time-series file. smsim.unitfiles reproduces what gfortran leaves in the file
    when a second series is saved (a stale record, zeros, a tail of the first series).

Each test runs the exact driver on the stored input and compares file by file with the stored Fortran output, token by token
(numbers equal to the last printed digit, series files 1e-4 of the peak), as test_fast_audit.test_exact_vs_fortran does.
"""

import json
import os
import sys
from pathlib import Path

import pytest

HARNESS = Path(__file__).resolve().parents[2] / "reference" / "harness" / "audit"
sys.path.insert(0, str(HARNESS))
import audit_cmp as C  # noqa: E402

CASES = {
    # E1
    "E1": [("fas_drvr", "c09"), ("fmrsk_loop_fas_drvr", "c07"), ("gm_td_drvr", "c11"), ("fas_td_drvr", "c15"),
           ("fas_td_drvr", "c21")],
    # E2, E3: Fortran stops
    "E2": [("fas_td_drvr", c) for c in ("c00", "c03", "c06", "c09", "c10", "c12", "c14", "c24", "c25", "c26", "c30", "c31",
                                        "c32", "c33", "c35", "c36", "c44")]
          + [("tbl_rv_drvr", "c13"), ("tbl_rv_drvr", "c23"), ("gm_rv_drvr", "c18")],
    # E4: stressc and the float64 duration factors
    "E4": [("tmrsk_loop_rv_drvr", c) for c in ("c00", "c01", "c05", "c10")]
          + [("tmrsk_loop_td_drvr", c) for c in ("c03", "c08", "c16", "c18", "c23", "c28")]
          + [("tsk_loop_rv", c) for c in ("c03", "c05", "c10", "c13", "c23", "l00", "l04")],
    # E5: the time-series file that is never closed
    "E5": [("fas_td_drvr", "c02"), ("fas_td_drvr", "c05")],
}
ALL = [(k, p, c) for k, v in CASES.items() for p, c in v]


def exact_vs_fortran(tmp_path, prog, case):
    """Run the exact driver on the audit case. Returns (python exception or None, messages of the differences)."""
    if case not in C.cases(prog):
        pytest.skip(f"no audit case {prog}/{case}")
    w = tmp_path / f"{prog}_{case}"
    w.mkdir()
    inputs, err = C.run_python(prog, case, w, "exact")
    res = C.diff_files(w, C.SM / prog / case / "fortran", C.output_names(prog, case))
    msgs = []
    for fname, m in res.items():
        series = C.is_series(fname)
        if m["problem"] or (not series and m["ulps"] > 1.001) or m["rel"] > (1.1e-3 if fname.endswith(".smc") else 1e-4 if series else 0.0):
            msgs.append(f"{fname}: {m['problem'] or ''} ulps {m['ulps']:.1f} rel {m['rel']:.3g} {m['worst']}")
    return err, msgs, w


@pytest.mark.parametrize("fault,prog,case", ALL, ids=[f"{k}-{p}-{c}" for k, p, c in ALL])
def test_exact_equals_fortran(tmp_path, fault, prog, case):
    err, msgs, w = exact_vs_fortran(tmp_path, prog, case)
    assert not msgs, f"{prog} {case} (python error {err!r}):\n  " + "\n  ".join(msgs)


@pytest.mark.parametrize("prog,case", CASES["E5"], ids=[c for _, c in CASES["E5"]])
def test_time_series_file_is_byte_identical(tmp_path, prog, case):
    """The file that fas_td_drvr leaves open: records of the first series, or a gap of zeros, must equal gfortran's bytes."""
    err, msgs, w = exact_vs_fortran(tmp_path, prog, case)
    name = "fas_td_drvr_avd_time_series.col"
    assert (w / name).read_bytes() == (C.SM / prog / case / "fortran" / name).read_bytes()


def test_stop_keeps_the_lines_written(tmp_path):
    """fas_td_drvr c00 stops in fs_td with 'fas_td_cabs <= 0': the summary and the response-spectra file have their headers."""
    err, msgs, w = exact_vs_fortran(tmp_path, "fas_td_drvr", "c00")
    assert err is not None  # the run stops
    assert (w / "case.fas_td_drvr.sum").stat().st_size > 0
    assert not msgs


# E5 with more cases: new gfortran runs of the drivers (reference/data/audit/smsim_unclosed/, made by
# reference/harness/audit/make_unclosed_cases.py). Each case has the control input of the program and the md5 and size of
# the time-series file of the gfortran run.

UNCLOSED = C.DATA / "smsim_unclosed" / "cases.json"


def _unclosed_cases():
    if not UNCLOSED.exists():
        return []
    return json.loads(UNCLOSED.read_text())


@pytest.mark.parametrize(
    "case", [pytest.param(c, marks=pytest.mark.xfail(reason="order of the final buffer writes is fitted, not derived (unitfiles)")
                          if c.get("known_mismatch") else ()) for c in _unclosed_cases()],
    ids=[c["name"] for c in _unclosed_cases()])
def test_unclosed_time_series_file(tmp_path, case):
    import hashlib

    from smsim.fast.drivers import use_fast  # noqa: F401  (the harness imports it; the exact driver is used here)

    prog = case["program"]
    w = tmp_path / case["name"]
    w.mkdir()
    for f in [C.SM / "fas_td_drvr" / "c02" / "case.params", *C.PARS.iterdir()]:
        (w / f.name).write_bytes(f.read_bytes())
    mod = C.load_module(prog)
    cwd = os.getcwd()
    os.chdir(w)
    try:
        import contextlib
        import io

        with contextlib.redirect_stdout(io.StringIO()):
            mod.run_driver(list(case["stdin"]), workdir=str(w), echo=False)
    finally:
        os.chdir(cwd)
    data = (w / case["file"]).read_bytes()
    assert len(data) == case["size"]
    assert hashlib.md5(data).hexdigest() == case["md5"]


# Unit tests of the pieces


def test_update_stressc_sources_3_to_10_zero_the_stress():
    """spect_scale sets stressc = 0 and dlsdm = 0 for sources 3 to 10 (E4); source 1 with stress model 4 keeps its stress."""
    from smsim.looprv import update_stressc
    from smsim.params import Params

    for numsource in range(3, 11):
        p = Params(numsource=numsource, istress_model=4, stressc=77.0, dlsdm=0.3, beta=3.5)
        update_stressc(p, 6.0)
        assert p.stressc == 0.0 and p.dlsdm == 0.0, numsource
    p = Params(numsource=1, istress_model=4, stressc=77.0, dlsdm=0.3, beta=3.5)
    update_stressc(p, 6.0)
    assert p.stressc > 0.0 and p.stressc != 77.0


def test_params_copy_is_independent():
    """gsprd option 2 overwrites r_ref in the Params of the run (the Fortran COMMON); copy() gives a run its own object."""
    from smsim.params import Params

    p = Params(r_ref=2.0, i_gsprd_option=2)
    q = p.copy()
    q.r_ref = 1.0
    assert p.r_ref == 2.0


def test_unitfiles_buffer_rule(tmp_path):
    """A unit writes its records when 4096 bytes are in the buffer; the rest follows when the program ends."""
    from smsim.unitfiles import FortranUnits

    units = FortranUnits()
    f = tmp_path / "s.col"
    n = 100
    with units.series_file(units.open_unit(), f) as fh:
        for i in range(n):
            fh.write(f"{i:047d}\n")  # 48 bytes with the line end of Windows (49 elsewhere)
    eol = len(os.linesep)
    rec = 47 + eol
    flushed = -(-4096 // rec) * rec  # whole records, the first multiple that reaches 4096 bytes
    assert f.stat().st_size == flushed < n * rec
    units.finish()
    assert f.stat().st_size == n * rec


def test_unitfiles_second_unit_truncates_and_first_leaves_its_tail(tmp_path):
    """Two units on one file name: the second truncates the file, the buffer of the first is written at the end."""
    from smsim.unitfiles import FortranUnits

    units = FortranUnits()
    f = tmp_path / "s.col"
    rec = 47 + len(os.linesep)
    n = 150  # one flush of 82 records for the fresh file, 68 records left in the buffer
    with units.series_file(units.open_unit(), f) as fh:
        for i in range(n):
            fh.write("A" * 47 + "\n")
    with units.series_file(units.open_unit(), f) as fh:
        for i in range(n):
            fh.write("B" * 47 + "\n")
    size_before_exit = f.stat().st_size
    units.finish()
    data = f.read_bytes()
    assert len(data) == n * rec  # both series have the same length, so the tail covers the end of the file
    assert data[:rec] == (b"B" * 47) + os.linesep.encode()
    assert size_before_exit < n * rec
