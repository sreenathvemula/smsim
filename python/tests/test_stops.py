"""The STOP statements of the spectrum, path, filter, time-domain and numerical routines, with their messages,
against the original (driver: harness/test_stops.for; each case is one Fortran process whose standard output is
kept in reference/data/stops/<case>.out, built by build_closeout.sh).

Every Python routine prints the same lines and raises a FortranStop (a ValueError for a bad option, a
RuntimeError for the error subroutine). Words and integers must be identical. A REAL in a message is compared
to 1e-5, because Python carries float64 where Fortran carries float32 (the printed digits differ at 1e-7).
"""

import numpy as np
import pytest

from _ref import REF, SMSIM
from smsim.fortran_io import FortranStop
from smsim.filters import high_cut_filter
from smsim.integrate import odeint, polint, qmidpnt, qromb
from smsim.fortran_io import error
from smsim.params import read_params
from smsim.path import gsprd_freq, h4rjb2rrup_f, rmod_calc
from smsim.source import SourceScale, spect_scale, spect_shape
from smsim.spectrum import setup_run
from smsim.window import get_npts_for_td_calcs

ENA = SMSIM / "run_ena" / "ena.params"


def variant(name):
    return read_params(REF / "variants" / f"co_{name}.params", tdflag=True)


def fortran(case):
    lines = (REF / "stops" / f"{case}.out").read_text().splitlines()
    return [ln for ln in lines if not ln.startswith("Note:") and "reached the end" not in ln]


def same_message(got, want):
    assert len(got) == len(want), f"{got}\n{want}"
    for a, b in zip(got, want):
        ta, tb = a.split(), b.split()
        assert len(ta) == len(tb), f"\nPython : {a}\nFortran: {b}"
        for x, y in zip(ta, tb):
            if x == y:
                continue
            try:
                np.testing.assert_allclose(float(x), float(y), rtol=1e-5)
            except ValueError:
                raise AssertionError(f"\nPython : {a}\nFortran: {b}")


def check(case, fn, capsys, exc=ValueError):
    with pytest.raises(FortranStop) as err:
        fn()
    assert isinstance(err.value, exc)
    same_message(capsys.readouterr().out.splitlines(), fortran(case))


def test_spect_scale_illegal_numsource(capsys):
    check("numsource_scale", lambda: spect_scale(variant("numsource99"), 5.0), capsys)


def test_spect_shape_illegal_numsource(capsys):
    sc = SourceScale(5.0, 1e23, 1.0, 1.0, 1.0, 0.0, 99, 2.0, 1.0, 0.0, 0.0)
    check("numsource_shape", lambda: spect_shape(1.0, sc), capsys)


def test_spect_scale_source12_stress_below_minimum(capsys):
    check("source12_lowstress", lambda: spect_scale(variant("src12_lowstress"), 5.0), capsys)


def test_high_cut_filter_bad_type(capsys):
    p = read_params(ENA)
    p.itype_hcfilt = 5
    check("hcut_bad", lambda: high_cut_filter(30.0, p), capsys)


def test_rmod_calc_bad_nlines(capsys):
    p = read_params(ENA)
    p.nlines_f_ff = 7
    check("rmod_nlines", lambda: rmod_calc(20.0, 5.0, p), capsys)


def test_rmod_calc_bad_iflag(capsys):
    p = read_params(ENA)
    p.iflag_f_ff = 5
    check("rmod_iflag", lambda: rmod_calc(20.0, 5.0, p), capsys)


def test_h4rjb2rrup_bad_case(capsys):
    check("h4_case", lambda: h4rjb2rrup_f(10.0, 6.0, 9, 1.0, 3.75, 8.0, 7.5, 0.0, 0.0, -1.7, 0.3), capsys)


@pytest.mark.parametrize("case,opt", [("gsprd0", 0), ("gsprd8", 8)])
def test_gsprd_freq_no_case(case, opt, capsys):
    check(case, lambda: gsprd_freq(1.0, 20.0, 1.0, opt, 10.0, 0.0, 0.0, 0.0, 1.0, 4.0), capsys)


@pytest.mark.parametrize("case,name", [("npts_durex", "box_dt100"), ("npts_tw", "exp_tw_lt_dt")])
def test_get_npts_for_td_calcs_stops(case, name, capsys):
    p = variant(name)
    run = setup_run(p, 5.0, 20.0, rrup=0.0)
    check(case, lambda: get_npts_for_td_calcs(p, run), capsys)


def test_polint_zero_denominator(capsys):
    check("polint_den0", lambda: polint([1.0, 2.0, 2.0, 3.0], [1.0, 4.0, 4.5, 9.0], 2.5), capsys, RuntimeError)


def inverse(x):
    with np.errstate(all="ignore"):
        return float(np.float64(1.0) / np.float64(x))


def test_qromb_too_many_steps(capsys):
    check("qromb_steps", lambda: qromb(inverse, 0.0, 1.0), capsys, RuntimeError)


def test_qmidpnt_too_many_steps(capsys):
    check("qmidpnt_steps", lambda: qmidpnt(inverse, 0.0, 1.0), capsys, RuntimeError)


def test_odeint_stepsize_underflow_in_rkqs(capsys):
    check("odeint_steps", lambda: odeint(lambda x, y: y * y, [1.0], 0.0, 2.0, 1e-3, 0.1, 0.0), capsys, RuntimeError)


def test_odeint_stepsize_below_minimum(capsys):
    check("odeint_hmin", lambda: odeint(lambda x, y: y * y, [1.0], 0.0, 2.0, 1e-6, 0.1, 1e-3), capsys, RuntimeError)


def test_error_subroutine(capsys):
    check("error", lambda: error(" a message passed to error"), capsys, RuntimeError)
