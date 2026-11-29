"""write_params and banner against the original Fortran routines (driver: harness/test_write_params.for).

reference/data/write_params/<label>_td.txt and _rv.txt hold the output of banner + write_params for each
stock params file and for every variant in reference/data/variants (all option branches of write_params:
nlines_f_ff 0, 1, 2, 3, 999, 1000; gsprd options 0 to 7; Q with fr1 < 0 and >= 0; osc_crrctn 0 to 5;
tdflag true and false). Output is compared line by line and token by token, exactly.
"""

import io
import os
from pathlib import Path

import pytest

from _ref import HARNESS, INPUTS, REF, RUN_ENA
from smsim.fortran_io import at_col, es_, f_, i_, ld_int, ld_real
from smsim.params import ParsFileMissing, read_params
from smsim.paramsio import banner, write_params

CASES = sorted(p.name[:-len("_td.txt")] for p in (REF / "write_params").glob("*_td.txt"))

# The label is the file stem (30 characters) for stock files, v_<stem> for variants; make_write_params_cases.py.
# Returns the params file and the working folder of the Fortran run (test_write_params.cases): the copies of Boore's example
# folders, or reference/harness for the rv_* variants, which name their pars files relative to it.
def source(label):
    if label == "ena":
        return RUN_ENA / "ena.params", RUN_ENA
    if label.startswith("v_rv_"):
        return REF / "variants" / (label[2:] + ".params"), HARNESS
    if label.startswith("v_"):
        return REF / "variants" / (label[2:] + ".params"), RUN_ENA
    for f in (INPUTS / "params_and_pars_files").glob("*.params"):
        if f.stem[:30] == label:
            return f, INPUTS / "params_and_pars_files"
    raise KeyError(label)


def tokens_equal(got, want, what):
    g, w = got.splitlines(), want.splitlines()
    assert len(g) == len(w), f"{what}: {len(g)} lines in Python, {len(w)} in Fortran"
    for n, (a, b) in enumerate(zip(g, w), 1):
        assert a.split() == b.split(), f"{what} line {n}:\nPython : {a!r}\nFortran: {b!r}"
        assert a.rstrip() == b.rstrip(), f"{what} line {n} spacing:\nPython : {a!r}\nFortran: {b!r}"


@pytest.mark.parametrize("tdflag", [True, False], ids=["td", "rv"])
@pytest.mark.parametrize("label", CASES)
def test_write_params(label, tdflag, monkeypatch):
    ref = REF / "write_params" / f"{label}_{'td' if tdflag else 'rv'}.txt"
    f, wd = source(label)
    monkeypatch.chdir(wd)
    if not ref.exists():
        # Fortran get_params stops for this file in rv mode because the Trms4osc pars file is not found
        with pytest.raises(ParsFileMissing):
            read_params(f, tdflag=tdflag)
        return
    p = read_params(f, tdflag=tdflag)
    out = io.StringIO()
    banner(out)
    write_params(out, p, tdflag)
    tokens_equal(out.getvalue(), ref.read_text(), label)


def test_every_option_branch_is_in_the_reference_set():
    """The cases include each branch of write_params (so the comparison above exercises them)."""
    seen = {"nlines": set(), "gsprd": set(), "fr1_neg": set(), "osc": set()}
    for label in CASES:
        f, wd = source(label)
        os.chdir(wd)
        p = read_params(f, tdflag=True)
        seen["nlines"].add(p.nlines_f_ff)
        seen["gsprd"].add(p.i_gsprd_option)
        seen["fr1_neg"].add(p.fr1 < 0)
        seen["osc"].add(p.osc_crrctn)
    assert seen["nlines"] >= {0, 1, 2, 3, 999, 1000}
    assert seen["gsprd"] >= {0, 1, 2, 3, 4, 5, 6, 7}
    assert seen["fr1_neg"] == {True, False}
    assert seen["osc"] >= {0, 1, 2, 3, 4, 5}


def test_format_helpers():
    assert f_(5, 2, 0.125) == " 0.12" and f_(5, 2, 0.375) == " 0.38"  # ties to even, as gfortran
    assert es_(10, 3, 1.0625) == " 1.062E+00"
    assert f_(4, 1, 1234.5) == "****"
    assert i_(4, 7, 3) == " 007"
    assert ld_real(0.43) == "      0.430000007    ".rjust(17)[-17:] or ld_real(0.43).split() == ["0.430000007"]
    assert ld_real(0.05).split() == ["5.00000007E-02"]
    assert ld_real(1.0e9).split() == ["1.00000000E+09"]
    assert ld_real(1.0e8).split() == ["100000000."]
    assert ld_int(-3).split() == ["-3"]
    assert at_col("", 4, "ab") == "   ab"


def test_e_format_and_format_engine():
    from smsim.fortran_io import D, e_, ffmt
    # values written by gfortran for e12.4, e10.3, e9.2 of -123.456 and 9.9996e-5
    assert e_(12, 4, -123.456) == " -0.1235E+03" and e_(10, 3, -123.456) == "-0.123E+03" and e_(9, 2, 9.9996e-5) == " 0.10E-03"
    assert ffmt("4(1x,4x,f6.2)", 1.0, 2.0, 3.0, 4.0, 5.0) == "       1.00       2.00       3.00       4.00" + chr(10) + "       5.00"
    assert ffmt("t4,a,t17,a", "ab", "cd") == "   ab           cd"
    assert ffmt("2x,a,f6.3,1p,1x,e9.2", "hi", 1.0, 0.00123) == "  hi 1.000  1.23E-03"
    assert ffmt("es10.3", D(1.0625)) == " 1.062E+00"
