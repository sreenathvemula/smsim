"""Routines of ff_subprograms.for and rv_subs.for that are the same as the ports' sources.

rv_subs.for (gm_rv, get_motion, amom_rv, derivs, get_fup) is byte for byte the first 900 lines of
smsim_subs_for_rv_programs.for, the file that gm_rv_drvr.for includes, so smsim.rv ports it and its tests
(test_rv.py, test_rv_extra.py, test_rv_units.py) apply to it unchanged.

In ff_subprograms.for, km2deg_f, deg2km_f, yintrf, locate_d, gsprd_f, gsprd_q_f and gsprd_q_avg_f (with their
entries) have the same code as reff_included_subprograms.for after comments and blanks are removed (the
routines' numerical identity is also tested against the ff_subprograms.for build in test_ff_subs.py).
q_f and find_h also have the same logic, but their text differs (tabs and the end-of-file character in q_f,
declarations in find_h), and zbrent and dist_3df differ in logic (ported in smsim.ff_subs).
"""

import sys

import pytest

from _ref import REF, SMSIM

sys.path.insert(0, str(REF.parent / "harness"))
import diff_subprograms as ds  # noqa: E402

SRC = SMSIM / "source_code"
RV = ["gm_rv", "get_motion", "amom_rv", "derivs", "get_fup"]
FF_SAME = ["km2deg_f", "deg2km_f", "yintrf", "locate_d", "gsprd_f", "gsprd_q_f", "gsprd_q_avg_f"]
FF_DIFFERENT = ["zbrent", "dist_3df", "find_h"]


def test_rv_subs_is_the_first_900_lines_of_smsim_subs_for_rv_programs():
    a = (SRC / "rv_subs.for").read_bytes()
    b = (SRC / "smsim_subs_for_rv_programs.for").read_bytes()
    assert a.count(b"\n") == 899 or a.splitlines().__len__() == 900
    assert b.startswith(a)


@pytest.mark.parametrize("name", RV)
def test_rv_routines_have_the_same_code_as_the_main_library(name):
    A, B = ds.subprograms("rv_subs.for"), ds.subprograms("smsim_subs_for_rv_programs.for")
    assert sorted(A) == sorted(RV)
    assert A[name] == B[name]


@pytest.mark.parametrize("name", FF_SAME)
def test_ff_routines_with_the_same_code_as_reff_included_subprograms(name):
    A, B = ds.subprograms("ff_subprograms.for"), ds.subprograms("reff_included_subprograms.for")
    assert A[name] == B[name]


@pytest.mark.parametrize("name", FF_DIFFERENT)
def test_ff_routines_that_differ_are_the_ones_ported_in_ff_subs(name):
    A, B = ds.subprograms("ff_subprograms.for"), ds.subprograms("reff_included_subprograms.for")
    assert A[name] != B[name]


def test_q_f_differs_only_in_the_end_of_file_character():
    A, B = ds.subprograms("ff_subprograms.for"), ds.subprograms("reff_included_subprograms.for")
    extra = [ln for ln in B["q_f"] if ln not in A["q_f"]]
    assert A["q_f"] != B["q_f"] and all(ln.strip("\x1a ") == "" for ln in extra) and len(B["q_f"]) - len(A["q_f"]) == 1
    assert [ln for ln in B["q_f"] if ln.strip("\x1a ")] == A["q_f"]


def test_ff_routines_are_all_accounted_for():
    assert sorted(ds.subprograms("ff_subprograms.for")) == sorted(FF_SAME + FF_DIFFERENT + ["q_f"])
