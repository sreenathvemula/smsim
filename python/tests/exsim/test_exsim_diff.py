"""The diff of the 31 listed EXSIM routines that have the name of an SMSIM routine (the claims of COVERAGE_exsim.md).

reference/harness/exsim/diff_exsim.py compares the code of each routine (comments, blanks and case removed, .eq. and ==
treated as the same, END SUBROUTINE name as END) with the routines of the same name in the SMSIM source files.
"""

import importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parents[3] / "reference" / "harness" / "exsim" / "diff_exsim.py"
spec = importlib.util.spec_from_file_location("diff_exsim", HERE)
de = importlib.util.module_from_spec(spec)
spec.loader.exec_module(de)

# (routine, SMSIM file) pairs whose code differs, with the nature of the difference
DIFFERENT = {
    ("buttrlcf", "rv_td_subs.for"): "SMSIM declares REAL buttrlcf, EXSIM relies on the implicit type (same type)",
    ("buttrlcf", "smsim_subs_for_rv_programs.for"): "same",
    ("buttrlcf", "td_subs_from_make_file.for"): "same",
    ("dist_3df", "reff_included_subprograms.for"): "latitude and longitude only; EXSIM adds the cartesian flag, rx_nga, ry0_nga",
    ("find_h", "reff_included_subprograms.for"): "EXSIM adds IMPLICIT NONE and declarations only",
    ("getinputparameters", "reff.for"): "different parameter file and arguments",
    ("trim_c", "reff_included_subprograms.for"): "len_trim in EXSIM, len and a test for a blank string in reff: same result",
    ("writepar", "reff.for"): "different output",
    ("zbrent", "reff_included_subprograms.for"): "EXSIM writes a message and STOPs or returns; reff PAUSEs",
}


def _tables():
    ex = {}
    for f in ("exsim_dmb.for", "exsim_dmb_included_subprograms.for"):
        for k, v in de.load(de.EX / f).items():
            ex[k] = v
    sm = {}
    for f in sorted(de.SM.glob("*")):
        if f.suffix.lower() == ".for":
            for k, v in de.load(f).items():
                sm.setdefault(k, []).append((f.name, v))
    return ex, sm


def test_diff_of_the_listed_names():
    ex, sm = _tables()
    assert len(de.NAMES) == 31  # the brief says 30; the list in it has 31 names
    differing = {}
    for n in de.NAMES:
        assert n in ex, n
        for fn, v in sm.get(n, []):
            if v != ex[n]:
                differing[(n, fn)] = True
    assert set(differing) == set(DIFFERENT), set(differing) ^ set(DIFFERENT)


def test_window_has_no_namesake_in_smsim():
    """The EXSIM window (cosine taper with pi = 3.141593) has no subprogram of that name in the SMSIM sources."""
    ex, sm = _tables()
    assert "window" in ex and "window" not in sm


def test_the_routines_with_namesakes_are_all_identical_to_at_least_one_smsim_copy_or_listed():
    ex, sm = _tables()
    for n in de.NAMES:
        if n in sm:
            assert any(v == ex[n] for fn, v in sm[n]) or n in ("getinputparameters", "writepar", "buttrlcf"), n
