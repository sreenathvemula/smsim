"""trim_c, upstr, time_diff, skipcmnt and get_lun (smsim_util_subs.for) against the Fortran driver
reference/harness/test_drv1_util.for, which writes ../data/drv1_util.txt. The Python versions are in
smsim.util and smsim.fortran_io.Console (skipcmnt works on a Console that holds the lines of a file)."""

from pathlib import Path

import pytest

from _ref import REF
from smsim.fortran_io import Console
from smsim.util import get_lun, skipcmnt, time_diff, trim_text, upstr

LINES = (REF / "drv1_util.txt").read_text().splitlines()
STRINGS = ["  abc  ", "a b c", "    ", "x", "\ttab\tlead", "abc\t", "  two  words  ", " " * 36 + "z"]
UP = ["Hello World 123", "abc-xyz_ABC", "already UPPER", "a1b2c3 d4e5"]
TIMES = [("000000.000", "000000.000"), ("101530.250", "101612.750"), ("235959.999", "235959.999"),
         ("120000.000", "123045.125"), ("090000.500", "090103.000"), ("000000.000", "235959.999")]
SKIP_FILES = [
    ["! comment one", "   | indented bar", "!", "data line", "! after data"],
    ["first line is always taken", "data"],
    ["  ! leading blank then bang", "!x", "|y", "   ", "z"],
]


def rows(tag):
    return [ln.split(None, 1)[1] if " " in ln else "" for ln in LINES if ln.split()[0] == tag]


def test_trim_c():
    got = rows("trim")
    assert len(got) == len(STRINGS)
    for s, line in zip(STRINGS, got):
        n, text = line.split(None, 1) if len(line.split(None, 1)) == 2 else (line.split()[0], "||")
        want = text[1:-1]
        assert trim_text(s) == want and len(trim_text(s)) == int(n)


def test_upstr():
    for s, line in zip(UP, rows("upstr")):
        assert upstr(s) == line[1:-1].rstrip()


def test_time_diff():
    vals = [float(ln.split()[3]) for ln in LINES if ln.startswith("timediff")]
    assert len(vals) == len(TIMES)
    for (a, b), want in zip(TIMES, vals):
        assert time_diff(a, b) == pytest.approx(want, rel=1e-6)


def test_skipcmnt():
    expected, cur = [], None
    for ln in LINES:
        tag = ln.split()[0]
        if tag == "skip":
            cur = {"n": int(ln.split()[1]), "comments": [], "next": None}
            expected.append(cur)
        elif tag == "comment":
            cur["comments"].append(ln.split(None, 1)[1][1:-1])
        elif tag == "next":
            cur["next"] = ln.split(None, 1)[1][1:-1] if len(ln.split(None, 1)) > 1 else ""
    assert len(expected) == len(SKIP_FILES)
    for lines, want in zip(SKIP_FILES, expected):
        con = Console(lines, echo=False)
        got = skipcmnt(con)
        assert len(got) == want["n"] and got == want["comments"]
        assert trim_text(con.read_line()) == want["next"]


def test_get_lun():
    want = [int(ln.split()[1]) for ln in LINES if ln.startswith("lun")]
    assert want == [97, 99]
    assert [get_lun({99, 98, 50}), get_lun({98, 50})] == want
    assert get_lun(set(range(10, 100))) == -1
