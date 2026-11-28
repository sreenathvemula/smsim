"""The copies of a routine in the Fortran source files are identical, so that one port and one test serve all.

td_subs_from_make_file.for (a_ts_drvr), smsim_subs_for_rv_programs.for (gm_rv_drvr) and rv_td_subs.for (the loop
drivers) each hold their own copy of the spectrum, path, site and parameter routines. With comments, blanks, case
and spacing removed, every routine that appears in two of the files has the same text. This test checks that, so
a later change to one copy of the source is noticed.
"""

import re
from pathlib import Path

from _ref import SMSIM

SRC = SMSIM / "source_code"
START = re.compile(r"^\s*(?:(?:real|integer|double precision|logical|complex|character\S*)\s+)*"
                   r"(subroutine|function|program)\s+(\w+)", re.I)
END = re.compile(r"end(subroutine|function|program)?(\w+)?")


def subprograms(path):
    """{name: normalised text} of the subprograms of a fixed-form source file."""
    out, cur, name = {}, None, None
    for ln in path.read_text(errors="replace").splitlines():
        if not ln.strip() or ln[0] in "*cC!":
            continue
        s = ln.split("!")[0].rstrip()
        if not s.strip():
            continue
        m = START.match(s)
        if m and cur is None:
            name, cur = m.group(2).lower(), []
        if cur is not None:
            cur.append(re.sub(r"\s+", "", s).lower())
            last = cur[-1]
            if END.fullmatch(last) and not last.startswith(("endif", "enddo", "endselect")):
                out[name] = "".join(cur)
                cur = None
    return out


def test_every_shared_routine_is_identical_in_the_three_source_files():
    td = subprograms(SRC / "td_subs_from_make_file.for")
    rv = subprograms(SRC / "smsim_subs_for_rv_programs.for")
    rtd = subprograms(SRC / "rv_td_subs.for")
    shared_td_rv = sorted(set(td) & set(rv))
    shared_td_rtd = sorted(set(td) & set(rtd))
    assert len(shared_td_rv) >= 40 and len(shared_td_rtd) >= 25
    assert [n for n in shared_td_rv if td[n] != rv[n]] == []
    assert [n for n in shared_td_rtd if td[n] != rtd[n]] == []
    assert not (set(rtd) - set(td))  # rv_td_subs.for holds no routine of its own
