"""DATETIME.FOR in its Lahey form (the active code of get_date and get_time) against the original file.

gfortran has no DATE or TIME subroutine and no flag adds one: linking the original DATETIME.FOR fails with
undefined references to date_ and time_ (checked with -std=legacy, -std=gnu, -fdec, -fall-intrinsics). The
driver harness/test_datetime.for therefore defines stand-ins for DATE and TIME that return mm/dd/yy and
hh:mm:ss for an instant given on the command line, and links the original DATETIME.FOR to them.
What this tests: the code of DATETIME.FOR (the call, and the blank padding or truncation of the argument for
lengths 8, 10 or 11 and 5) against util.get_date and util.get_time with style="lahey", for four fixed instants.
What it does not test: that Lahey's own DATE and TIME return these two formats. That is an assumption taken from
the comments of the Fortran file (character*8) and from Lahey usage, not checked against a Lahey compiler.
"""

import datetime

import pytest

from _ref import REF
from smsim.util import get_date, get_time

INSTANTS = [("20260314", "091507"), ("19991231", "235959"), ("20000102", "000000"), ("20261128", "120001")]


def _fortran(day, clock):
    rows = {}
    for ln in (REF / "ff_rv" / f"datetime_{day}_{clock}.txt").read_text().splitlines():
        tag, text, _ = ln.split("|")
        rows[tag] = text
    return rows


@pytest.mark.parametrize("day,clock", INSTANTS)
def test_get_date_and_get_time_lahey_style(day, clock):
    now = datetime.datetime(int(day[:4]), int(day[4:6]), int(day[6:]), int(clock[:2]), int(clock[2:4]),
                            int(clock[4:]), 123456)
    ref = _fortran(day, clock)
    assert len(ref) == 6
    for tag, width in (("D8", 8), ("D10", 10), ("D5", 5)):
        assert get_date(width, now, "lahey") == ref[tag]
    for tag, width in (("T8", 8), ("T11", 11), ("T5", 5)):
        assert get_time(width, now, "lahey") == ref[tag]
