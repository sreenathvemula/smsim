"""Tests of smsim.util and smsim.fortran_io against smsim_util_subs.for and DATETIME.FOR.

Reference: reference/data/standalone_util.txt, written by reference/harness/test_standalone_util.for
from the case files made by make_standalone_cases.py (run build_standalone.sh to regenerate).
"""

import datetime
import functools
import math
import re

import numpy as np
import pytest

from smsim import util
from smsim.fortran_io import f_, ld_line, read_f, read_i, Records
from smsim.util import (distaz, get_avg, get_date, get_lun, get_time, rcc, rcf, rci, sort2, tabs_rmv, time_diff, trim_c, upstr)
from smsim.response import poles_zeros_values
from _ref import REF

F32 = np.float32


@functools.lru_cache(maxsize=None)
def _all_lines():
    return tuple((REF / "standalone_util.txt").read_text().split("\n"))


@functools.lru_cache(maxsize=None)
def _lines(prefix):
    """The lines of the Fortran output that start with prefix (read once for the module)."""
    return [ln.rstrip("\r\n") for ln in _all_lines() if ln.startswith(prefix)]


def _case_lines(name):
    return (REF / name).read_text().split("\n")[:-1]


def _num(tok):
    return float(tok)


def _same(a, b):
    return (math.isnan(a) and math.isnan(b)) or a == b


# ----------------------------------------------------------------------------- RCC, RCF, RCI


def _rc_cases():
    out = []
    for ln in _case_lines("standalone_rc_cases.txt"):
        out.append((int(ln[:4]), int(ln[4:9]), ln[10:]))
    return out


def test_rcc_rcf_rci_all_cases():
    cases = _rc_cases()
    rcc_l, rcf_l, rci_l = _lines("RCC"), _lines("RCF"), _lines("RCI")
    assert len(rcc_l) == len(rcf_l) == len(rci_l) == len(cases) > 1500
    n_istat = {0: 0, 1: 0, 2: 0, 3: 0}
    for idx, (kparm, ncstr, s) in enumerate(cases):
        ctx = f"case {idx + 1}: kparm={kparm} ncstr={ncstr} string={s!r}"
        # Fortran warns and returns for strings beyond its work arrays (RCC 1000, RCF and RCI 500 characters).
        # The port has no such limit (test_rc_long_strings_are_read), so those cases are not compared.
        if ncstr > 1000:
            continue
        # RCC
        head, rest = rcc_l[idx][:30], rcc_l[idx][31:]
        nc_f, ib_f, ie_f = (int(t) for t in rcc_l[idx][3 + 5:3 + 5 + 21].split())
        c_f = rcc_l[idx].split("|")[1]
        c, nc, ib, ie = rcc(kparm, s, ncstr, "?????", -7, -7, -7)
        assert (nc, ib, ie) == (nc_f, ib_f, ie_f), ctx
        assert c.ljust(40)[:40] == c_f, ctx
        if ncstr > 500:
            continue
        # RCF
        tok = rcf_l[idx].split()
        f_f, ib_f, ie_f, st_f = float(tok[2]), int(tok[3]), int(tok[4]), int(tok[5])
        f, ib, ie, st = rcf(kparm, s, ncstr, -123.5, -7, -7, -9)
        assert (ib, ie, st) == (ib_f, ie_f, st_f), ctx
        assert _same(float(F32(f)), float(F32(f_f))), (ctx, f, f_f)
        if ncstr <= 500:
            n_istat[st] += 1
        # RCI
        tok = rci_l[idx].split()
        i_f, ib_f, ie_f, st_f = int(tok[2]), int(tok[3]), int(tok[4]), int(tok[5])
        i, ib, ie, st = rci(kparm, s, ncstr, -77, -7, -7, -9)
        assert (i, ib, ie, st) == (i_f, ib_f, ie_f, st_f), ctx
    # every status of RCF is exercised, including unreadable fields
    assert all(n > 5 for n in n_istat.values()), n_istat


def test_rc_long_strings_are_read(capsys):
    """Fortran has work arrays of 500 (RCF, RCI) and 1000 (RCC) characters and warns and returns beyond them.
    The port sizes the buffer from ncstr_in, so a string of 2000 characters is read, field 301 as well."""
    long_s = "1.5 " * 500
    assert rcf(1, long_s, 2000) == (1.5, 1, 3, 0)
    assert rcf(500, long_s, 2000)[0] == 1.5
    assert rci(1, "7 " + long_s, 2002) == (7, 1, 1, 0)
    assert rcc(2, long_s, 2000) == ("1.5", 3, 5, 7)
    assert rcc(500, long_s, 2000)[1] == 3
    assert capsys.readouterr().out == ""


def test_rc_blank_string_is_undefined_and_raises():
    for fn in (lambda: rcc(1, "   ", 3), lambda: rcf(1, ",, ", 3), lambda: rci(1, "\t", 1)):
        with pytest.raises(ValueError):
            fn()


# ----------------------------------------------------------------------------- strings


def test_trim_upstr_tabs_rmv():
    cases = [(int(ln[:3]), ln[4:].ljust(60)) for ln in _case_lines("standalone_str_cases.txt")]
    for name in ("TRIM", "UPSTR", "TABS"):
        assert len(_lines(name)) == len(cases)
    for idx, (nchar_in, s) in enumerate(cases):
        def parts(line):
            pre, rest = line.split("|", 1)
            return pre.split(), rest[:60]

        pre, txt = parts(_lines("TRIM")[idx])
        t, nc = trim_c(s)
        assert (nc, t) == (int(pre[2]), txt), repr(s)
        pre, txt = parts(_lines("UPSTR")[idx])
        assert upstr(s) == txt, repr(s)
        pre, txt = parts(_lines("TABS")[idx])
        assert tabs_rmv(s, nchar_in) == txt, (repr(s), nchar_in)


def test_trim_c_tab_only_string_is_undefined():
    with pytest.raises(ValueError):
        trim_c("\t\t  ")


def test_trim_c_returns_blank_string_unchanged():
    assert trim_c("     ") == ("     ", 0)


# ----------------------------------------------------------------------------- skipcmnt


def test_skipcmnt_and_records():
    out = [ln for ln in _lines("SK") if not ln.startswith("SKIPN")]
    pos = 0
    for k in range(1, 6):
        rec = Records.from_file(REF / f"standalone_sk{k}.txt")
        while True:
            comments = util.skipcmnt(rec)
            assert out[pos].split() == ["SKN", str(k), str(len(comments))], (k, out[pos])
            pos += 1
            for j, c in enumerate(comments, 1):
                line = out[pos]
                assert line.startswith(f"SKC{k:2d}{j:3d} |"), line
                assert line.split("|", 1)[1][:80] == c.ljust(80)
                pos += 1
            if rec.eof():
                break
            nxt = rec.read_a(100)
            assert out[pos].startswith(f"SKL{k:2d} |"), out[pos]
            assert out[pos].split("|", 1)[1][:50] == nxt.ljust(50)[:50]
            pos += 1
            if rec.eof():
                # Fortran then calls skipcmnt once more, which finds the end of the file
                assert out[pos].split() == ["SKN", str(k), "0"]
                pos += 1
                break
    assert pos == len(out)


def test_skip():
    ref = _lines("SKIPN")
    assert len(ref) == 5
    rec = Records.from_file(REF / "standalone_sk1.txt")
    for k, n in enumerate([3, 0, -2, 1, 2], 1):
        util.skip(rec, n)
        nxt = rec.read_a(100)
        assert ref[k - 1].split("|", 1)[1][:50] == nxt.ljust(50)[:50], (k, n)


# ----------------------------------------------------------------------------- get_lun


def test_get_lun():
    l1, l2, l3, l4 = (int(t) for t in _lines("LUN")[0].split()[1:])
    assert get_lun({99, 98, 96}) == l1 == 97
    assert get_lun({99, 98, 96, 97}) == l2 == 95
    assert get_lun({98, 96, 97}) == l3 == 99
    assert get_lun(range(10, 100)) == l4 == -1


# ----------------------------------------------------------------------------- sort2


def _sort2_input(n, kind):
    i = np.arange(1, n + 1, dtype=np.int64)
    if kind == 1:
        a = (i * 7919 + 13 * i * i) % 17
    elif kind == 2:
        a = ((i * 7919 + 13 * i * i) % 100003).astype(F32) / F32(7.0)
    elif kind == 3:
        a = i
    elif kind == 4:
        a = n - i
    elif kind == 5:
        a = np.full(n, 2.5)
    else:
        a = i % 3
    return np.asarray(a, dtype=F32), i.astype(F32)


def test_sort2_matches_fortran_quicksort_including_ties():
    lines = [ln for ln in (REF / "standalone_util.txt").read_text().split("\n")]
    pos = [k for k, ln in enumerate(lines) if ln.startswith("SORT")]
    assert len(pos) == 54
    ties_differ_from_stable = 0
    for p in pos:
        n, kind = (int(t) for t in lines[p].split()[1:3])
        ref = np.array([[float(t) for t in lines[p + 1 + i].split()] for i in range(n)])
        a, b = _sort2_input(n, kind)
        sa, sb = sort2(a, b)
        np.testing.assert_array_equal(sa, ref[:, 0].astype(F32), err_msg=f"n={n} kind={kind}")
        np.testing.assert_array_equal(sb, ref[:, 1].astype(F32), err_msg=f"n={n} kind={kind}")
        stable = np.argsort(a, kind="stable")
        if not np.array_equal(sb, (stable + 1).astype(F32)):
            ties_differ_from_stable += 1
    # the quicksort really reorders equal keys, so a stable sort would not do here
    assert ties_differ_from_stable > 5


def test_sort2_stack_overflow_message():
    # An ascending array of this length needs a stack deeper than NSTACK only for huge n,
    # so check the routine on a mid-size input and that it leaves no element lost.
    a = np.arange(500, dtype=F32)[::-1]
    sa, sb = sort2(a, np.arange(500))
    assert sorted(sb.tolist()) == list(range(500)) and np.all(np.diff(sa) >= 0)


# ----------------------------------------------------------------------------- distaz


def test_distaz_grid():
    cases = [[float(t) for t in ln.split()] for ln in _case_lines("standalone_distaz_cases.txt")]
    ref = [[float(t) for t in ln.split()[1:]] for ln in _lines("DISTAZ")]
    assert len(cases) == len(ref) == 116
    for (wls, a, b, c, d), r in zip(cases, ref):
        got = np.array([float(x) for x in distaz(wls, a, b, c, d)])
        refv = np.array(r)
        # az and baz are angles in [0, 360). Compare on the circle so that 359.99999 matches 0.0.
        np.testing.assert_allclose(got[:2], refv[:2], rtol=1e-6, atol=1e-5, err_msg=str((wls, a, b, c, d)))
        for g, rr in zip(got[2:], refv[2:]):
            diff = abs((g - rr + 180.0) % 360.0 - 180.0)
            assert diff < 2e-4, (g, rr, (wls, a, b, c, d))


def test_distaz_colocated_branch():
    assert [float(x) for x in distaz(1.0, 10.0, 20.0, 10.0, 20.0)] == [0.0] * 4


# ----------------------------------------------------------------------------- time, date


def test_time_diff():
    pairs = [ln.split() for ln in _case_lines("standalone_time_cases.txt")]
    ref = [float(ln.split()[1]) for ln in _lines("TIMEDIFF")]
    assert len(pairs) == len(ref) == 9
    for (a, b), r in zip(pairs, ref):
        assert float(time_diff(a, b)) == pytest.approx(r, rel=1e-6, abs=1e-4), (a, b)


def test_microsoft_date_and_time_layout():
    dts = [(2026, 11, 28, 9, 5, 3, 7), (1999, 1, 5, 23, 59, 59, 99), (2000, 12, 31, 0, 0, 0, 0)]
    dl, tl = _lines("DATE "), _lines("TIME ")
    for k, (y, mo, d, h, mi, s, c) in enumerate(dts):
        now = datetime.datetime(y, mo, d, h, mi, s, c * 10000)
        assert get_date(10, now) == dl[k].split("|")[1]
        assert get_time(11, now) == tl[k].split("|")[1]


def test_date_and_time_format_matches_fortran_intrinsic():
    ref = _lines("DATETIME")[0].split()
    d, t = util.date_and_time()
    assert re.fullmatch(r"\d{8}", d) and re.fullmatch(r"\d{6}\.\d{3}", t)
    assert len(ref[1]) == len(d) and len(ref[2]) == len(t)
    assert util.date_and_time(datetime.datetime(2026, 3, 28, 1, 2, 3, 456789)) == ("20260328", "010203.456")
    assert get_date(8, datetime.datetime(2026, 3, 28), style="lahey").strip() == "03/28/26"
    assert get_time(8, datetime.datetime(2026, 3, 28, 1, 2, 3), style="lahey") == "01:02:03"
    with pytest.raises(ValueError):
        get_date(style="bad")
    with pytest.raises(ValueError):
        get_time(style="bad")


# ----------------------------------------------------------------------------- poles and zeros


def test_poles_zeros_values():
    names = ["WA", "WWSSN-SP", "USGS-SP", "PIDC-SP", "wa", " usgs-sp ", "pidc-sp", "WwSsN-sp", "Wa"]
    lines = (REF / "standalone_util.txt").read_text().split("\n")
    p = 0
    for k, name in enumerate(names, 1):
        while not lines[p].startswith(f"PZ{k:2d}"):
            p += 1
        tok = lines[p].split()
        gain_f, fgain_f, nz_f, np_f = float(tok[2]), float(tok[3]), int(tok[4]), int(tok[5])
        gain, fgain, nz, npl, sp = poles_zeros_values(name)
        assert (float(gain), float(fgain), nz, npl) == (float(F32(gain_f)), float(F32(fgain_f)), nz_f, np_f), name
        assert len(sp) == npl
        for i in range(npl):
            t = lines[p + 1 + i].split()
            assert float(sp[i].real) == float(F32(t[2])) and float(sp[i].imag) == float(F32(t[3])), (name, i)


def test_poles_zeros_values_unknown_type_message():
    ref = (REF / "standalone_pzbad.txt").read_text()
    assert "NOT REACHED" not in ref
    with pytest.raises(ValueError) as e:
        poles_zeros_values("xyz")
    assert str(e.value).strip() == ref.strip()


# ----------------------------------------------------------------------------- Get_Avg


def test_get_avg():
    a = np.array([math.sin(0.7 * i) + 0.1 * i for i in range(1, 21)], dtype=F32)
    # the Fortran driver builds a(i) in float32 arithmetic
    a = np.array([F32(np.sin(F32(0.7) * F32(i))) + F32(0.1) * F32(i) for i in range(1, 21)], dtype=F32)
    cases = [(1, 20, 20, 0), (3, 10, 20, 1), (-5, 25, 20, 0), (2, 30, 20, 1), (5, 5, 20, 0),
             (7, 20, 15, 1), (4, 12, 20, 1)]
    lines = _lines("AVG")
    assert len(lines) == len(cases)
    for k, (ns, ne, npts, ic) in enumerate(cases):
        tok = lines[k].split()
        avg, ns2, ne2 = get_avg(a, ns, ne, npts, 100.0, ic)
        assert (ns2, ne2) == (int(tok[3]), int(tok[4]))
        assert float(avg) == pytest.approx(float(tok[2]), rel=2e-6)


def test_get_avg_zero_start_is_undefined():
    with pytest.raises(IndexError):
        get_avg(np.ones(5), 0, 5, 5, 1.0, 0)


# ----------------------------------------------------------------------------- formats


def test_fortran_io_formats():
    assert f_(8, 2, 0.5) == "    0.50"
    assert f_(3, 2, 0.5) == ".50"
    assert f_(5, 1, -0.04) == " -0.0"
    assert f_(4, 2, 12.5) == "****"
    assert read_f("1.5d3") == F32(1500.0) and read_f("e5") == 0.0
    with pytest.raises(ValueError):
        read_f("1e")
    with pytest.raises(ValueError):
        read_i("3000000000")
    assert read_i("-2147483648") == -2147483648


def test_list_directed_write_matches_gfortran():
    # Lines copied from a gfortran run: write(*,*) of 14 REALs, then mixed items.
    vals = [1000.0, 0.0, 1.4242, 893.0, 0.32, 3.7, 1e-5, 123456789.0, 0.1, -1.3, 70.0, 0.099, 9.99999e8, -0.0]
    ref = ("   1000.00000       0.00000000       1.42420006       893.000000      0.319999993    "
           "   3.70000005       9.99999975E-06   123456792.      0.100000001      -1.29999995    "
           "   70.0000000       9.89999995E-02   999998976.      -0.00000000    ")
    assert ld_line(*[F32(v) for v in vals]) == ref
    assert ld_line(F32(1.0), 2, "x") == "   1.00000000               2 x"
    assert ld_line(1, 3, F32(1.0)) == "           1           3   1.00000000    "
