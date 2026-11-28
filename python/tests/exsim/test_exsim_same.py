"""Routines of exsim_dmb_included_subprograms.for that are identical to routines already ported in smsim.

The diff (reference/harness/exsim/diff_exsim.py) reports the code of these routines as the same, apart from
comments, blanks, case and the relational operators .eq. / ==, as in the SMSIM sources named in COVERAGE_exsim.md:
trim_c, upstr, skip, skipcmnt, get_lun, avg_std, time_diff, ran1, gasdev, locate, locate_d, yintrf, zbrent, find_h,
dist_3df, km2deg_f, deg2km_f, gsprd_f, buttrlcf. The tests run the ported function against a Fortran driver that includes
the EXSIM file (reference/harness/exsim/test_exsim_same.for, made by make_exsim_same.py, run by run_exsim_same.sh).
zbrent, find_h and dist_3df are the ff_subprograms.for versions (smsim.ff_subs).
"""

import numpy as np
import pytest

from _exref import REF
from smsim import ff_subs, reff
from smsim.filters import buttrlcf as buttrlcf_smsim
from smsim.fortran_io import FortranRuntimeError, Records
from smsim.rng import Rng
from smsim.util import avg_std, get_lun, locate, skip, time_diff, trim_c, upstr
from exsim.source import buttrlcf as buttrlcf32
from exsim import _f32 as exsim_f32

F = np.float32


def _rows(case, prefix):
    out = []
    for ln in (REF / f"same_{case}.txt").read_text().split("\n"):
        if ln.startswith(prefix + " ") or ln == prefix:
            out.append(ln[len(prefix):].split())
    return out


def _f(tok):
    return F(float(tok))


def _stdout(case):
    lines = (REF / f"same_{case}.out").read_text().splitlines()
    return [ln for ln in lines if not ln.startswith("Note:")]


def _check_floats(got, tokens, ctx=""):
    ref = np.array([_f(t) for t in tokens], dtype=F)
    np.testing.assert_array_equal(np.array([F(g) for g in got], dtype=F), ref, err_msg=ctx)


def _ang_close(a, b, tol=1e-4):
    return abs((float(a) - float(b) + 180.0) % 360.0 - 180.0) <= tol


def _ulp_diff(a, b):
    def key(x):
        i = x.view(np.int32).astype(np.int64)
        return np.where(i < 0, -(2**31) - i, i)
    return np.abs(key(a) - key(b))


# ----------------------------------------------------------------------------- strings and files


def _lines(case, prefix):
    """Raw lines 'PREFIX ... |text|' of the extra output."""
    return [ln for ln in (REF / f"same_{case}.txt").read_text().split("\n") if ln.startswith(prefix + " ")]


def _bars(line):
    return line[line.index("|") + 1:line.rindex("|")]


def test_trim_c_and_upstr():
    tab = "\t"
    inputs = [" abc ", "abc", "   leading", "trailing   ", "  both  ends  ", tab + "tab lead", "tab trail" + tab, "x", " ",
              "a  b   c", "a" + tab + "b", "1234567890123456789012345678901234567890",
              "  123456789012345678901234567890123456", tab + " mix" + tab + " of " + tab + "tabs "]
    rows = _lines("extra", "TRIM")
    assert len(rows) == len(inputs)
    for s, ln in zip(inputs, rows):
        got, nc = trim_c(s.ljust(40))
        assert nc == int(ln.split()[1]) and got == _bars(ln), (s, got, ln)
    ups = ["MiXed Case 123 [ ] { } ~ `", "abcxyz ABCXYZ @ ` {", "already UPPER", "z{|}~ a@[]^_"]
    rows = _lines("extra", "UP")
    assert len(rows) == 4
    for s, ln in zip(ups, rows):
        assert upstr(s.ljust(40)) == _bars(ln)


def _fortran_comments(rows):
    """Group SKCMNT / CM lines: {k: [comment, ...]}."""
    out, cur = {}, None
    for ln in rows:
        if ln.startswith("SKCMNT"):
            cur = int(ln.split()[1])
            out[cur] = []
        elif ln.startswith("CM "):
            out[cur].append(_bars(ln))
    return out


def test_skip_and_skipcmnt():
    a = ["! comment 1", "! comment 2", "  | bar comment", "data line A", "!c after", "data line B", "plain line",
         "plain line 2", "! trailing c1", "   ! trailing c2"]
    ref = (REF / "same_extra.txt").read_text().split("\n")
    com = _fortran_comments([ln for ln in ref if ln.startswith(("SKCMNT", "CM "))])
    lines = [_bars(ln) for ln in ref if ln.startswith("LINE ")]
    r = Records(lines=a)
    got = {}
    got[1] = r.skipcmnt()
    l1 = r.read_a(80)
    got[2] = r.skipcmnt()
    l2 = r.read_a(80)
    skip(r, -3)  # skip(lunit, n) with n < 1 reads nothing
    skip(r, 0)
    skip(r, 1)
    l3 = r.read_a(80)
    got[3] = r.skipcmnt()
    r2 = Records(lines=["not a comment", "! c", "data"])
    got[4] = r2.skipcmnt()
    l4 = r2.read_a(80)
    assert [l1, l2, l3, l4] == lines == ["data line A", "data line B", "plain line 2", "data"]
    assert {k: v for k, v in got.items()} == com
    assert {k: len(v) for k, v in com.items()} == {1: 3, 2: 1, 3: 2, 4: 2}


def test_get_lun():
    rows = _rows("extra", "LUN")
    assert len(rows) == 1 + 89 + 1  # 0 open, 89 opens (units 99 to 10 but 40), all closed
    open_units = {40}
    for k, lun in rows:
        k, lun = int(k), int(lun)
        if k == 0:
            assert get_lun({40}) == lun == 99
            continue
        if k == -1:
            assert get_lun({40}) == lun
            continue
        open_units.add(k)
        assert get_lun(open_units) == lun, k
    assert int(rows[-1][1]) == 99  # all closed again
    assert get_lun(set(range(10, 100))) == -1


# ----------------------------------------------------------------------------- random numbers


SEEDS = [1, 309, 12345, 2147483646, 0, -77]


def _iseed(s):
    return s if s < 0 else -abs(s)


@pytest.mark.parametrize("s", SEEDS)
def test_ran1_exact_and_state(s):
    ran = np.array([float(r[2]) for r in _rows("extra", "RAN") if int(r[0]) == s], dtype=F)
    st = [int(r[1]) for r in _rows("extra", "RANST") if int(r[0]) == s][0]
    assert len(ran) == 300
    rng = Rng(_iseed(s))
    np.testing.assert_array_equal(rng.ran1_array(300), ran)
    assert rng.idum == st


@pytest.mark.parametrize("s", SEEDS)
def test_gasdev_exact_and_state(s):
    gas = np.array([float(r[2]) for r in _rows("extra", "GAS") if int(r[0]) == s], dtype=F)
    assert len(gas) == 301
    rng = Rng(_iseed(s))
    got = rng.gasdev_array(301)
    np.testing.assert_array_equal(got, gas)  # logf of the C runtime, as in the Fortran executable
    assert rng.idum == [int(r[1]) for r in _rows("extra", "GASST") if int(r[0]) == s][0]
    # the pair state (iset, gset) and the ran1 table: next ran1, then next gasdev
    assert rng.ran1() == _f([r[1] for r in _rows("extra", "GASRAN") if int(r[0]) == s][0])
    nxt = _f([r[1] for r in _rows("extra", "GASGAS") if int(r[0]) == s][0])
    assert rng.gasdev() == nxt


# ----------------------------------------------------------------------------- statistics, time, filter


def test_avg_std():
    rows = _rows("extra", "AVGSTD")
    assert len(rows) == 12
    for k, (ic, n) in enumerate([(1, 1), (2, 2), (3, 5), (4, 17), (5, 60), (6, 3)]):
        d = np.array([F(1.5) + F(2.0) * exsim_f32.sin(F(0.7) * F(i * ic)) + F(0.03) * F(i) for i in range(1, n + 1)], dtype=F)
        if ic == 6:
            d = np.array([F(1.0e-3) * F(10.0) ** F(i) for i in range(1, n + 1)], dtype=F)
        d = np.where(d <= 0, F(0.01) * np.arange(1, n + 1, dtype=F), d).astype(F)
        for it in (1, 2):
            ref = rows[2 * k + it - 1]
            assert int(ref[1]) == n
            avg, std = avg_std(d, it)
            np.testing.assert_array_equal(np.array([avg, std], dtype=F), np.array([_f(ref[3]), _f(ref[4])]),
                                          err_msg=f"set {ic} itype {it}")


def test_time_diff():
    rows = _rows("extra", "TD")
    assert len(rows) == 7
    for a, b, e in rows:
        assert F(time_diff(a, b)) == _f(e), (a, b)


def test_buttrlcf_float64_and_float32_versions():
    fcv, nov = [0.0, 0.05, 0.5, 2.0], [1, 2, 4, 8]
    rows = _rows("extra", "BUTT")
    assert len(rows) == 4 * 4 * 24
    n = 0
    for fc in fcv:
        for no in nov:
            ref = np.array([float(rows[n + k][3]) for k in range(24)], dtype=F)
            fv = np.array([float(rows[n + k][2]) for k in range(24)], dtype=F)  # the frequencies of the Fortran run
            got64 = buttrlcf_smsim(fv, fc, no)
            np.testing.assert_allclose(got64, ref, rtol=1e-5, atol=1e-30)
            got32 = buttrlcf32(fv, fc, no)
            assert got32.dtype == F
            np.testing.assert_array_equal(got32, ref)
            n += 24


# ----------------------------------------------------------------------------- locate, zbrent, find_h, dist_3df, ...


def test_locate_and_locate_d():
    xa = np.array([1, 2, 4, 8, 16, 32], dtype=F)
    xd = xa[::-1].copy()
    xs = np.array([0.5, 1.5, 1.5, 2.5, 100.0, 200.0, 1.0e6], dtype=F)
    xg = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 8.0, 10.0, 16.0, 20.0, 31.9, 32.0, 40.0, 0.0]
    dg = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 8.0, 10.0, 16.0, 20.0, 31.9, 32.0, 40.0, 0.1]
    loca, locd, locs, lda, ldd = (_rows("main", t) for t in ("LOCA", "LOCD", "LOCS", "LDA", "LDD"))
    assert len(loca) == len(locd) == len(locs) == len(lda) == len(ldd) == 15
    for i, x in enumerate(xg):
        assert locate(xa, F(x)) + 1 == int(loca[i][1])
        assert locate(xd, F(x)) + 1 == int(locd[i][1])
        assert locate(xs, F(x)) + 1 == int(locs[i][1])
        assert reff.locate_d(xa.astype(float), dg[i]) == int(lda[i][1])
        assert reff.locate_d(xd.astype(float), dg[i]) == int(ldd[i][1])


def _funcs():
    one, two, three = F(1.0), F(2.0), F(3.0)
    return [
        lambda x: x * x - two,
        lambda x: x * x * x - x - one,
        lambda x: x - one,
        lambda x: one / x - F(0.3),
        lambda x: F(5.0) - x * x * x,
        lambda x: x * x * x * x * x - three * x + one,
        lambda x: F(50.0) / (x + one) - F(7.0) + F(0.01) * x,
        lambda x: (x - one) * (x - one) * (x - one) - F(0.5) * x,
    ]


def test_zbrent_converges_like_the_exsim_version():
    brackets = [(1.0, 2.0), (0.0, 3.0), (1.0, 5.0), (0.5, 10.0), (0.0, 4.0), (-1.0, 1.0), (0.1, 100.0), (-3.0, 4.5)]
    tols = [0.1, 0.001, 1.0e-6, 1.0e-8]
    funcs = _funcs()
    for idx in range(9):
        rows = _rows("main", f"ZB{idx + 1}")
        assert len(rows) == 4
        for k, tol in enumerate(tols):
            f, (x1, x2) = (funcs[idx], brackets[idx]) if idx < 8 else (funcs[1], (3.0, 0.0))
            assert F(ff_subs.zbrent(f, x1, x2, tol)) == _f(rows[k][1]), (idx + 1, tol)


def test_zbrent_unbracketed_root_prints_and_stops(capsys):
    with pytest.raises(FortranRuntimeError):
        ff_subs.zbrent(lambda x: x * x + F(1.0), 0.0, 1.0, 0.001)
    assert capsys.readouterr().out.splitlines() == _stdout("zb_stop")


def test_zbrent_iteration_limit_prints_and_returns_b(capsys):
    def fsgn(x):
        return F(1.0) if x > 0 else (F(-1.0) if x < 0 else F(0.0))

    got = ff_subs.zbrent(fsgn, -0.7, 1.0, 0.0)
    assert capsys.readouterr().out.splitlines() == _stdout("zb_iter") == ["  zbrent exceeding maximum iterations"]
    assert F(got) == _f(_rows("zb_iter", "ZBITER")[0][0])


def test_find_h_all_cases_and_nan(capsys):
    rxs, rzs = [-3.0, 2.0, 5.0, 10.0, 14.0], [-2.0, 1.0, 3.0, 6.0, 9.0]
    rows = _rows("main", "FINDH")
    assert len(rows) == 25
    cases, k = set(), 0
    for rx in rxs:
        for rz in rzs:
            h, ic = ff_subs.find_h(rx, rz, 1.0, 6.0, 2.0, 10.0)
            assert F(h) == _f(rows[k][2]) and ic == int(rows[k][3]), (rx, rz)
            cases.add(ic)
            k += 1
    assert cases == set(range(1, 10))
    assert capsys.readouterr().out == ""
    ref = _rows("findh_nan", "FINDHNAN")[0]
    h, ic = ff_subs.find_h(float("nan"), 1.0, 1.0, 6.0, 2.0, 10.0, -1.5, -3)
    assert (float(h), ic) == (float(_f(ref[0])), int(ref[1])) == (-1.5, -3)
    assert capsys.readouterr().out.splitlines() == _stdout("findh_nan") == [" ERROR: Region not found in find_h"]


def _check_dist_row(r, ref, ctx):
    vals = [r.d_jb, r.az_jb, r.d_cd2f, r.az_cd2f, r.d_c, r.az_c, r.d_sta_n, r.d_sta_e, r.rx_nga, r.ry0_nga]
    ref_v = [_f(t) for t in ref[1:11]]
    for idx in (0, 2, 3, 4, 5, 6, 7, 8, 9):
        assert F(vals[idx]) == ref_v[idx], (ctx, idx, vals[idx], ref_v[idx])
    assert F(vals[1]) == ref_v[1], (ctx, vals[1], ref_v[1])
    assert (r.icase_cd2f, r.icase_c, r.icase_jb) == tuple(int(t) for t in ref[11:14]), ctx


def test_dist_3df_geographic_and_cartesian_grids_and_debug_lines(capsys):
    rlat, rlon = [34.0, 0.0, -20.0, 60.0], [-118.0, 0.0, 150.0, 10.0]
    strikes, dips, hs, w1s = [0.0, 45.0, 120.0, 300.0], [90.0, 60.0, 30.0, 0.0], [0.0, 5.0], [0.0, 2.5]
    offs = [F(v) for v in (-0.3, 0.0, 0.1, 0.2, 0.5)]
    kn = [-15.0, -3.0, 0.0, 4.0, 12.0, 35.0]
    kref = [(0.0, 0.0), (10.0, -20.0)]
    geo, cart = _rows("d3df", "D3DG"), _rows("d3df", "D3DC")
    assert len(geo) == 4 * 4 * 4 * 2 * 2 * 25 and len(cart) == 2 * 4 * 4 * 2 * 2 * 36
    seen = set()
    n = 0
    for ir in range(4):
        for st in strikes:
            for dp in dips:
                for h in hs:
                    for w1 in w1s:
                        for oa in offs:
                            for ob in offs:
                                r = ff_subs.dist_3df(False, F(rlat[ir]) + oa, F(rlon[ir]) + ob, rlat[ir], rlon[ir], h, st,
                                                     dp, w1, 9.0, 0.0, 29.4, 3.0)
                                _check_dist_row(r, geo[n], f"geographic row {n + 1}")
                                seen.update((r.icase_jb, r.icase_cd2f, r.icase_c))
                                n += 1
    n = 0
    for ir in range(2):
        for st in strikes:
            for dp in dips:
                for h in hs:
                    for w1 in w1s:
                        for a in kn:
                            for b in kn:
                                r = ff_subs.dist_3df(True, F(kref[ir][0]) + F(a), F(kref[ir][1]) + F(b), kref[ir][0],
                                                     kref[ir][1], h, st, dp, w1, 9.0, 0.0, 29.4, 3.0)
                                _check_dist_row(r, cart[n], f"cartesian row {n + 1}")
                                n += 1
    assert seen == set(range(1, 10))
    got = capsys.readouterr().out.splitlines()
    want = _stdout("d3df")
    assert len(got) == len(want) == 2 * (len(geo) + len(cart))
    assert got == want


def test_km2deg_f():
    vns, ves = [-50.0, 0.0, 12.5, 300.0], [-80.0, 0.0, 7.5, 250.0]
    lats, lons = [0.0, 0.5, 14.7, 34.0, 69.99, 70.0, 45.0], [-118.0, 0.0, 150.25]
    rows = _rows("main", "K2D")
    assert len(rows) == 4 * 4 * 7 * 3
    n = 0
    for vn in vns:
        for ve in ves:
            for lat in lats:
                for lon in lons:
                    _check_floats(reff.km2deg_f(vn, ve, lat, lon), rows[n], (vn, ve, lat, lon))
                    n += 1


def test_deg2km_f():
    lats, offs = [-60.5, -1.0, 0.0, 0.3, 34.0, 45.5, 70.0, 69.5], [-2.0, 0.0, 0.7, 5.0]
    rows = _rows("main", "D2K")
    assert len(rows) == 8 * 4 * 4
    n = 0
    for lat in lats:
        for oi in offs:
            for oj in offs:
                _check_floats(reff.deg2km_f(F(lat) + F(oi), F(10.0) + F(oj), lat, 10.0), rows[n], (lat, oi, oj))
                n += 1


def test_yintrf():
    xa, ya = [1, 2, 4, 8], [10, 20, 15, 5]
    xd, yd = xa[::-1], ya[::-1]
    xg = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 9.0, 3.3, 7.77]
    rows = _rows("main", "YINT")
    assert len(rows) == 11
    for i, x in enumerate(xg):
        assert F(reff.yintrf(x, xa, ya)) == _f(rows[i][1]), x
        assert F(reff.yintrf(x, xd, yd)) == _f(rows[i][2]), x


def test_gsprd_f_with_entry_setup():
    rl = [[1.0, 70.0, 140.0], [1.0], [1.0, 50.0], [1.0, 5.0, 12.0, 30.0, 60.0, 90.0, 140.0, 200.0, 400.0, 800.0]]
    aa = [[-1.3, 0.2, -0.5], [-1.0], [-1.1, -0.5], [-1.0, -0.8, -0.5, 0.1, 0.3, -0.2, -1.0, -1.4, -0.3, 0.0]]
    bb = [[0.0, 0.0, 0.0], [0.1], [0.05, 0.05], [0.0, 0.01, 0.0, 0.02, 0.0, 0.03, 0.0, 0.0, 0.01, 0.0]]
    mm = [[6.5] * 3, [6.0], [6.5] * 2, [6.0] * 10]
    rg = [0.1, 0.5, 1.0, 1.5, 4.0, 10.0, 50.0, 69.9, 70.0, 100.0, 139.99, 140.0, 300.0, 1000.0]
    rows = _rows("main", "GSPRD")
    assert len(rows) == 4 * 3 * 14
    n = 0
    for ic in range(4):
        for mag in [5.0, 6.5, 7.5]:
            g1 = reff.gsprd_f_setup(1.0, len(rl[ic]), rl[ic], aa[ic], bb[ic], mm[ic], mag)
            for r in rg:
                _check_floats([g1(r)], rows[n][3:4], f"cfg {ic + 1} mag {mag} r {r}")
                n += 1
    rowsr = _rows("main", "GSPRDR")
    g = reff.gsprd_f_setup(2.0, 2, [2.0, 40.0], [-1.2, 0.1], [0.0, 0.0], [6.0, 6.0], 6.0)
    for r, row in zip(rg, rowsr):
        assert F(g(r)) == _f(row[1])
