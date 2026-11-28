"""Routines of ff_subprograms.for against the original file (driver: harness/test_ff_subs.for, built by
build_ff_rv.sh; the driver includes ff_subprograms.for unedited).

smsim.ff_subs holds the ports of the four routines that differ from reff_included_subprograms.for (zbrent,
dist_3df, find_h, q_f). The other routines of the file (km2deg_f, deg2km_f, yintrf, locate_d, gsprd_f,
gsprd_q_f, gsprd_q_avg_f) have the same code as the main library, so their ports in smsim.reff are tested
here too, against the ff_subprograms.for build. Every REAL result must equal the Fortran value bit for bit.
"""

import numpy as np
import pytest

from _ref import REF
from smsim import ff_subs, reff
from smsim.fortran_io import FortranRuntimeError

F = np.float32
D = REF / "ff_rv"


def _rows(case, prefix):
    out = []
    for ln in (D / f"ff_{case}.txt").read_text().split("\n"):
        if ln.startswith(prefix + " ") or ln == prefix:
            out.append(ln[len(prefix):].split())
    return out


def _f(tok):
    return F(float(tok))


def _stdout(case):
    lines = (D / f"{case}.out").read_text().splitlines()
    return [ln for ln in lines if not ln.startswith("Note:")]


def _check_floats(got, tokens, ctx=""):
    ref = np.array([_f(t) for t in tokens], dtype=F)
    np.testing.assert_array_equal(np.array([F(g) for g in got], dtype=F), ref, err_msg=ctx)


# ----------------------------------------------------------------------------- zbrent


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


def test_zbrent_converges_like_the_ff_version():
    brackets = [(1.0, 2.0), (0.0, 3.0), (1.0, 5.0), (0.5, 10.0), (0.0, 4.0), (-1.0, 1.0),
                (0.1, 100.0), (-3.0, 4.5)]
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
    assert _stdout("zb_stop") == ["  root must be bracketed for zbrent; STOPPING EXECUTION"]


def test_zbrent_iteration_limit_prints_and_returns_b(capsys):
    # sign(x) jumps at its root, so bisection toward 0 never meets the tolerance 2*EPS*|b| in 100 iterations
    def fsgn(x):
        return F(1.0) if x > 0 else (F(-1.0) if x < 0 else F(0.0))

    got = ff_subs.zbrent(fsgn, -0.7, 1.0, 0.0)
    assert capsys.readouterr().out.splitlines() == _stdout("zb_iter")
    assert _stdout("zb_iter") == ["  zbrent exceeding maximum iterations"]
    assert F(got) == _f(_rows("zb_iter", "ZBITER")[0][0])


# ----------------------------------------------------------------------------- find_h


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


# ----------------------------------------------------------------------------- dist_3df


def _check_dist_row(r, ref, ctx):
    vals = [r.d_jb, r.az_jb, r.d_cd2f, r.az_cd2f, r.d_c, r.az_c, r.d_sta_n, r.d_sta_e, r.rx_nga, r.ry0_nga]
    ref_v = [_f(t) for t in ref[1:11]]
    for idx in range(10):
        assert F(vals[idx]) == ref_v[idx], (ctx, idx, vals[idx], ref_v[idx])
    assert (r.icase_cd2f, r.icase_c, r.icase_jb) == tuple(int(t) for t in ref[11:14]), ctx


def test_dist_3df_geographic_and_cartesian_grids_and_debug_lines(capsys):
    rlat, rlon = [34.0, 0.0, -20.0, 60.0], [-118.0, 0.0, 150.0, 10.0]
    strikes, dips, hs, w1s = [0.0, 45.0, 120.0, 300.0], [90.0, 60.0, 30.0, 0.0], [0.0, 5.0], [0.0, 2.5]
    offs = [F(v) for v in (-0.3, 0.0, 0.1, 0.2, 0.5)]
    kn = [-15.0, -3.0, 0.0, 4.0, 12.0, 35.0]
    kref = [(0.0, 0.0), (10.0, -20.0)]
    geo, cart = _rows("d3df", "D3DG"), _rows("d3df", "D3DC")
    assert len(geo) == 4 * 4 * 4 * 2 * 2 * 25 and len(cart) == 2 * 4 * 4 * 2 * 2 * 36
    seen = {"jb": set(), "cd": set(), "c": set(), "ry0_pos": 0, "ry0_zero": 0}
    n = 0
    for ir in range(4):
        for st in strikes:
            for dp in dips:
                for h in hs:
                    for w1 in w1s:
                        for oa in offs:
                            for ob in offs:
                                alat, alon = F(rlat[ir]) + oa, F(rlon[ir]) + ob
                                r = ff_subs.dist_3df(False, alat, alon, rlat[ir], rlon[ir], h, st, dp, w1,
                                                     9.0, 0.0, 29.4, 3.0)
                                _check_dist_row(r, geo[n], f"geographic row {n + 1}")
                                seen["jb"].add(r.icase_jb)
                                seen["cd"].add(r.icase_cd2f)
                                seen["c"].add(r.icase_c)
                                seen["ry0_pos" if r.ry0_nga > 0 else "ry0_zero"] += 1
                                n += 1
    assert n == len(geo)
    n = 0
    for ir in range(2):
        for st in strikes:
            for dp in dips:
                for h in hs:
                    for w1 in w1s:
                        for a in kn:
                            for b in kn:
                                r = ff_subs.dist_3df(True, F(kref[ir][0]) + F(a), F(kref[ir][1]) + F(b),
                                                     kref[ir][0], kref[ir][1], h, st, dp, w1, 9.0, 0.0, 29.4, 3.0)
                                _check_dist_row(r, cart[n], f"cartesian row {n + 1}")
                                seen["jb"].add(r.icase_jb)
                                seen["cd"].add(r.icase_cd2f)
                                seen["c"].add(r.icase_c)
                                n += 1
    assert n == len(cart)
    assert seen["jb"] == seen["cd"] == seen["c"] == set(range(1, 10))
    assert seen["ry0_pos"] > 0 and seen["ry0_zero"] > 0
    # the DEBUG lines written at every call: icase_jb, rx_jb, s2_jb, s1_jb, ry0_nga, rx_nga
    got = capsys.readouterr().out.splitlines()
    want = _stdout("d3df")
    assert len(got) == len(want) == 2 * (len(geo) + len(cart))
    assert got == want


# ----------------------------------------------------------------------------- q_f (same code as the main library)


def test_q_f_matches_ff_build():
    cfg = [(1.0, 1000.0, 0.0, 1.4242, 1.4242, 1.0, 893.0, 0.32, 3.7),
           (1.0, 600.0, 0.4, 2.0, 6.0, 3.0, 200.0, 0.8, 3.5),
           (1.0, 1000.0, 0.0, 3.0, 3.0, 3.0, 500.0, 0.5, 3.7),
           (0.5, 200.0, 0.2, 1.0, 2.0, 10.0, 800.0, 0.9, 3.7)]
    fs = [0.0, 0.1, 0.5, 1.0, 1.4242, 2.0, 3.0, 5.5, 6.0, 10.0, 100.0]
    rows = _rows("main", "QF")
    assert len(rows) == 44
    n = 0
    for k, c in enumerate(cfg, 1):
        q = ff_subs.q_f_setup(*c)
        for f in fs:
            assert int(rows[n][0]) == k
            assert F(q(f)) == _f(rows[n][2]), (k, f)
            n += 1


# ----------------------------------------------------------------------------- routines with the main-library code


def test_locate_d_matches_ff_build():
    xa = np.array([1, 2, 4, 8, 16, 32], dtype=float)
    xd = xa[::-1].copy()
    dg = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 8.0, 10.0, 16.0, 20.0, 31.9, 32.0, 40.0, 0.1]
    lda, ldd = _rows("main", "LDA"), _rows("main", "LDD")
    assert len(lda) == len(ldd) == 15
    for i, x in enumerate(dg):
        assert reff.locate_d(xa, x) == int(lda[i][1])
        assert reff.locate_d(xd, x) == int(ldd[i][1])


def test_km2deg_f_matches_ff_build():
    vns, ves = [-50.0, 0.0, 12.5, 300.0], [-80.0, 0.0, 7.5, 250.0]
    lats, lons = [0.0, 0.5, 14.7, 34.0, 69.99, 70.0, 45.0], [-118.0, 0.0, 150.25]
    rows = _rows("main", "K2D")
    assert len(rows) == 4 * 4 * 7 * 3
    n = 0
    for vn in vns:
        for ve in ves:
            for lat in lats:
                for lon in lons:
                    _check_floats(reff.km2deg_f(vn, ve, lat, lon), rows[n], f"km2deg_f{(vn, ve, lat, lon)}")
                    n += 1


def test_deg2km_f_matches_ff_build():
    lats, offs = [-60.5, -1.0, 0.0, 0.3, 34.0, 45.5, 70.0, 69.5], [-2.0, 0.0, 0.7, 5.0]
    rows = _rows("main", "D2K")
    assert len(rows) == 8 * 4 * 4
    n = 0
    for lat in lats:
        for oi in offs:
            for oj in offs:
                _check_floats(reff.deg2km_f(F(lat) + F(oi), F(10.0) + F(oj), lat, 10.0), rows[n], (lat, oi, oj))
                n += 1


def test_yintrf_matches_ff_build():
    xa, ya = [1, 2, 4, 8], [10, 20, 15, 5]
    xd, yd = xa[::-1], ya[::-1]
    xg = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 9.0, 3.3, 7.77]
    rows = _rows("main", "YINT")
    assert len(rows) == 11
    for i, x in enumerate(xg):
        assert F(reff.yintrf(x, xa, ya)) == _f(rows[i][1]), x
        assert F(reff.yintrf(x, xd, yd)) == _f(rows[i][2]), x


def test_gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build():
    rl = [[1.0, 70.0, 140.0], [1.0], [1.0, 50.0], [1.0, 5.0, 12.0, 30.0, 60.0, 90.0, 140.0, 200.0, 400.0, 800.0]]
    aa = [[-1.3, 0.2, -0.5], [-1.0], [-1.1, -0.5], [-1.0, -0.8, -0.5, 0.1, 0.3, -0.2, -1.0, -1.4, -0.3, 0.0]]
    bb = [[0.0, 0.0, 0.0], [0.1], [0.05, 0.05], [0.0, 0.01, 0.0, 0.02, 0.0, 0.03, 0.0, 0.0, 0.01, 0.0]]
    mm = [[6.5] * 3, [6.0], [6.5] * 2, [6.0] * 10]
    rg = [0.1, 0.5, 1.0, 1.5, 4.0, 10.0, 50.0, 69.9, 70.0, 100.0, 139.99, 140.0, 300.0, 1000.0]
    rows = _rows("main", "GSPRD")
    assert len(rows) == 4 * 3 * 14
    n = 0
    for ic in range(4):
        for im, mag in enumerate([5.0, 6.5, 7.5]):
            g1 = reff.gsprd_f_setup(1.0, len(rl[ic]), rl[ic], aa[ic], bb[ic], mm[ic], mag)
            g2 = reff.gsprd_q_f_setup(1.0, len(rl[ic]), rl[ic], aa[ic], bb[ic], mm[ic], mag, 1000.0, 3.7, 10.0)
            g3 = reff.gsprd_q_avg_f_setup(1.0, len(rl[ic]), rl[ic], aa[ic], bb[ic], mm[ic], mag, 893.0, 3.5, 2.5,
                                          0.01)
            for r in rg:
                _check_floats([g1(r), g2(r), g3(r)], rows[n][3:6], f"cfg {ic + 1} mag {mag} r {r}")
                n += 1
    rowsr = _rows("main", "GSPRDR")
    g = reff.gsprd_f_setup(2.0, 2, [2.0, 40.0], [-1.2, 0.1], [0.0, 0.0], [6.0, 6.0], 6.0)
    for r, row in zip(rg, rowsr):
        assert F(g(r)) == _f(row[1])
    avgs = [1.0e-3, 1.0e-2, 3.0e-2, 0.1, 0.5]
    rowsz = _rows("main", "ZBG")
    assert len(rowsz) == 5
    for k, avg in enumerate(avgs):
        g = reff.gsprd_q_avg_f_setup(1.0, 3, [1.0, 70.0, 140.0], [-1.3, 0.2, -0.5], [0.0] * 3, [6.5] * 3, 7.0,
                                     893.0, 3.7, 10.0, avg)
        assert F(ff_subs.zbrent(g, 1.0, 2000.0, 0.001)) == _f(rowsz[k][2]), avg
