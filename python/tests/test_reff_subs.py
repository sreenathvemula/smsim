"""Tests of the subprograms of smsim.reff against reff.for and reff_included_subprograms.for.

Reference: reference/data/reff_subs.txt, written by reference/harness/test_reff_subs.for (run
reference/harness/build_standalone.sh). Inputs repeat the grids of the Fortran driver.
"""

import numpy as np
import pytest

from smsim import reff
from smsim.fortran_io import Records
from smsim.reff import (compute_distances, deg2km_f, dist_3df, find_distance_and_azimuth, find_h,
                        find_subfault_distance, get_input_parameters, gsprd_f_setup,
                        gsprd_q_avg_f_setup, gsprd_q_f_setup, km2deg_f, locate_d, locate_nr,
                        q_f_setup, site_coords_in_degrees, yintrf, zbrent)
from smsim.util import trim_c, upstr
from _ref import REF

F = np.float32


def _tag(prefix):
    out = []
    for ln in (REF / "reff_subs.txt").read_text().split("\n"):
        if ln.startswith(prefix + " ") or ln == prefix:
            out.append(ln[len(prefix):].split())
    return out


def _f(tok):
    return F(float(tok))


def _same(got, tokens, ctx="", rtol=0.0):
    """Compare float32 results with the printed reference values (9 significant digits)."""
    ref = np.array([_f(t) for t in tokens], dtype=F)
    got = np.array([F(g) for g in got], dtype=F)
    if rtol == 0.0:
        np.testing.assert_array_equal(got, ref, err_msg=ctx)
    else:
        np.testing.assert_allclose(got, ref, rtol=rtol, atol=1e-30, err_msg=ctx)


# ----------------------------------------------------------------------------- locate


def test_locate_nr_and_locate_d():
    xa = np.array([1, 2, 4, 8, 16, 32], dtype=F)
    xd = xa[::-1].copy()
    xs = np.array([0.5, 1.5, 1.5, 2.5, 100.0, 200.0, 1.0e6], dtype=F)
    xg = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 8.0, 10.0, 16.0, 20.0, 31.9, 32.0, 40.0, 0.0]
    dg = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 8.0, 10.0, 16.0, 20.0, 31.9, 32.0, 40.0, 0.1]
    loca, locd, locs = _tag("LOCA"), _tag("LOCD"), _tag("LOCS")
    lda, ldd = _tag("LDA"), _tag("LDD")
    assert len(loca) == len(locd) == len(locs) == len(lda) == len(ldd) == 15
    for i, x in enumerate(xg):
        assert locate_nr(xa, F(x)) == int(loca[i][1])
        assert locate_nr(xd, F(x)) == int(locd[i][1])
        assert locate_nr(xs, F(x)) == int(locs[i][1])
        assert locate_d(xa.astype(float), dg[i]) == int(lda[i][1])
        assert locate_d(xd.astype(float), dg[i]) == int(ldd[i][1])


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


def test_zbrent_on_polynomials_and_rational_functions():
    brackets = [(1.0, 2.0), (0.0, 3.0), (1.0, 5.0), (0.5, 10.0), (0.0, 4.0), (-1.0, 1.0),
                (0.1, 100.0), (-3.0, 4.5)]
    tols = [0.1, 0.001, 1.0e-6, 1.0e-8]
    funcs = _funcs()
    for name_idx in range(9):
        rows = _tag(f"ZB{name_idx + 1}")
        assert len(rows) == 4
        for k, tol in enumerate(tols):
            if name_idx < 8:
                f, (x1, x2) = funcs[name_idx], brackets[name_idx]
            else:
                f, (x1, x2) = funcs[1], (3.0, 0.0)
            got = zbrent(f, x1, x2, tol)
            assert F(got) == _f(rows[k][1]), (name_idx + 1, tol, got, rows[k][1])


def test_zbrent_unbracketed_root_raises():
    with pytest.raises(RuntimeError, match="bracketed"):
        zbrent(lambda x: x * x + F(1.0), 0.0, 1.0, 0.001)


def test_zbrent_iteration_limit_raises():
    # sign(x) has its root at a jump, so bisection toward 0 never meets the tolerance 2*EPS*|b|
    # before the 100 iterations are used up
    with pytest.raises(RuntimeError, match="exceeding maximum"):
        zbrent(lambda x: F(np.sign(x)), -0.7, 1.0, 0.0)


# ----------------------------------------------------------------------------- find_h, dist_3df


def test_find_h_all_cases_and_nan():
    rxs, rzs = [-3.0, 2.0, 5.0, 10.0, 14.0], [-2.0, 1.0, 3.0, 6.0, 9.0]
    rows = _tag("FINDH")
    assert len(rows) == 25
    cases = set()
    k = 0
    for rx in rxs:
        for rz in rzs:
            h, ic = find_h(rx, rz, 1.0, 6.0, 2.0, 10.0)
            assert F(h) == _f(rows[k][2]) and ic == int(rows[k][3]), (rx, rz)
            cases.add(ic)
            k += 1
    assert cases == set(range(1, 10))
    ref = _tag("FINDHNAN")[0]
    h, ic = find_h(float("nan"), 1.0, 1.0, 6.0, 2.0, 10.0, -1.5, -3)
    assert (float(h), ic) == (float(_f(ref[0])), int(ref[1])) == (-1.5, -3)


def test_dist_3df_grid():
    rlat, rlon = [34.0, 0.0, -20.0, 60.0], [-118.0, 0.0, 150.0, 10.0]
    strikes, dips, hs = [0.0, 45.0, 120.0, 300.0], [90.0, 60.0, 30.0, 0.0], [0.0, 5.0]
    offs = [F(v) for v in (-0.3, 0.0, 0.1, 0.2, 0.5)]
    rows = _tag("D3DF")
    assert len(rows) == 4 * 4 * 4 * 2 * 25
    n = 0
    seen_jb, seen_cd, seen_c = set(), set(), set()
    for ir in range(4):
        for st in strikes:
            for dp in dips:
                for h in hs:
                    for oa in offs:
                        for ob in offs:
                            alat, alon = F(rlat[ir]) + oa, F(rlon[ir]) + ob
                            r = dist_3df(alat, alon, rlat[ir], rlon[ir], h, st, dp, 0.0, 9.0, 0.0,
                                         29.4, 3.0)
                            ref = rows[n]
                            ctx = f"row {n + 1} ref={ref}"
                            vals = [r.d_jb, r.az_jb, r.d_cd2f, r.az_cd2f, r.d_c, r.az_c, r.d_sta_n,
                                    r.d_sta_e]
                            ref_v = [_f(t) for t in ref[1:9]]
                            for idx in range(8):
                                assert F(vals[idx]) == ref_v[idx], (ctx, idx, vals[idx], ref_v[idx])
                            assert (r.icase_cd2f, r.icase_c, r.icase_jb) == tuple(int(t) for t in ref[9:12]), ctx
                            seen_jb.add(r.icase_jb)
                            seen_cd.add(r.icase_cd2f)
                            seen_c.add(r.icase_c)
                            n += 1
    assert seen_jb == set(range(1, 10)) and seen_cd == set(range(1, 10)) and seen_c == set(range(1, 10))


def test_dist_3df_stops_when_no_region_matches():
    with pytest.raises(ValueError):
        dist_3df(float("nan"), 0.0, 0.0, 0.0, 0.0, 0.0, 90.0, 0.0, 9.0, 0.0, 29.4, 3.0)


# ----------------------------------------------------------------------------- km2deg_f, deg2km_f


def test_km2deg_f_grid():
    vns, ves = [-50.0, 0.0, 12.5, 300.0], [-80.0, 0.0, 7.5, 250.0]
    lats, lons = [0.0, 0.5, 14.7, 34.0, 69.99, 70.0, 45.0], [-118.0, 0.0, 150.25]
    rows = _tag("K2D")
    assert len(rows) == 4 * 4 * 7 * 3
    n = 0
    for vn in vns:
        for ve in ves:
            for lat in lats:
                for lon in lons:
                    got = km2deg_f(vn, ve, lat, lon)
                    _same(got, rows[n], f"km2deg_f{(vn, ve, lat, lon)}")
                    n += 1


def test_km2deg_f_outside_table_raises():
    for lat in (-0.5, 70.5):
        with pytest.raises(ValueError):
            km2deg_f(1.0, 1.0, lat, 0.0)


def test_deg2km_f_grid():
    lats = [-60.5, -1.0, 0.0, 0.3, 34.0, 45.5, 70.0, 69.5]
    offs = [-2.0, 0.0, 0.7, 5.0]
    rows = _tag("D2K")
    assert len(rows) == 8 * 4 * 4
    n = 0
    for lat in lats:
        for oi in offs:
            for oj in offs:
                got = deg2km_f(F(lat) + F(oi), F(10.0) + F(oj), lat, 10.0)
                _same(got, rows[n], f"deg2km_f{(lat, oi, oj)}")
                n += 1


def test_deg2km_f_beyond_70_raises():
    with pytest.raises(ValueError):
        deg2km_f(0.0, 0.0, 70.5, 0.0)


def test_km2deg_and_deg2km_are_inverse_to_within_table_error():
    n, e = deg2km_f(35.0, 11.0, 34.0, 10.0)
    lat, lon = km2deg_f(n, e, 34.0, 10.0)
    assert float(lat) == pytest.approx(35.0, abs=1e-3) and float(lon) == pytest.approx(11.0, abs=1e-3)


# ----------------------------------------------------------------------------- yintrf


def test_yintrf():
    xa, ya = [1, 2, 4, 8], [10, 20, 15, 5]
    xd, yd = xa[::-1], ya[::-1]
    xg = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 9.0, 3.3, 7.77]
    rows = _tag("YINT")
    assert len(rows) == 11
    for i, x in enumerate(xg):
        assert F(yintrf(x, xa, ya)) == _f(rows[i][1]), x
        assert F(yintrf(x, xd, yd)) == _f(rows[i][2]), x


# ----------------------------------------------------------------------------- q_f, gsprd


def test_q_f():
    cfg = [(1.0, 1000.0, 0.0, 1.4242, 1.4242, 1.0, 893.0, 0.32, 3.7),
           (1.0, 600.0, 0.4, 2.0, 6.0, 3.0, 200.0, 0.8, 3.5),
           (1.0, 1000.0, 0.0, 3.0, 3.0, 3.0, 500.0, 0.5, 3.7),
           (0.5, 200.0, 0.2, 1.0, 2.0, 10.0, 800.0, 0.9, 3.7)]
    fs = [0.0, 0.1, 0.5, 1.0, 1.4242, 2.0, 3.0, 5.5, 6.0, 10.0, 100.0]
    rows = _tag("QF")
    assert len(rows) == 44
    n = 0
    for k, c in enumerate(cfg, 1):
        q = q_f_setup(*c)
        for f in fs:
            assert int(rows[n][0]) == k
            assert F(q(f)) == _f(rows[n][2]), (k, f)
            n += 1


def _gsprd_configs():
    rl = [[1.0, 70.0, 140.0], [1.0], [1.0, 50.0], [1.0, 5.0, 12.0, 30.0, 60.0, 90.0, 140.0, 200.0, 400.0, 800.0]]
    aa = [[-1.3, 0.2, -0.5], [-1.0], [-1.1, -0.5], [-1.0, -0.8, -0.5, 0.1, 0.3, -0.2, -1.0, -1.4, -0.3, 0.0]]
    bb = [[0.0, 0.0, 0.0], [0.1], [0.05, 0.05], [0.0, 0.01, 0.0, 0.02, 0.0, 0.03, 0.0, 0.0, 0.01, 0.0]]
    mm = [[6.5] * 3, [6.0], [6.5] * 2, [6.0] * 10]
    return rl, aa, bb, mm


def test_gsprd_f_gsprd_q_f_gsprd_q_avg_f():
    rl, aa, bb, mm = _gsprd_configs()
    rg = [0.1, 0.5, 1.0, 1.5, 4.0, 10.0, 50.0, 69.9, 70.0, 100.0, 139.99, 140.0, 300.0, 1000.0]
    mags = [5.0, 6.5, 7.5]
    rows = _tag("GSPRD")
    assert len(rows) == 4 * 3 * 14
    n = 0
    for ic in range(4):
        for im, mag in enumerate(mags):
            g1f = gsprd_f_setup(1.0, len(rl[ic]), rl[ic], aa[ic], bb[ic], mm[ic], mag)
            g2f = gsprd_q_f_setup(1.0, len(rl[ic]), rl[ic], aa[ic], bb[ic], mm[ic], mag, 1000.0, 3.7, 10.0)
            g3f = gsprd_q_avg_f_setup(1.0, len(rl[ic]), rl[ic], aa[ic], bb[ic], mm[ic], mag, 893.0,
                                      3.5, 2.5, 0.01)
            for r in rg:
                row = rows[n]
                assert (int(row[0]), int(row[1])) == (ic + 1, im + 1)
                got = [g1f(r), g2f(r), g3f(r)]
                ref = [_f(t) for t in row[3:6]]
                np.testing.assert_array_equal(np.array(got, dtype=F), np.array(ref, dtype=F),
                                              err_msg=f"cfg {ic + 1} mag {mag} r {r}")
                n += 1
            for g in (g1f, g2f, g3f):
                g.deallocate()


def test_gsprd_f_reference_distance_not_one():
    rg = [0.1, 0.5, 1.0, 1.5, 4.0, 10.0, 50.0, 69.9, 70.0, 100.0, 139.99, 140.0, 300.0, 1000.0]
    rows = _tag("GSPRDR")
    g = gsprd_f_setup(2.0, 2, [2.0, 40.0], [-1.2, 0.1], [0.0, 0.0], [6.0, 6.0], 6.0)
    for r, row in zip(rg, rows):
        assert F(g(r)) == _f(row[1])


def test_gsprd_setup_accepts_more_than_ten_segments():
    """Fortran dimensions geff for 10 segments. Eleven segments of slope -1 give gsprd = r_ref/r exactly."""
    g = gsprd_f_setup(1.0, 11, [float(i) for i in range(1, 12)], [-1.0] * 11, [0.0] * 11, [6.0] * 11, 6.0)
    for r in (0.5, 1.0, 5.5, 10.5, 30.0):
        assert F(g(r)) == pytest.approx(1.0 / r, rel=1e-6)


def test_zbrent_on_gsprd_q_avg_f():
    avgs = [1.0e-3, 1.0e-2, 3.0e-2, 0.1, 0.5]
    rows = _tag("ZBG")
    assert len(rows) == 5
    for k, avg in enumerate(avgs):
        g = gsprd_q_avg_f_setup(1.0, 3, [1.0, 70.0, 140.0], [-1.3, 0.2, -0.5], [0.0] * 3, [6.5] * 3, 7.0,
                                893.0, 3.7, 10.0, avg)
        root = zbrent(g, 1.0, 2000.0, 0.001)
        assert F(root) == _f(rows[k][2]), (avg, root, rows[k])


# ----------------------------------------------------------------------------- reff.for subroutines


def test_find_distance_and_azimuth():
    fl, fo = [0.0, 34.0, -10.0], [0.0, -118.0, 170.0]
    sx = [F(v) for v in (0.5, -0.5, 3.0, -3.0, 0.0, 0.0, 10.0, 0.25)]
    sy = [F(v) for v in (0.5, 0.5, -3.0, -3.0, 0.7, -0.7, 0.0, -9.0)]
    rows, rows0 = _tag("FDA"), _tag("FDA0")
    assert len(rows) == 3 * 3 * 8 and len(rows0) == 3
    n = 0
    for kf in (1, 2, 3):
        for i in range(3):
            for j in range(8):
                if kf == 1:
                    sla, slo = F(fl[i]) + sx[j], F(fo[i]) + sy[j]
                elif kf == 2:
                    sla, slo = F(20.0) * abs(sx[j]) + F(1.0), F(45.0) * F(j + 1)
                else:
                    sla, slo = F(20.0) * sx[j], F(20.0) * sy[j]
                epi, azi = find_distance_and_azimuth(fl[i], fo[i], sla, slo, kf)
                assert int(rows[n][0]) == kf
                assert F(epi) == _f(rows[n][1]), (kf, i, j, epi, rows[n])
                assert F(azi) == _f(rows[n][2]), (kf, i, j, azi, rows[n])
                n += 1
        epi, azi = find_distance_and_azimuth(fl[0], fo[0], fl[0], fo[0], kf)
        assert (float(epi), float(azi)) == (float(_f(rows0[kf - 1][1])), float(_f(rows0[kf - 1][2])))


def test_find_subfault_distance():
    rs, hs, sts = [5.0, 30.0], [0.0, 3.0], [0.0, 30.0]
    f2s, dips, dls = [0.0, 45.0, 90.0], [90.0, 45.0, 20.0], [1.5, 2.0]
    ii, jj = [1, 2, 5], [1, 3, 4]
    rows = _tag("FSD")
    assert len(rows) == 2 * 2 * 2 * 3 * 3 * 2 * 3
    n = 0
    for r in rs:
        for h in hs:
            for st in sts:
                for f2 in f2s:
                    for dp in dips:
                        for dl in dls:
                            for i, j in zip(ii, jj):
                                d = find_subfault_distance(r, h, st, f2, dp, dl, dl, i, j)
                                assert F(d) == _f(rows[n][0]), n
                                n += 1


def test_site_coords_in_degrees():
    sx = [0.3, -0.3, 10.0, 0.0, 100.0, 20.0]
    sy = [0.4, 0.4, 45.0, 90.0, 200.0, -30.0]
    rows = _tag("SCD")
    assert len(rows) == 3 * 3 * 6
    n = 0
    for kf in (1, 2, 3):
        for i in (1, 2, 3):
            flat, flon = F(5.0) + F(20.0) * F(i), F(-100.0) + F(40.0) * F(i)
            for j in range(6):
                if kf == 1:
                    sla, slo = flat + F(sx[j]), flon + F(sy[j])
                elif kf == 2:
                    sla, slo = abs(F(sx[j])) * F(10.0), abs(F(sy[j])) * F(3.0)
                else:
                    sla, slo = F(sx[j]), F(sy[j])
                got = site_coords_in_degrees(flat, flon, sla, slo, kf)
                _same(got, rows[n][1:], f"scd {kf} {i} {j}")
                n += 1


# ----------------------------------------------------------------------------- getInputParameters


def _gip_blocks():
    blocks, cur = [], None
    for ln in (REF / "reff_subs.txt").read_text().split("\n"):
        if ln.startswith("GIP "):
            cur = {"name": ln.split()[1], "S": [], "L": []}
            blocks.append(cur)
        elif cur is not None and ln.startswith("GIP"):
            tag = ln.split()[0]
            if tag in ("GIPS", "GIPL"):
                cur[tag[-1]].append(ln.split()[1:])
            else:
                cur[tag] = ln.split(None, 1)[1] if tag == "GIPF" else ln.split()[1:]
    return blocks


def test_get_input_parameters_all_cases():
    blocks = _gip_blocks()
    names = [ln.split()[0] for ln in (REF / "reff_cases.list").read_text().split("\n") if ln.endswith(" ok")]
    assert [b["name"] for b in blocks] == names and len(names) >= 34
    for b in blocks:
        p = get_input_parameters(Records.from_file(REF / "reff_runs" / f"c_{b['name']}.ctl"), echo=False)
        ctx = b["name"]
        _same([p.FaultStrike, p.FaultDip, p.h, p.FaultLat, p.FaultLon], b["GIP1"], ctx)
        _same([p.FaultLength, p.FaultWidth, p.dl, p.dw, p.stress_ref, p.amag, p.stress], b["GIP3"], ctx)
        _same([p.fr1, p.qr1, p.s1, p.ft1, p.ft2, p.fr2, p.qr2, p.s2, p.c_q, p.fq, p.r_ref], b["GIP4"], ctx)
        g2 = b["GIP2"]
        assert [int(p.move_site), p.isitecoordflag, p.numberOfSites, p.nl, p.nw, p.nsubs,
                int(p.specify_length), int(p.specify_width), p.nsprd_segs] == [int(t) for t in g2[:9]], ctx
        assert g2[9] == "|" + p.fault_type.rstrip(), (ctx, g2[9], p.fault_type)
        assert len(b["S"]) == p.nsprd_segs
        for i, row in enumerate(b["S"]):
            _same([p.rlow[i], p.a_s[i], p.b_s[i], p.m_s[i]], row, ctx)
        assert len(b["L"]) == p.numberOfSites
        for i, row in enumerate(b["L"]):
            _same(p.siteLocation[i], row, ctx)
        assert b["GIPF"][1:41] == (p.f_stem.ljust(40))[:40], ctx


def test_get_input_parameters_stops():
    with pytest.raises(ValueError, match="version"):
        get_input_parameters(Records.from_file(REF / "reff_runs" / "c_bad_version.ctl"), echo=False)
    with pytest.raises(ValueError, match="strike"):
        get_input_parameters(Records.from_file(REF / "reff_runs" / "c_bad_move_strike.ctl"), echo=False)


# ----------------------------------------------------------------------------- text routines of the reff copy


def test_reff_copies_of_trim_c_upstr_and_skipcmnt_match_python():
    cases = [ln[4:].ljust(60) for ln in (REF / "standalone_str_cases.txt").read_text().split("\n")[:-1]]
    trim, ups = _tag_raw("RTRIM"), _tag_raw("RUPSTR")
    assert len(trim) == len(cases) == len(ups)
    for s, tr, up in zip(cases, trim, ups):
        t, nc = trim_c(s)
        assert int(tr.split("|")[0]) == nc and tr.split("|", 1)[1][:60] == t, repr(s)
        assert up.split("|", 1)[1][:60] == upstr(s), repr(s)
    out = _tag_raw("RSK")
    pos = 0
    for k in range(1, 6):
        rec = Records.from_file(REF / f"standalone_sk{k}.txt")
        while True:
            comments = rec.skipcmnt()
            assert out[pos].startswith(f"N{k:2d}") and int(out[pos].split()[-1]) == len(comments)
            pos += 1
            for j, c in enumerate(comments, 1):
                assert out[pos].startswith(f"C{k:2d}{j:3d} |")
                assert out[pos].split("|", 1)[1][:80] == c.ljust(80)
                pos += 1
            if rec.eof():
                break
            nxt = rec.read_a(100)
            assert out[pos].startswith(f"L{k:2d} |") and out[pos].split("|", 1)[1][:50] == nxt.ljust(50)[:50]
            pos += 1
            if rec.eof():
                assert int(out[pos].split()[-1]) == 0
                pos += 1
                break
    assert pos == len(out)


def _tag_raw(prefix):
    return [ln[len(prefix):].lstrip(" ") for ln in (REF / "reff_subs.txt").read_text().split(chr(10))
            if ln.startswith(prefix)]
