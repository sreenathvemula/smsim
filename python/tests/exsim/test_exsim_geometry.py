"""Tests of exsim.geometry, exsim.path, exsim.site, exsim.spectrum and exsim.pulse against exsim_dmb.for.

Reference: reference/data/exsim/geom_<name>.txt, written by reference/harness/exsim/test_exsim_geom.for (build_exsim.sh,
then run build/test_exsim_geom.exe in reference/harness/exsim). Random routines: the drawn values, the generator state
(iseed) and the next three ran1 draws, for several seeds and subfault grids.
"""

import numpy as np
import pytest

from _exref import REF
from exsim import _f32 as exsim_f32, geometry, path, pulse, site, spectrum, timeseries
from exsim.params import create_random_weight
from smsim.fortran_io import FortranValueError
from smsim.rng import Rng

F = np.float32


def rows(name, tag):
    out = []
    for ln in (REF / f"geom_{name}.txt").read_text().split("\n"):
        p = ln.split()
        if p and p[0] == tag:
            out.append(p[1:])
    return out


def f(tok):
    return F(float(tok))


def ulps(a, b):
    a, b = np.atleast_1d(np.asarray(a, dtype=F)), np.atleast_1d(np.asarray(b, dtype=F))

    def key(x):
        i = x.view(np.int32).astype(np.int64)
        return np.where(i < 0, -(2**31) - i, i)
    return np.abs(key(a) - key(b))


def same(got, want, maxulp=0, ctx=""):
    d = ulps(got, want)
    assert d.max() <= maxulp, (ctx, d.max(), got, want)


# ----------------------------------------------------------------------------- depth, moment


def test_find_subfault_depth():
    r = rows("depth", "DEPTH")
    assert len(r) == 4 * 5 * 3 * 12
    worst = 0
    for j, dw, dip, h, v in r:
        got = geometry.find_subfault_depth(int(j), f(dw), f(dip), f(h))
        worst = max(worst, int(ulps(got, f(v))[0]))
    assert worst == 0  # measured largest difference: 0 ulp
    js = np.arange(1, 13)
    arr = geometry.find_subfault_depth(js, 1.6, 50.0, 2.0)
    assert arr.dtype == F and arr.shape == (12,)
    assert all(arr[k] == geometry.find_subfault_depth(k + 1, 1.6, 50.0, 2.0) for k in range(12))


def test_find_subfault_moment():
    r = rows("moment", "MOM")
    wl = rows("moment", "W")
    k = 0
    for nl, nw, amag, tot in r:
        nl, nw = int(nl), int(nw)
        sw = np.array([[0.2 + 0.1 * ((7 * ((i + 1) + nl * j)) % 11) for j in range(nw)] for i in range(nl)], dtype=F)
        got = geometry.find_subfault_moment(sw, f(tot))
        ref = np.array([[float(t) for t in wl[k + i][1:]] for i in range(nl)], dtype=F)
        np.testing.assert_array_equal(got, ref)
        k += nl
    assert k == len(wl)
    assert len(r) == 15


# ----------------------------------------------------------------------------- random routines


def test_locate_hypocentre_randomly_values_and_state():
    draws = rows("hypo", "HYPO")
    states = rows("hypo", "HSTATE")
    assert len(draws) == 6 * 6 * 40 and len(states) == 36
    n = 0
    for st in states:
        seed, nl, nw, idum = (int(v) for v in st[:4])
        rng = Rng(-seed)
        for k in range(40):
            row = draws[n]
            assert (int(row[0]), int(row[1]), int(row[2]), int(row[3])) == (seed, nl, nw, k + 1)
            assert geometry.locate_hypocentre_randomly(rng, nl, nw) == (int(row[4]), int(row[5])), (seed, nl, nw, k)
            n += 1
        assert [rng.ran1() for _ in range(3)] == [f(t) for t in st[4:7]]
        assert rng.idum == idum  # the driver writes iseed after the three draws
    # the clamps keep i0 in 1..nl: a grid with nl = 1 always gives (1, 1)
    r = Rng(-5)
    assert all(geometry.locate_hypocentre_randomly(r, 1, 1) == (1, 1) for _ in range(20))


def test_create_random_weight_values_and_state():
    head = rows("weight", "WGT")
    wl = rows("weight", "W")
    states = rows("weight", "WSTATE")
    assert len(head) == len(states) == 20
    k = 0
    for h, st in zip(head, states):
        seed, nl, nw = (int(v) for v in h)
        rng = Rng(-seed)
        got = create_random_weight(rng, nl, nw)
        ref = np.array([[float(t) for t in wl[k + i][1:]] for i in range(nl)], dtype=F)
        np.testing.assert_array_equal(got, ref)
        k += nl
        assert [rng.ran1() for _ in range(3)] == [f(t) for t in st[4:7]]
        assert rng.idum == int(st[3])  # the driver writes iseed after the three draws
    assert geometry.create_random_weight is create_random_weight


def test_create_random_weight_zero_draw_becomes_0_001():
    """A ran1 value of 0 cannot occur (the generator is in (0, 1)), so Fortran cannot reach this branch."""
    class Zero:
        def ran1(self):
            return F(0.0)
    np.testing.assert_array_equal(create_random_weight(Zero(), 2, 2), np.full((2, 2), F(0.001)))


def test_ggnqf_values_and_state():
    gg = rows("ggnqf", "GG")
    st = rows("ggnqf", "GSTATE")
    assert len(gg) == 100 and len(st) == 4
    n = 0
    for s in st:
        seed = int(s[0])
        rng = Rng(-seed)
        for k in range(25):
            assert geometry.ggnqf(rng) == f(gg[n][2]), (seed, k)
            n += 1
        assert [rng.ran1(), rng.ran1()] == [f(s[2]), f(s[3])]
        assert rng.idum == int(s[1])  # the driver writes iseed after the two draws


# ----------------------------------------------------------------------------- pulsing subfaults


def test_number_of_pulsing_subs_and_effective_count():
    r = rows("pulse", "PULSE")
    assert len(r) == 7848
    seen = set()
    for nl, nw, i0, j0, neff, i, j, n in (tuple(int(v) for v in x) for x in r):
        assert geometry.number_of_pulsing_subs(i0, j0, i, j, nl, nw, neff) == n, (nl, nw, i0, j0, neff, i, j)
        seen.add(n)
    assert 0 in seen and len(seen) > 8
    ne = rows("neff", "NEFF")
    assert len(ne) == 42
    for nl, pct, v in ne:
        assert geometry.no_of_effective_subfaults(int(nl), f(pct)) == int(v), (nl, pct)


# ----------------------------------------------------------------------------- path


def test_dur_path_cmp():
    r = rows("dur", "DUR")
    assert len(r) == 240
    rps = [[0, 10, 70, 130], [0, 50], [0, 10, 30, 50, 70, 130], [0]]
    pds = [[0, 0, 9.6, 7.8], [0, 0], [0, 1, 3, 5.5, 9.6, 7.8], [2]]
    dsl = [0.04, 0.05, 0.04, 0.1]
    for k, nh, d, v in r:
        k = int(k) - 1
        got = path.dur_path_cmp(f(d), np.array(rps[k], dtype=F), np.array(pds[k], dtype=F), dsl[k], int(nh))
        assert got == f(v), (k, d, got, v)
    ds = np.array([f(x[2]) for x in r[:60]], dtype=F)
    arr = path.dur_path_cmp(ds, rps[0], pds[0], 0.04)
    np.testing.assert_array_equal(arr, np.array([f(x[3]) for x in r[:60]], dtype=F))


def test_q_func():
    par = {}
    for k, *v in rows("qfunc", "QPAR"):
        par[int(k)] = [f(t) for t in v]
    r = rows("qfunc", "Q")
    assert len(r) == 4 * 61
    worst = 0
    for k, ff, q in r:
        fr1, qr1, s1q, ft1, ft2, fr2, qr2, s2q, qt1, stq = par[int(k)][0:10]
        got = path.q_func(f(ff), qr1, fr1, s1q, qt1, ft1, stq, ft2, qr2, fr2, s2q)
        worst = max(worst, int(ulps(got, f(q))[0]))
        if float(ff) == 0.0:
            assert got == F(9999.0)
    assert worst == 0  # measured largest difference: 0 ulp
    # array input
    fr1, qr1, s1q, ft1, ft2, fr2, qr2, s2q, qt1, stq = par[2]
    fs = np.array([f(x[1]) for x in r if x[0] == "2"], dtype=F)
    arr = path.q_func(fs, qr1, fr1, s1q, qt1, ft1, stq, ft2, qr2, fr2, s2q)
    assert arr.dtype == F and arr.shape == fs.shape


def test_amplf():
    af = [[0.5, 1.0, 2.0, 5.0, 10.0], [1.0], [0.5, 2.0, 20.0]]
    am = [[1.0, 1.13, 1.22, 1.36, 1.41], [1.0], [1.0, 1.5, 0.8]]
    r = rows("amplf", "AMP")
    assert len(r) == 3 * 81
    for k, fq, a in r:
        k = int(k) - 1
        assert site.amplf(f(fq), np.array(af[k], dtype=F), np.array(am[k], dtype=F), len(af[k])) == f(a), (k, fq)
    for k, fq, a in rows("amplf", "AMPNODE"):
        k = int(k) - 1
        assert site.amplf(f(fq), np.array(af[k], dtype=F), np.array(am[k], dtype=F)) == f(a), (k, fq)
    # array input equals the scalar results
    fs = np.array([f(x[1]) for x in r if x[0] == "3"], dtype=F)
    arr = site.amplf(fs, np.array(af[2], dtype=F), np.array(am[2], dtype=F))
    np.testing.assert_array_equal(arr, np.array([f(x[2]) for x in r if x[0] == "3"], dtype=F))


def test_amplf_table_not_ascending():
    """Fortran visits the table in order. A descending table gives the value of its first interval that holds f."""
    af, am = np.array([1.0, 5.0, 3.0, 10.0], dtype=F), np.array([1.0, 2.0, 4.0, 8.0], dtype=F)
    assert site.amplf(F(2.0), af, am) == F(1.25)  # first interval (1, 5)
    assert site.amplf(F(0.5), af, am) == F(1.0) and site.amplf(F(10.0), af, am) == F(8.0)


# ----------------------------------------------------------------------------- spectrum sampling


def test_sample():
    r = rows("sample", "SAMPLE")
    fa = rows("sample", "FA")
    assert len(r) == 3 and len(fa) == 300
    for ic, (npts, df, nfreq) in enumerate(r):
        npts, df, nfreq = int(npts), f(df), int(nfreq)
        x = np.array([F(1.0) + exsim_f32.sin(F(0.3) * F(i)) + F(0.01) * F(i % 7) for i in range(1, npts + 1)], dtype=F)
        if ic == 2:
            x[100:139] = 0.0  # i = 101 ... 139
        chunk = fa[ic * 100:(ic + 1) * 100]
        freq = np.array([f(c[1]) for c in chunk], dtype=F)
        got = spectrum.sample(x, npts, df, nfreq, freq)
        ref = np.array([f(c[2]) for c in chunk], dtype=F)
        # x is built with the C-runtime sinf, as the Fortran driver builds it
        np.testing.assert_array_equal(got, ref)
        assert (got == F(-9.999)).sum() == (ref == F(-9.999)).sum() >= 1


def test_sample_exact_on_given_spectrum():
    """sample on a spectrum of small integers: no rounding, so the result is the exact root of the mean square."""
    x = np.arange(1, 41, dtype=F)
    df = F(0.5)
    freq = np.array([0.0, 0.5, 1.4, 1.5, 3.0, 10.0], dtype=F)
    got = spectrum.sample(x, 40, df, 6, freq)
    assert list(got[:3]) == [F(-9.999)] * 3  # itarg = 1, 2, 3 are below 4
    for k, itarg in ((3, 4), (4, 7), (5, 21)):
        idx = np.arange(itarg - 2, itarg + 3)
        want = F(np.sqrt(F(0.2) * np.sum(x[idx - 1].astype(np.float64) ** 2)))
        assert abs(float(got[k]) - float(want)) <= 3e-6 * float(want)
    with pytest.raises(IndexError):
        spectrum.sample(x, 40, df, 1, np.array([20.0], dtype=F))  # bin 41 + 2 is beyond the array


# ----------------------------------------------------------------------------- coordinates and distances (reff versions)


def test_site_coords_and_distance_azimuth():
    s_rows = rows("coords", "SITE")
    d_rows = rows("coords", "DAZ")
    assert len(s_rows) == len(d_rows) == 4 * 3 * 8
    for sr, dr in zip(s_rows, d_rows):
        ifl, isf = int(sr[0]), int(sr[1])
        flat, flon, sa, sb = (f(t) for t in sr[2:6])
        lat, lon = geometry.site_coords_in_degrees(flat, flon, sa, sb, isf)
        np.testing.assert_array_equal([lat, lon], [f(sr[6]), f(sr[7])])
        epi, azi = geometry.find_distance_and_azimuth(flat, flon, sa, sb, isf)
        np.testing.assert_array_equal([epi, azi], [f(dr[6]), f(dr[7])])


def test_subfault_distance_scalar_and_grid():
    r = rows("subdist", "SD")
    assert len(r) == 4 * 2 * 3 * 4 * 3 * 4 * 3
    for row in r:
        i, j = int(row[0]), int(row[1])
        R, h, st, fi, dip, dl, dw, d = (f(t) for t in row[2:10])
        got = geometry.find_subfault_distance(R, h, st, fi, dip, dl, dw, i, j)
        same(got, d, 0, row)
    # the grid function equals the scalar one element by element
    grid = geometry.subfault_distances(18.0, 2.0, 30.0, 45.0, 50.0, 1.51, 1.6, 23, 9)
    assert grid.shape == (23, 9) and grid.dtype == F
    for i in (1, 5, 23):
        for j in (1, 4, 9):
            assert grid[i - 1, j - 1] == geometry.find_subfault_distance(18.0, 2.0, 30.0, 45.0, 50.0, 1.51, 1.6, i, j)


# ----------------------------------------------------------------------------- padding, makeItComplex, MavroPapa


def test_padding_and_make_it_complex():
    pr = rows("padding", "PAD")
    sr = rows("padding", "PADSUM")
    assert len(pr) == len(sr) == 8
    for (n_in, n_out, xin, xout), (_, _, tot) in zip(pr, sr):
        n_in, n_out = int(n_in), int(n_out)
        x = np.array([1.0 + 0.001 * ((i + 1) % 13) for i in range(70000)], dtype=F)
        out, n = timeseries.padding(x[:n_in], n_in)
        assert n == n_out and len(out) >= n_out
        assert out[n_in - 1] == f(xin) or n_in == n_out
        assert out[n_out - 1] == f(xout) if n_in == n_out else out[n_out - 1] == 0.0
        assert out[n_in:n_out].sum() == 0.0
    cx = rows("padding", "CX")[0]
    x = np.array([0.25 * i - 2.0 for i in range(1, 21)], dtype=F)
    c = timeseries.makeitcomplex(x, 20)
    assert c.dtype == np.complex64
    np.testing.assert_array_equal(c.real, np.array([f(cx[2 * k]) for k in range(20)], dtype=F))
    np.testing.assert_array_equal(c.imag, np.zeros(20, dtype=F))
    # no size limit (Fortran stops above 70000 values)
    out, n = timeseries.padding(np.ones(70001, dtype=F), 70001)
    assert n == 131072 and len(out) == 131072 and out[:70001].sum() == 70001 and out[70001:].sum() == 0.0
    out, n = timeseries.padding(np.ones(3, dtype=F), 3)
    assert n == 4


def test_mavropapa_beyond_the_fortran_array_size():
    """131072 samples (Fortran dimension 70000): with a zero pulse peak the amplitude |A| - 0 and the phase of the
    spectrum are kept, so the result is the input series (up to the float32 round trip of the FFT)."""
    n = 2 ** 17
    rng = np.random.default_rng(3)
    tw = rng.standard_normal(n).astype(F)
    got, n_out = pulse.mavropapa(tw, n, 1.0, 90.0, 4.0, 7.0, 0.0, 0.01)
    assert n_out == n and len(got) == n
    assert np.abs(got - tw).max() <= 1e-4 * np.abs(tw).max()
    # a non power of 2 length above 70000 is padded with zeros to the next power of 2
    got2, n2 = pulse.mavropapa(tw[:100000], 100000, 1.0, 90.0, 4.0, 7.0, 0.0, 0.01)
    assert n2 == 131072 and np.abs(got2[:100000] - tw[:100000]).max() <= 1e-4 * np.abs(tw).max()


def test_mavropapa():
    mp = rows("mavro", "MP")
    out = rows("mavro", "OUT")
    assert len(mp) == len(out) == 5
    for (k, np_in, n_out, gama, nu, t0, amag, peak, dt), o in zip(mp, out):
        np_in, n_out = int(np_in), int(n_out)
        dtv = f(dt)
        tw = np.zeros(np_in, dtype=F)
        for i in range(1, np_in + 1):
            t = F(i - 1) * dtv
            tw[i - 1] = (F(50.0) * F(np.sin(F(2.0) * F(3.14159) * F(1.7) * t)) * F(np.exp(F(-0.15) * t))
                         + F(20.0) * F(np.cos(F(2.0) * F(3.14159) * F(0.45) * t + F(1.0)))
                         + F(5.0) * F(np.sin(F(0.9) * F((i * i) % 97))))
        got, n = pulse.mavropapa(tw, np_in, f(gama), f(nu), f(t0), f(amag), f(peak), dtv)
        assert n == n_out == int(o[1]) and len(got) == n
        ref = np.array([f(t) for t in o[2:]], dtype=F)
        # the input series is built from numpy sin and exp, so it can differ from the Fortran one in the last digit;
        # the FFT, phase and amplitude steps then give differences of order 4e-7 of the peak (measured)
        scale = float(np.abs(ref).max())
        err = float(np.abs(got - ref).max())
        assert err <= 2e-6 * scale, (k, err, scale)
    # the input is not changed
    tw = np.arange(1024, dtype=F)
    keep = tw.copy()
    pulse.mavropapa(tw, 1024, 1.0, 90.0, 4.0, 7.0, 10.0, 0.01)
    np.testing.assert_array_equal(tw, keep)
