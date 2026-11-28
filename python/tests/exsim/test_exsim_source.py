"""Tests of exsim.source (sourceSpectra, the spectral constant) and of the pieces it calls, against exsim_dmb.for.

Reference: reference/data/exsim/source/<label>_source.txt, written by reference/harness/exsim/test_exsim_source.for
(run_exsim_source.sh) for params variants that switch each diminution, filter, Q, spreading and amplification branch.
The driver reads the params file with the original getInputParameters and getAmps, sets the COMMON values as the main
program does and calls sourceSpectra on a grid of frequencies, distances, corner frequencies and scaling values.
"""

import numpy as np
import pytest

from _exref import REF
from exsim import path, site, source
from exsim.params import read_params

F = np.float32
VARIANTS = REF / "variants"
LABELS = sorted(p.name[:-len("_source.txt")] for p in (REF / "source").glob("*_source.txt"))


def f(tok):
    return F(float(tok))


def ulps(a, b):
    a, b = np.atleast_1d(np.asarray(a, dtype=F)), np.atleast_1d(np.asarray(b, dtype=F))

    def key(x):
        i = x.view(np.int32).astype(np.int64)
        return np.where(i < 0, -(2**31) - i, i)
    return np.abs(key(a) - key(b))


def load(label):
    rows = {"CONST": [], "GA": [], "SS": [], "AMPS": []}
    for ln in (REF / "source" / f"{label}_source.txt").read_text().split("\n"):
        t = ln.split()
        if t:
            rows[t[0]].append(t[1:])
    return rows


def test_all_variants_present():
    assert len(LABELS) == 16
    assert {"base", "kappa_zero_fmax", "kappa_and_fmax", "kappa_dkappa", "no_diminution", "lowcut_none", "lowcut_4",
            "q_two_corners", "q_equal_transition", "amps_site3", "amps_crustal_one", "gsprd_one_seg",
            "gsprd_mag_dep", "amps_name_30_chars"} <= set(LABELS)


@pytest.mark.parametrize("label", LABELS)
def test_const_and_gsprd(label):
    p = read_params(VARIANTS / f"{label}.params", base_dir=VARIANTS)
    r = load(label)
    assert source.source_const(p) == f(r["CONST"][0][0])
    g = path.gsprd_f_params(p)
    for idx, dist, ga in r["GA"]:
        assert F(g(f(dist))) == f(ga), (label, dist)


@pytest.mark.parametrize("label", LABELS)
def test_source_spectra(label):
    p = read_params(VARIANTS / f"{label}.params", base_dir=VARIANTS)
    gsprd = path.gsprd_f_params(p)
    const = source.source_const(p)
    r = load(label)
    ss = r["SS"]
    assert len(ss) == 4 * 2 * 2 * 71
    by_case = {}
    for id_, ik, i0, ff, dist, sf, am0, f0, c4, fc4, v in ss:
        by_case.setdefault((id_, ik, i0), []).append([f(t) for t in (ff, dist, sf, am0, f0, c4, fc4, v)])
    worst = 0
    for case, vals in by_case.items():
        a = np.array(vals, dtype=F)
        fs, dist, sf, am0, f0, c4, fc4, ref = (a[:, k] for k in range(8))
        got = source.source_spectra(fs, dist[0], const, sf[0], am0[0], f0[0], p, gsprd, c4[0], fc4[0])
        assert got.shape == ref.shape and got.dtype == F
        nan_got, nan_ref = np.isnan(got), np.isnan(ref)
        np.testing.assert_array_equal(nan_got, nan_ref, err_msg=f"{label} {case}")
        np.testing.assert_array_equal(np.isinf(got), np.isinf(ref), err_msg=f"{label} {case}")
        ok = ~nan_got & ~np.isinf(got)
        np.testing.assert_array_equal(got[ok], ref[ok], err_msg=f"{label} {case}")
        worst = max(worst, float(np.max(np.abs(got[ok] - ref[ok]) / np.maximum(np.abs(ref[ok]), 1e-38))))
        # scalar and array calls agree
        k = 7
        assert source.source_spectra(fs[k], dist[0], const, sf[0], am0[0], f0[0], p, gsprd, c4[0], fc4[0]) == got[k] \
            or np.isnan(got[k])
    assert worst == 0.0  # measured largest relative difference: 0


@pytest.mark.parametrize("label", LABELS)
def test_amplification_q_and_filter_pieces(label):
    p = read_params(VARIANTS / f"{label}.params", base_dir=VARIANTS)
    for ff, a1, a2, q, b in load(label)["AMPS"]:
        ff = f(ff)
        assert site.amplf(ff, p.freq_crustal_amps, p.amp_crustal_amps, p.n_crustal_amps) == f(a1)
        assert site.amplf(ff, p.freq_site_amps, p.amp_site_amps, p.n_site_amps) == f(a2)
        assert ulps(path.q_func_params(ff, p), f(q))[0] == 0
        assert source.buttrlcf(ff, p.flocut, int(p.nslope / 2)) == f(b)


def test_defaults_come_from_params():
    """c4taper and fc4taper default to the COMMON values stored in the Params."""
    p = read_params(VARIANTS / "base.params", base_dir=VARIANTS)
    gsprd = path.gsprd_f_params(p)
    const = source.source_const(p)
    fs = np.array([0.0, 0.5, 2.0, 9.0], dtype=F)
    a = source.source_spectra(fs, 30.0, const, 0.37, 1e24, 1.0, p, gsprd, 12.0, 0.15)
    p.c4taper, p.fc4taper = F(12.0), F(0.15)
    b = source.source_spectra(fs, 30.0, const, 0.37, 1e24, 1.0, p, gsprd)
    np.testing.assert_array_equal(a, b)
    assert a[0] == 0.0  # no energy at f = 0
