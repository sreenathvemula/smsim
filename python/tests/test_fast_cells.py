"""smsim.fast.cells (arrays of runs, the numerics of the fast tbl_rv_drvr) against the scalar fast code and the reference formulas.

gm_cells evaluates the cells of a table (many magnitudes and distances, one period) in one pass. Each element has to agree with the
scalar path (setup_run and gm_rv_fast for that magnitude and distance) to the float32 rounding of the scalar constants, and every
vectorised factor has to equal its scalar function.
"""

import copy

import numpy as np
import pytest

from _fast_common import label_list, load
from smsim.fast import setup_run
from smsim.fast.cells import Cells, _gsprd_freq_cells, freq_indep_cells, gm_cells
from smsim.fast.rv import gm_rv_fast
from smsim.path import const_am0_gsprd, gsprd_freq, rmod_calc
from smsim.source import spect_scale

MAGS = np.array([3.5, 5.0, 6.5, 7.5, 5.0])
DISTS = np.array([3.0, 12.0, 45.0, 150.0, 300.0])
CASES = [(1, 2, 0.0, 0.05), (1, 1, 0.0, 0.05), (1, 0, 0.0, 0.05), (2, 0, 0.3, 0.05), (2, 0, 3.0, 0.02), (2, 0, 0.02, 0.1)]
CLAIM = 5e-7  # measured maximum 3.9e-7 over all params files of test_rv.cases, 6 quantities, 5 cells: float32 constants of setup_run


def _cells(p):
    rmod = np.array([rmod_calc(r, m, p)[0] for m, r in zip(MAGS, DISTS)])
    scales = {}
    sc = [scales.setdefault(m, spect_scale(p, float(m), 0.0)) for m in MAGS]
    return Cells(MAGS.copy(), rmod, np.full(MAGS.size, float(p.r_ref)), sc)


@pytest.mark.parametrize("label", label_list())
def test_cells_equal_scalar_runs(label):
    """gm_cells for 5 cells against gm_rv_fast on a RunState of each cell (PGD, PGV, PGA and oscillators of 0.02, 0.3 and 3 s)."""
    p, _, fup = load(label)
    worst = 0.0
    for iaorins, idva, per, damp in CASES:
        cells = _cells(copy.copy(p))
        gm, done = gm_cells(copy.copy(p), cells, fup, iaorins, idva, per, damp)
        assert done.all(), f"{label} {iaorins} {idva} {per}: cells left to the scalar code {np.nonzero(~done)[0]}"
        for k in range(MAGS.size):
            run = setup_run(copy.copy(p), float(MAGS[k]), float(DISTS[k]), rrup=0.0, iaorins=iaorins, idva=idva, damp=damp)
            ref = gm_rv_fast(run, fup, per).gmsim
            worst = max(worst, abs(gm[k] / ref - 1.0))
    assert worst <= CLAIM, f"{label}: {worst:.3g} > {CLAIM:g}"


@pytest.mark.parametrize("label", label_list())
def test_frequency_independent_factor(label):
    """freq_indep_cells against const_am0_gsprd cell by cell (float64 against the float32 arithmetic of the reference)."""
    p, _, _ = load(label)
    cells = _cells(p)
    got = freq_indep_cells(p, cells)
    for k in range(MAGS.size):
        sc = cells.scales[k]
        ref = const_am0_gsprd(p, sc.am0, float(MAGS[k]), float(cells.rmod[k]), 0.0).freq_indep_factor
        assert abs(got[k] / ref - 1.0) <= 5e-7, (label, k, got[k], ref)  # measured 3.6e-7: about six float32 roundings


@pytest.mark.parametrize("opt", [1, 2, 3, 4, 5])
def test_frequency_dependent_spreading(opt):
    """The spreading of options 1 to 5 for all cells against gsprd_freq called per cell (the same float64 formulas)."""
    p, _, _ = load("ena_osc4")
    p = copy.copy(p)
    p.i_gsprd_option = opt
    p.r1_dmb_gsprd = 40.0 if opt == 2 else (3.0 if opt in (4, 5) else p.r1_dmb_gsprd)
    p.pgsprd_r_le_r1_lf, p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1, p.ft1_dmb_gsprd, p.ft2_dmb_gsprd = 1.0, 0.6, 0.5, 0.5, 5.0
    f = np.logspace(-2, 2.3, 300)
    r = np.array([0.7, 1.0, 2.5, 9.0, 10.0, 35.0, 40.0, 41.0, 52.0, 70.0, 120.0, 400.0])
    got = _gsprd_freq_cells(f, r, p)
    for k, rk in enumerate(r):
        ref = gsprd_freq(f, float(rk), p.r_ref, opt, p.r1_dmb_gsprd, p.pgsprd_r_le_r1_lf, p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1,
                         p.ft1_dmb_gsprd, p.ft2_dmb_gsprd)
        assert np.allclose(got[k], ref, rtol=1e-12, atol=0.0), (opt, rk, np.max(np.abs(got[k] / ref - 1)))
