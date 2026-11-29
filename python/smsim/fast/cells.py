"""Arrays of runs: the random-vibration motion of many (magnitude, distance) cells with one period (or PGA, PGV) at once.

`gm_rv_fast` and `motion_batch` batch over the periods of one magnitude and distance. A table of tbl_rv_drvr has the opposite
shape: one period and many cells, each with its own magnitude and distance, so that every cell was a separate call with
about 2 ms of numpy calls on short arrays. Here the spectrum, the four moments, the durations and the peak factor are
computed for all cells of one table in one pass, on one quadrature grid. A cell differs from another in

    magnitude   source spectrum shape (corner frequencies), seismic moment, kappa, Q (Stafford form), duration of the source
    distance    spreading (frequency dependent for options 1 to 5), anelastic term, path duration, the tables of Boore and Thompson

and everything else (crustal amplification, filters, the quadrature nodes and the oscillator response) is shared.

`gm_cells` returns the pseudo-velocity or peak motion of each cell (what `gm_rv(...).gmsim` gives) and a mask of the cells
that it did not do (a NaN or negative moment, a period outside the fast range, a table lookup that Fortran answers with
ynull, `osc_crrctn` outside 0 to 5, an option that stops the Fortran program). The caller runs those with the scalar code, so
that they get the messages, stops and stale values of the reference.
"""

from dataclasses import dataclass, replace
from types import SimpleNamespace

import numpy as np

from ..constants import PI, TWOPI
from ..duration import YNULL, bt12osc_eval_eq, dursource
from ..filters import buttrlcf
from ..source import spect_shape
from .quad import GRADE, POWERS, WINDOW, QuadGrid, gauss_legendre
from .rv import pf_dk80eq2pdf_batch
from .spectrum import break_frequencies, crustal_fast, high_cut_fast, oscillator_factor, supported

F = np.float32


@dataclass
class Cells:
    """The cells of one batch. Arrays have one element per cell. scales: the SourceScale of each cell (shared objects).

    kappa, qpar and rrup are for batches whose cells have other parameters (the loop programs): the kappa of each cell, the
    Q parameters (qr1, s1, ft1, ft2) of each cell when the Q model is Stafford's (fr1 < 0), and the distance rrup of each cell. If
    they are None the parameters p of the batch give them (kappa, Q) and rrup is 0 (tbl_rv_drvr)."""

    amag: np.ndarray
    rmod: np.ndarray
    r_ref: np.ndarray  # p.r_ref at the time of the cell (gsprd option 2 sets it to 1 after the first spectrum)
    scales: list
    kappa: np.ndarray = None
    qpar: tuple = None
    rrup: np.ndarray = None


# ------------------------------------------------------------------------------------------------ frequency-independent factor
def freq_indep_cells(p, cells, rrup=0.0):
    """const * am0 * gsprd of const_am0_gsprd for all cells, float64 (gsprd = 1 for options 1 to 5)."""
    amag, rmod, r_ref = cells.amag, cells.rmod, cells.r_ref
    am0 = np.array([s.am0 for s in cells.scales])
    with np.errstate(all="ignore"):
        const = p.prtitn * p.rtp * p.fs * 1.0e-20 / (4.0 * PI * p.rho * p.beta ** 3 * r_ref)
        opt = p.i_gsprd_option
        if opt == 0:
            gsprd = _gsprd_sub_cells(p, amag, rmod, r_ref)
        elif opt == 6:
            x = rmod / r_ref
            xt = p.rt_gsprd / r_ref
            gsprd = np.exp(p.g1_gsprd * np.log(x) + (p.g2_gsprd - p.g1_gsprd) / p.xi_gsprd
                           * np.log((x ** p.xi_gsprd + xt ** p.xi_gsprd) / (1.0 + xt ** p.xi_gsprd)))
        elif opt == 7:
            gsprd = np.exp(p.g1_gsprd * np.log(rmod) + 0.5 * (p.g2_gsprd - p.g1_gsprd)
                           * np.log((rrup * rrup + p.rt_gsprd ** 2) / (r_ref * r_ref + p.rt_gsprd ** 2)))
        else:
            gsprd = np.ones_like(rmod)
    return const * am0 * gsprd


def _gsprd_sub_cells(p, amag, rmod, r_ref):
    """Piecewise power-law spreading (gsprd_sub) for arrays of cells."""
    rlow, a_s, b_s, m_s = (np.asarray(x, dtype=float) for x in (p.rlow, p.a_s, p.b_s, p.m_s))
    nseg = rlow.size
    geff = [r_ref / rlow[0]]
    for i in range(1, nseg):
        slope = a_s[i - 1] + b_s[i - 1] * (amag - m_s[i - 1])
        geff.append(geff[-1] * (rlow[i] / rlow[i - 1]) ** slope)
    geff = np.stack(geff, axis=0)  # (nseg, n)
    j = np.where(rmod <= rlow[0], 0, np.where(rmod >= rlow[-1], nseg - 1, np.searchsorted(rlow, rmod, side="right") - 1))
    j = np.clip(j, 0, nseg - 1)
    slope = a_s[j] + b_s[j] * (amag - m_s[j])
    return geff[j, np.arange(rmod.size)] * (rmod / rlow[j]) ** slope


# ------------------------------------------------------------------------------------------------ spectrum on frequencies f
def _gsprd_freq_cells(f, rmod, p):
    """Frequency-dependent spreading of options 1 to 5 for all cells: array (n, nf); None for the other options."""
    opt = p.i_gsprd_option
    if not 0 < opt < 6:
        return None
    f = f[None, :]
    r = rmod[:, None]
    r_ref = p.r_ref
    with np.errstate(all="ignore"):
        if opt == 1:
            rr1 = np.minimum(r, 60.0)
            rr2 = np.maximum(r / 60.0, 1.0)
            b = np.where(f <= 1.0, -0.6, np.where(f >= 3.162, -0.1, -0.6 + np.log10(f)))
            delta = 0.7 - np.minimum(0.7, 0.7 * np.exp(b * (r - 1.0)))
            return 10.0 ** (-1.6 * np.log10(rr1) - 0.5 * np.log10(rr2) + delta)
        if opt == 2:
            r1 = p.r1_dmb_gsprd
            lf, hf, gt, ft1, ft2 = p.pgsprd_r_le_r1_lf, p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1, p.ft1_dmb_gsprd, p.ft2_dmb_gsprd
            mid = lf - ((lf - hf) / np.log(ft2 / ft1)) * np.log(f / ft1)
            pw = np.where(f <= ft1, lf, np.where(f <= ft2, mid, hf))  # exponent for r <= r1 (1, nf)
            return np.where(r <= 1.0, 1.0 / r + 0.0 * f,
                            np.where(r <= r1, r ** pw, (r1 ** pw) * (r / r1) ** gt))
        if opt == 3:
            rt = np.minimum(70.0, 70.0 - np.minimum(57.2 * np.log10(f / 2), 40.0))
            return np.where(r < rt, (r_ref / r) ** 1.3, (r_ref / rt) ** 1.3 * (rt / r) ** 0.5)
        h4 = p.r1_dmb_gsprd
        hinge = 50.0
        tc = np.maximum(1.0 - 1.429 * np.log10(np.maximum(f, 1.0)), 0.0)
        pio2 = float(np.float32(1.570796))
        clf = np.where(r <= h4, 0.2 * np.cos(pio2 * (r - h4) / (1.0 - h4)),
                       0.2 * np.cos(pio2 * (np.minimum(r, hinge) - h4) / (hinge - h4)))
        if opt == 4:
            near = 10.0 ** (tc * clf) * (r_ref / r) ** 1.3
            far = (r_ref / hinge) ** 1.3 * (hinge / r) ** 0.5 + 0.0 * f
        else:
            near = np.where(r < 10.0, 10.0 ** (tc * clf) * (r_ref / r) ** 1.0,
                            10.0 ** (1.3 - 1.0) * 10.0 ** (tc * clf) * (r_ref / r) ** 1.3)
            far = 10.0 ** (1.3 - 1.0) * (r_ref / hinge) ** 1.3 * (hinge / r) ** 0.5 + 0.0 * f
        return np.where(r <= hinge, near, far)


def _dimin_cells(f, p, cells, rrup=0.0):
    """exp(-pi (kappa + dist / (c_q Q(f))) f) / sqrt(1 + (f/fm)**8) for all cells: array (n, nf)."""
    f1 = f[None, :]
    rr = rrup if cells.rrup is None else cells.rrup
    dist = (np.broadcast_to(rr, cells.rmod.shape) if p.fr1 == -1.0 else cells.rmod)[:, None]
    kappa = (p.akappa + p.dkappadmag * (cells.amag - p.amagkref) if cells.kappa is None else cells.kappa)[:, None]
    with np.errstate(all="ignore"):
        if p.fr1 < 0:
            qr1, s1, ft1, ft2 = (p.qr1, p.s1, p.ft1, p.ft2) if cells.qpar is None else cells.qpar
            eta = (s1 + ft1 * np.tanh(cells.amag - ft2))
            eta = (eta[:, None] if np.ndim(eta) else eta)
            qf = np.where(f1 == 0.0, 9999.0, (qr1[:, None] if np.ndim(qr1) else qr1) * f1 ** eta)
        else:
            qt1 = p.qr1 * (p.ft1 / p.fr1) ** p.s1
            qt2 = p.qr2 * (p.ft2 / p.fr2) ** p.s2
            st = np.log10(qt2 / qt1) / np.log10(p.ft2 / p.ft1) if p.ft1 != p.ft2 else 0.0
            qf = np.where(f <= p.ft1, p.qr1 * (f / p.fr1) ** p.s1,
                          np.where(f >= p.ft2, p.qr2 * (f / p.fr2) ** p.s2, qt1 * (f / p.ft1) ** st))
            qf = np.where(f == 0.0, 9999.0, qf)[None, :]
        out = np.exp(-PI * (kappa + dist / (p.c_q * qf)) * f1)
        if p.fm != 0.0:
            out = out / np.sqrt(1.0 + (f1 / p.fm) ** 8.0)
    return out


def chain_cells(f, p, cells, freq_indep, rrup=0.0):  # rrup: scalar, or the array of cells.rrup
    """disp_chain of every cell on the frequencies f: array (n, nf), float64 (the instrument is not included)."""
    f = np.asarray(f, dtype=float)
    base = buttrlcf(f, p.fcut, p.norder) * high_cut_fast(f, p) * crustal_fast(f, p.famp, p.amp)
    shape = np.empty((cells.amag.size, f.size))
    done = {}
    for i, s in enumerate(cells.scales):
        row = done.get(id(s))
        if row is None:
            row = done[id(s)] = spect_shape(f, s)
        shape[i] = row
    out = shape * (base[None, :] * freq_indep[:, None])
    out *= _dimin_cells(f, p, cells, rrup)
    gs = _gsprd_freq_cells(f, cells.rmod, p)
    if gs is not None:
        out *= gs
    return out


# ------------------------------------------------------------------------------------------------ moments
def _brk(p, cells, fup):
    """Break frequencies of the cells (those of option 3 depend on the distance)."""
    if p.i_gsprd_option != 3:
        return break_frequencies(SimpleNamespace(params=p, rmod=cells.rmod[0]), fup)
    return np.unique(np.concatenate([break_frequencies(SimpleNamespace(params=p, rmod=float(r)), fup) for r in cells.rmod]))


def _window_nodes(grid, fosc, damp):
    """Nodes and weights of the graded mesh around the resonance (as QuadGrid._window_part, one oscillator)."""
    h0, ngl = grid.h0, grid.ngl
    to = float(np.log(fosc))
    npan = grid.npanel
    p_lo = int(np.clip(np.searchsorted(grid.tedge, to - WINDOW, side="right") - 1, 0, max(npan - 1, 0)))
    p_hi = int(np.clip(np.searchsorted(grid.tedge, to + WINDOW, side="right") - 1, 0, max(npan - 1, 0)))
    inside = (to + WINDOW > grid.tedge[0]) and (to - WINDOW < grid.tedge[-1]) and npan > 0
    if not inside:
        return None, p_lo, p_hi
    s = [0.0]
    while s[-1] < WINDOW + h0 + 1e-12:
        s.append(s[-1] + min(GRADE * (s[-1] + damp), h0))
    s = np.array(s)
    ta, tb = grid.tedge[p_lo], grid.tedge[p_hi + 1]
    parts = [np.clip(to - s, ta, tb), np.clip(to + s, ta, tb), np.clip(grid.tbreak, ta, tb), [ta], [tb]]
    edges = np.sort(np.concatenate(parts))
    e0, e1 = edges[:-1, None], edges[1:, None]
    t = 0.5 * (e0 + e1) + 0.5 * (e1 - e0) * grid.xg[None, :]
    f = np.exp(t)
    wt = 0.5 * (e1 - e0) * grid.wg[None, :] * f
    return (f.ravel(), wt.ravel()), p_lo, p_hi


def moments_cells(p, cells, freq_indep, fup, iaorins, idva, fosc, damp, grid=None, rrup=0.0):
    """(n, 4) moments m0, m1, m2, m4 of every cell. iaorins 1: ground motion idva 0, 1, 2. iaorins 2: oscillator of frequency fosc."""
    if grid is None:
        grid = QuadGrid(SimpleNamespace(params=p, rmod=cells.rmod[0]), fup, brk=_brk(p, cells, fup))
    f, w, pw = grid.f, grid.w, grid.pow
    chain2 = chain_cells(f, p, cells, freq_indep, rrup) ** 2
    if iaorins == 1:
        q = chain2 * (w * (grid.ang ** (2 * idva) if idva else 1.0))[None, :]
        return 2.0 * (q @ pw)
    kern = oscillator_factor(f, fosc, damp) ** 2
    win, p_lo, p_hi = _window_nodes(grid, fosc, damp)
    kw = w * kern
    if win is not None and grid.npanel:
        drop = np.zeros(f.size, dtype=bool)
        drop[grid.nA + p_lo * grid.ngl:grid.nA + (p_hi + 1) * grid.ngl] = True
        kw = np.where(drop, 0.0, kw)
    out = (chain2 * kw[None, :]) @ pw
    if win is not None:
        fw, ww = win
        cw = chain_cells(fw, p, cells, freq_indep, rrup) ** 2
        kw2 = ww * oscillator_factor(fw, fosc, damp) ** 2
        angw = TWOPI * fw
        out += (cw * kw2[None, :]) @ np.stack([angw ** m for m in POWERS], axis=1)
    return 2.0 * out


# ------------------------------------------------------------------------------------------------ durations and tables of Boore and Thompson
def durpath_cells(p, rmod):
    """Path duration (s) for an array of rmod, float64 (smsim.duration.durpath: constant, linear, slast beyond the last knot)."""
    rdur, dur = np.asarray(p.rdur, dtype=float), np.asarray(p.dur, dtype=float)
    out = np.interp(rmod, rdur, dur)
    beyond = rmod >= rdur[-1]
    return np.where(beyond, dur[-1] + (rmod - rdur[-1]) * p.slast, out)


def _bt_indices(bt, amag, rmod):
    """Table cell (j, k, t, u) around each (amag, rmod) and a validity mask (smsim.duration._cell without messages)."""
    nm, nr = bt.nm, bt.nr
    bm = np.asarray(bt.m[:nm], dtype=np.float32)
    bl = np.asarray(bt.logr[:nr], dtype=np.float32)
    m32 = amag.astype(np.float32)
    logr = np.log10(rmod.astype(np.float32)).astype(np.float32)
    j = np.searchsorted(bm, m32, side="right") - 1
    j = np.where(m32 == bm[0], 0, np.where(m32 == bm[-1], nm - 2, j))
    k = np.searchsorted(bl, logr, side="right") - 1
    k = np.where(logr == bl[0], 0, np.where(logr == bl[-1], nr - 2, k))
    ok = (j >= 0) & (j < nm - 1) & (k >= 0) & (k < nr - 1)
    jj, kk = np.clip(j, 0, nm - 2), np.clip(k, 0, nr - 2)
    bmf, blf = np.asarray(bt.m, dtype=float), np.asarray(bt.logr, dtype=float)
    t = (amag - bmf[jj]) / (bmf[jj + 1] - bmf[jj])
    u = (logr.astype(float) - blf[kk]) / (blf[kk + 1] - blf[kk])
    return jj, kk, t, u, ok


def _bilinear(y00, y10, y11, y01, t, u):
    return (1.0 - t) * (1.0 - u) * y00 + t * (1.0 - u) * y10 + t * u * y11 + (1.0 - t) * u * y01


def td_rv_mod_cells(p, idva, amag, rmod):
    """TD/RV factor of PGA (idva 2) and PGV (idva 1) for the cells (smsim.rv._td_rv_mod); (values, ok)."""
    k = p.osc_crrctn
    n = amag.size
    if k not in (3, 4, 5) or idva == 0:
        return np.ones(n), np.ones(n, dtype=bool)

    def one(bt):
        table = bt.td_rv_pgv if idva == 1 else bt.td_rv_pga
        j, kk, t, u, ok = _bt_indices(bt, amag, rmod)
        ok = ok & (table[j, kk] != 0.0)
        return _bilinear(table[j, kk], table[j + 1, kk], table[j + 1, kk + 1], table[j, kk + 1], t, u), ok

    if k == 3:
        return one(p.bt12wna)
    if k == 4:
        return one(p.bt12ena)
    w, okw = one(p.bt12wna)
    e, oke = one(p.bt12ena)
    return 0.5 * (e + w), okw & oke


def _drms_cells(p, bt, per_dex, damp, amag, rmod):
    """Drms/Dex of the Boore and Thompson table for each cell (smsim.duration.drms_dex_f); (values, ok)."""
    j, k, t, u, ok = _bt_indices(bt, amag, rmod)
    ok = ok & ~((bt.c[0, j, k] == 0.0) & (bt.c[1, j, k] == 0.0))
    y = [np.log10(bt12osc_eval_eq(per_dex, damp, *bt.c[:, jj, kk], TWOPI)) for jj, kk in ((j, k), (j + 1, k), (j + 1, k + 1), (j, k + 1))]
    return 10.0 ** _bilinear(y[0], y[1], y[2], y[3], t, u), ok


def _trms_cells(p, iaorins, fosc, damp, perosc, durex, deltay, amag, rmod):
    """Duration for the rms of each cell (get_motion with osc_crrctn 0 to 5): (trms, avib, avib_bj84, avib_lp99, ok).

    fosc and perosc are scalars (one oscillator) or arrays over the cells."""
    n = durex.size
    ones = np.ones(n)
    yes = np.ones(n, dtype=bool)
    bj = np.full(n, 1.0 / 3.0)
    with np.errstate(all="ignore"):
        lp = deltay * np.sqrt(TWOPI)
        if iaorins == 1:
            return durex, ones, bj, lp, yes
        k = p.osc_crrctn
        tosc = 1.0 / (TWOPI * damp * fosc)
        if k == 0:
            return durex, ones, bj, lp, yes
        x = fosc * durex
        if k == 1:
            rf = x ** 3
            return durex + tosc * (rf / (rf + bj)), bj, bj, lp, yes
        if k == 2:
            rf = x ** 2
            return durex + tosc * (rf / (rf + lp)), lp, bj, lp, yes
        if k in (3, 4, 5):
            per_dex = np.asarray(perosc, dtype=np.float32).astype(float) / durex
            tabs = (p.bt12wna,) if k == 3 else (p.bt12ena,) if k == 4 else (p.bt12ena, p.bt12wna)
            ok = yes.copy()
            d = []
            for bt in tabs:
                v, o = _drms_cells(p, bt, per_dex, damp, amag, rmod)
                d.append(v)
                ok &= o
            drms = d[0] if len(d) == 1 else 0.5 * (d[0] + d[1])
            return durex * drms, ones, bj, lp, ok
    return durex, ones, bj, lp, np.zeros(n, dtype=bool)


# ------------------------------------------------------------------------------------------------ the motion of the cells
def gm_cells(p, cells, fup, iaorins, idva, perosc, damp, rrup=0.0):
    """gmsim of every cell: PGD, PGV or PGA (iaorins 1, idva 0, 1, 2) or the oscillator response of period perosc (iaorins 2).

    Returns (gmsim, done): done is False where the scalar code has to run (see the module docstring). p is not changed.
    """
    n = cells.amag.size
    none = (np.full(n, np.nan), np.zeros(n, dtype=bool))
    if n == 0:
        return np.zeros(0), np.zeros(0, dtype=bool)
    run0 = SimpleNamespace(params=p, scale=cells.scales[0], iaorins=iaorins, idva=idva)
    if not supported(run0) or not np.isfinite(fup) or fup <= 0.0:
        return none
    if iaorins == 2:
        per = float(np.float32(perosc))
        with np.errstate(all="ignore"):
            fosc = float(np.float32(1.0) / np.float32(per))
        if not (np.isfinite(per) and per > 0.0 and 1.0e-6 < damp < 1.0 and fosc >= 2.0e-2):
            return none
        damp32 = float(np.float32(damp))
    elif iaorins != 1 or idva not in (0, 1, 2):
        return none
    else:
        fosc = 1.0
        damp32 = damp
    if p.osc_crrctn not in range(6) and iaorins >= 2:
        return none
    fif = freq_indep_cells(p, cells, rrup)
    m = moments_cells(p, cells, fif, fup, iaorins, idva, fosc, damp, rrup=rrup)
    m0, m1, m2, m4 = m[:, 0], m[:, 1], m[:, 2], m[:, 3]
    with np.errstate(all="ignore"):
        arg1 = 1.0 - m1 * m1 / m0 / m2
        xi = m2 / np.sqrt(m0 * m4)
        arg2 = 1.0 - xi * xi
        regular = np.isfinite(m).all(axis=1) & (m > 0.0).all(axis=1) & (arg1 >= 0.0) & (arg2 >= 0.0)
        deltay = np.sqrt(np.maximum(arg1, 0.0))
        freq20 = np.sqrt(m2 / m0) / TWOPI
        dsrc_u = {}
        dsrc = np.empty(n)
        for i, s in enumerate(cells.scales):
            v = dsrc_u.get(id(s))
            if v is None:
                v = dsrc_u[id(s)] = float(F(dursource(p, s)))
            dsrc[i] = v
        dpath = durpath_cells(p, cells.rmod).astype(F).astype(float)
        durex = (dsrc.astype(F) + dpath.astype(F)).astype(float)
        trms, _, _, _, ok_t = _trms_cells(p, iaorins, fosc, damp32, perosc, durex, deltay, cells.amag, cells.rmod)
        if iaorins == 1:
            tdm, ok_m = td_rv_mod_cells(p, idva, cells.amag, cells.rmod)
        else:
            tdm, ok_m = np.ones(n), np.ones(n, dtype=bool)
        ok_m &= ~(tdm.astype(F) == F(YNULL))
        ok = regular & ok_t & ok_m & np.isfinite(trms) & (trms > 0.0)
        rms = np.sqrt(m0 / trms)
        anz = np.where(2.0 * freq20 * durex <= 1.33, 1.33, 2.0 * freq20 * durex)
    gm = np.full(n, np.nan)
    idx = np.nonzero(ok)[0]
    if idx.size:
        _, pf = pf_dk80eq2pdf_batch(anz[idx], deltay[idx], p.eps_int)
        gm[idx] = tdm[idx] * rms[idx] * pf
    return gm, ok


# ------------------------------------------------------------------------------------------------ full results for the loop programs
def motion_cells(runs, fup, perosc, common=None, dur4n_block=False):
    """The RvResult of every RunState of runs for the same oscillator (or PGA, PGV, PGD), one pass over the arrays of runs.

    The runs have the same iaorins, idva, damp and Params except for kappa, the stress (their scale) and, for Stafford's Q model,
    qr1, s1, ft1 and ft2: the caller has grouped them so (`smsim.fast.looprv`). Each RunState carries its own params (a snapshot),
    its constant (run.gs) and rrup. The results are those of `motion_batch` for each run, in the order of runs; None for a run that
    the caller has to evaluate with the scalar code (the fast moments cannot be used for it).
    """
    from .rv import _post

    run0 = runs[0]
    p = run0.params
    iaorins, idva, damp = run0.iaorins, (run0.idva if run0.iaorins == 1 else 0), float(run0.damp)
    n = len(runs)
    perosc = np.full(n, float(perosc))
    if iaorins == 2:
        per32 = perosc.astype(F).astype(float)
        with np.errstate(all="ignore"):
            fosc = float(F(1.0) / F(per32[0]))
        if not (np.all(np.isfinite(per32)) and np.all(per32 > 0.0) and 1.0e-6 < damp < 1.0 and fosc >= 2.0e-2):
            return [None] * n
        perosc = per32
    elif iaorins in (3, 4) or iaorins != 1 or idva not in (0, 1, 2):
        return [None] * n
    else:
        fosc = 1.0
    if not supported(run0) or not np.isfinite(fup) or fup <= 0.0 or p.osc_crrctn not in range(6):
        return [None] * n
    pars = [r.params for r in runs]
    amag = np.array([r.amag for r in runs])
    qpar = None
    if p.fr1 < 0:
        qpar = tuple(np.array([getattr(q, k) for q in pars]) for k in ("qr1", "s1", "ft1", "ft2"))
    cells = Cells(amag, np.array([r.rmod for r in runs]), np.array([q.r_ref for q in pars]), [r.scale for r in runs],
                  kappa=np.array([q.akappa + q.dkappadmag * (r.amag - q.amagkref) for q, r in zip(pars, runs)]), qpar=qpar,
                  rrup=np.array([r.rrup for r in runs]))
    fif = np.array([r.gs.freq_indep_factor for r in runs])
    m = moments_cells(p, cells, fif, fup, iaorins, idva, fosc, damp, rrup=cells.rrup)
    rows = SimpleNamespace(amag=amag, rmod=cells.rmod, scales=cells.scales, runs=runs)
    runq = replace(run0, fosc=1.0, idva=idva)
    return _post(runq, perosc, damp, m, common, dur4n_block, rows=rows)
