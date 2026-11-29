"""Random-vibration ground motion in float64, vectorised over oscillator periods (fast counterpart of smsim.rv).

The reference integrates the four spectral moments with a float32 adaptive Runge-Kutta rule (odeint), one moment and one
period at a time, and spends 99 percent of its time there. This module integrates all moments of all periods with
the Gauss-Legendre panels of `smsim.fast.quad` and computes everything after the moments (rms, extrema and zero-crossing
counts, the duration of the oscillator response, the Cartwright and Longuet-Higgins, Der Kiureghian and Asfura and DK80
eq. 2 peak factors) with numpy array operations over the periods.

Public API
    FastRv(run_params...)                          see `rv_spectra`
    rv_spectra(p, amag, r, periods, damp, ...)     PGD, PGV, PGA and the oscillator response of all periods (RvSpectra)
    gm_rv_fast(run, fup, perosc=0.0, common=None)  drop-in for `smsim.rv.gm_rv`, returns an RvResult
    motion_batch(run, perosc, damp, fup)           RvResult list for the periods of one RunState (vectorised)
    pf_dk80eq2pdf_batch(anz, q, tol)               DK80 eq. 2 mean peak factor for arrays
    cl68_batch(an, xi, zup)                        Cartwright and Longuet-Higgins eq. 6.8 factor for arrays

Differences from the reference (all stated numbers measured against it in tests/test_fast_rv.py)
    * Moments: the quadrature error is below 1e-9 (a converged integral), the Fortran integral has an error of up to
      1e-5 because eps_int = 1e-5 is its tolerance, so fast and reference moments differ by that error.
    * DK80 eq. 2 peak factor: the same doubling Riemann sum (tolerance eps_int) in float64. The reference sums in
      float32, which differs by up to 7e-7.
    * Cartwright and Longuet-Higgins eq. 6.8 (`pk_cl_eq68` and `pk_rms_cl_eq68`): integrated with a fixed Gauss rule in
      float64. The reference integrand is float32 and has 1 - xi exp(-z^2) cancellation, so it has errors of 1e-4 to 1e-3
      in this one quantity. gmsim, the value that gm_rv returns, does not use it.
    * The block that the shipped Fortran switches off (dur4n_block, iflag = 0) is computed when dur4n_block=True, with the
      same array operations as the rest. Without the flag its fields are ynull, as in the reference.
    * Where the reference stops or prints a message (arg1 or arg2 < 0, a BT table out of range, infinite or zero
      moments, options Fortran does not accept) the period is passed to the reference `motion_from_moments` or `gm_rv`.
"""

import copy
from dataclasses import dataclass, replace

import numpy as np

from ..constants import PI, TWOPI
from ..duration import YNULL, bt12osc_eval_eq, durpath, dursource
from ..rv import RvCommon, RvResult, _NAN, _trms_osc, _td_rv_mod, gm_rv as _gm_rv_ref, motion_from_moments as _motion_ref
from ..spectrum import gsprd_freq_side_effects, setup_run
from .quad import QuadGrid, gauss_legendre
from .spectrum import supported

F = np.float32

_SQPI2 = np.sqrt(PI / 2.0)


# ------------------------------------------------------------------------------------------------------------
# peak factors
def _dk80_pdf(pf, q, anz):
    """pdf of the peak factor from DK80 eq. 2 (analytic derivative), float64; pf shape (n, m), q and anz shape (n, 1)."""
    with np.errstate(all="ignore"):
        qe = q ** 1.2
        e1 = np.exp(-0.5 * pf * pf)
        e2 = np.exp(-_SQPI2 * qe * pf)
        a = -np.expm1(-0.5 * pf * pf)
        b = -np.expm1(-_SQPI2 * qe * pf)
        c = a / e1
        e = np.exp(-anz * b / c)
        dada = pf * e1
        dbda = _SQPI2 * qe * e2
        dcda = pf / e1
        deda = -anz * e * (c * dbda - b * dcda) / (c * c)
        return a * deda + e * dada


def _riemann(anz, q, na):
    """sum_{i=2}^{na-2} a_i pdf(a_i) da for each element, a_i = i da, da = 6/na."""
    da = 6.0 / na
    a = np.arange(2, na - 1) * da
    return (a[None, :] * _dk80_pdf(a[None, :], q[:, None], anz[:, None])).sum(axis=1) * da


def pf_dk80eq2pdf_batch(anz, q, tol, max_na=1 << 20):
    """Mean peak factor of DK80 eq. 2 for arrays anz and q. Returns (na, pf). Ports PF_DK80eq2PDF (the doubling rule).

    Each element runs the doubling na = 10, 20, 40, ... until the signed relative change of the sum is below tol,
    as in Fortran, so the result carries the truncation error of the rule (about tol).
    """
    anz, q = np.atleast_1d(np.asarray(anz, float)), np.atleast_1d(np.asarray(q, float))
    n = anz.size
    na_out = np.zeros(n, dtype=int)
    pf_out = np.full(n, np.nan)
    na = 10
    prev = _riemann(anz, q, na)
    todo = np.arange(n)
    while todo.size:
        na *= 2
        cur = _riemann(anz[todo], q[todo], na)
        with np.errstate(all="ignore"):
            done = ((cur - prev[todo]) / prev[todo] < tol) | (na >= max_na)
        pf_out[todo[done]] = cur[done]
        na_out[todo[done]] = na
        prev[todo] = cur
        todo = todo[~done]
    return na_out, pf_out


def _cl68_integrand(z, xi, an):
    with np.errstate(all="ignore"):
        return 2.0 * (-np.expm1(an * np.log1p(-xi * np.exp(-z * z))))


_ZTAB = {}


def _zup_used(an, xi, zup0):
    """zup after cl68_numrcl_int: lowered in steps of 0.1 (REAL) while the REAL integrand is exactly 0, then raised one step."""
    if zup0 not in _ZTAB:
        steps = [F(zup0)]
        for _ in range(200):
            steps.append(F(steps[-1] - F(0.1)))
        zs = np.array(steps, dtype=F)
        _ZTAB[zup0] = (zs, np.exp(-(zs * zs)))
    zs, e = _ZTAB[zup0]
    with np.errstate(all="ignore"):
        y = an[:, None].astype(F) * np.log(F(1.0) - xi[:, None].astype(F) * e[None, :])
        val = F(2.0) * (F(1.0) - np.exp(y))
    nz = val != 0.0
    first = np.where(nz.any(axis=1), nz.argmax(axis=1), len(zs) - 1)
    return (zs[first] + F(0.1)).astype(float)


def cl68_batch(an, xi, zup, ngl=64):
    """Peak factor of Cartwright and Longuet-Higgins eq. 6.8 for arrays an (extrema) and xi. Returns (factor, zup_used).

    Integral of 2 (1 - (1 - xi exp(-z^2))^an) from 0 to zup_used with a composite Gauss rule of ngl nodes on 4 panels,
    divided by sqrt(2). zup_used is the upper limit that the float32 reference arrives at.
    """
    an, xi = np.atleast_1d(np.asarray(an, float)), np.atleast_1d(np.asarray(xi, float))
    zu = _zup_used(an, xi, zup)
    x, w = gauss_legendre(ngl // 4)
    k = np.arange(4)[None, :, None]
    lo, hi = zu[:, None, None] * k / 4.0, zu[:, None, None] * (k + 1) / 4.0
    z = 0.5 * (hi + lo) + 0.5 * (hi - lo) * x[None, None, :]
    tot = (0.5 * (hi - lo)[:, :, 0] * (_cl68_integrand(z, xi[:, None, None], an[:, None, None]) * w).sum(axis=2)).sum(axis=1)
    return tot / np.sqrt(2.0), zu


# ------------------------------------------------------------------------------------------------------------
@dataclass
class _Group:
    """Results of one batch of periods of one RunState."""

    results: list


def _moments(run, fup, grid, perosc, damp):
    """(n, 4) moments for the instrument of run.iaorins: 1 ground motion (idva 0, 1, 2), 2 oscillators, 3 and 4 instruments."""
    if run.iaorins == 2:
        with np.errstate(all="ignore"):  # fosc = 1/perosc is REAL in gm_rv
            fosc = (F(1.0) / np.asarray(perosc).astype(F)).astype(float)
        return grid.moments_oscillator(fosc, damp)
    if run.iaorins in (3, 4):
        return grid.moments_smooth(("inst", run.iaorins))[None, :]
    return grid.moments_smooth(("gm", run.idva))[None, :]


def _fast_ok(run, perosc, damp, fup):
    """True if the period can use the fast moments."""
    if not supported(run):
        return False
    if not np.isfinite(fup) or fup <= 0.0:
        return False
    if run.iaorins == 2:
        per = np.asarray(perosc, dtype=float)
        if not (np.all(np.isfinite(per)) and np.all(per > 0.0) and damp > 1.0e-6 and damp < 1.0):
            return False
        if np.any(1.0 / per < 2.0e-2):  # resonance below 20 mHz: graded mesh is not designed for the dyadic region
            return False
    elif run.iaorins not in (1, 3, 4):
        return False
    elif run.iaorins == 1 and run.idva not in (0, 1, 2):
        return False
    return True


def motion_batch(run, fup, perosc=(0.0,), common=None, grid=None, h0=0.05, ngl=8, dur4n_block=False, copy_params=True):
    """RvResult for each period of perosc for one RunState (iaorins, idva, damp set as in gm_rv). Replaces gm_rv per period.

    run: RunState from setup_run (iaorins 1 with idva 0, 1, 2 gives PGD, PGV, PGA with perosc ignored: pass one value;
    iaorins 2 gives the oscillator response at every period; 3 and 4 the Wood-Anderson and WWSSN-SP responses).
    grid: a QuadGrid of this run (built if None). common: RvCommon as in the reference (merged into the results in order).
    copy_params: gsprd options 1 and 2 change r1_dmb_gsprd and r_ref of the Params after a spectrum evaluation (the Fortran COMMON
    values, `gsprd_freq_side_effects`). True applies that to a copy, so the Params of the caller is not changed. The drop-ins
    `gm_rv_fast` and `gm_rv_many_fast` pass False and change the Params as `gm_rv` does.
    """
    if copy_params:
        run = replace(run, params=copy.copy(run.params))
    perosc = np.atleast_1d(np.asarray(perosc, dtype=float))
    n = perosc.size
    damp = float(run.damp)
    runq = replace(run, fosc=1.0, idva=0 if run.iaorins > 1 else run.idva)
    if not _fast_ok(runq, perosc, damp, fup):
        return [_gm_rv_ref(replace(run), fup, float(pr), common, dur4n_block) for pr in perosc]
    if grid is None:
        grid = _cached_grid(runq, fup) if (h0, ngl) == (0.05, 8) else QuadGrid(runq, fup, h0, ngl)
    m = _moments(runq, fup, grid, perosc, damp)
    if m.shape[0] != n:
        m = np.repeat(m, n, axis=0)
    out = _post(runq, perosc, damp, m, common, dur4n_block)
    gsprd_freq_side_effects(run)
    return out


def _run_i(run, per):
    """The RunState gm_rv hands to get_motion for oscillator period per: fosc from REAL 1/perosc, idva 0 for iaorins > 1."""
    if run.iaorins == 2:
        with np.errstate(all="ignore"):
            fosc = float(F(1.0) / F(per))
    elif run.iaorins == 3:
        fosc = 0.5 * (1.0 / 1.0 + 1.0 / 0.75)
    else:
        fosc = 1.0
    return replace(run, fosc=fosc, idva=0 if run.iaorins > 1 else run.idva)


def _drms_batch(per_dex, amag, rmod, damp, bt):
    """Drms/Dex of the BT12 table for an array of per_dex (smsim.duration.drms_dex_f without messages); None if outside the table."""
    j = int(np.searchsorted(bt.m[:bt.nm], amag, side="right")) - 1
    if amag == bt.m[0]:
        j = 0
    elif amag == bt.m[bt.nm - 1]:
        j = bt.nm - 2
    logr = float(np.log10(np.float32(rmod)))
    k = int(np.searchsorted(bt.logr[:bt.nr], logr, side="right")) - 1
    if logr == bt.logr[0]:
        k = 0
    elif logr == bt.logr[bt.nr - 1]:
        k = bt.nr - 2
    if j < 0 or j >= bt.nm - 1 or k < 0 or k >= bt.nr - 1:
        return None
    if bt.c[0, j, k] == 0.0 and bt.c[1, j, k] == 0.0:
        return None
    y = [np.log10(bt12osc_eval_eq(per_dex, damp, *bt.c[:, jj, kk], TWOPI)) for jj, kk in
         ((j, k), (j + 1, k), (j + 1, k + 1), (j, k + 1))]
    t = (amag - bt.m[j]) / (bt.m[j + 1] - bt.m[j])
    u = (logr - bt.logr[k]) / (bt.logr[k + 1] - bt.logr[k])
    return 10.0 ** ((1.0 - t) * (1.0 - u) * y[0] + t * (1.0 - u) * y[1] + t * u * y[2] + (1.0 - t) * u * y[3])


def _trms_batch(p, run, durex, deltay, perosc):
    """trms and avib values of oscillators for all periods (osc_crrctn 0 to 5), or None if the reference code must run."""
    k = p.osc_crrctn
    damp = float(F(run.damp))
    with np.errstate(all="ignore"):
        fosc = (F(1.0) / perosc.astype(F)).astype(float) if run.iaorins == 2 else np.full(perosc.shape, 1.0)
        bj = np.full(perosc.shape, 1.0 / 3.0)
        lp = deltay * np.sqrt(TWOPI)
        tosc = 1.0 / (TWOPI * damp * fosc)
        if k == 0:
            return np.full(perosc.shape, durex), np.ones(perosc.shape), bj, lp
        x = fosc * durex
        if k == 1:
            rf = x ** 3
            return durex + tosc * (rf / (rf + bj)), bj, bj, lp
        if k == 2:
            rf = x ** 2
            return durex + tosc * (rf / (rf + lp)), lp, bj, lp
        if k in (3, 4, 5):
            per_dex = perosc.astype(F).astype(float) / durex
            tabs = (p.bt12wna,) if k == 3 else (p.bt12ena,) if k == 4 else (p.bt12ena, p.bt12wna)
            d = [_drms_batch(per_dex, run.amag, run.rmod, damp, bt) for bt in tabs]
            if any(x_ is None for x_ in d):
                return None
            drms = d[0] if len(d) == 1 else 0.5 * (d[0] + d[1])
            return durex * drms, np.ones(perosc.shape), bj, lp
    return None


def _post(run, perosc, damp, m, common, dur4n_block=False, rows=None):
    """Everything get_motion does after the four moments, for arrays of periods (float64); odd cases use the reference.

    rows: None for the periods of one run. For one period of each of many runs (`smsim.fast.cells.motion_cells`) an object with the
    arrays amag and rmod, the list scales and the list runs (one RunState per row): the durations, the TD/RV factor and the tables of
    Boore and Thompson then belong to each row, and `run` supplies what all rows share (parameters, iaorins, idva)."""
    p = run.params
    n = perosc.size
    m0, m1, m2, m4 = m[:, 0], m[:, 1], m[:, 2], m[:, 3]
    with np.errstate(all="ignore"):
        arg1 = 1.0 - m1 * m1 / m0 / m2
        xi = m2 / np.sqrt(m0 * m4)
        arg2 = 1.0 - xi * xi
        regular = np.isfinite(m).all(axis=1) & (m > 0.0).all(axis=1) & (arg1 >= 0.0) & (arg2 >= 0.0)
        deltay = np.sqrt(np.maximum(arg1, 0.0))
        eps_rv = np.sqrt(np.maximum(arg2, 0.0))
        freq20 = np.sqrt(m2 / m0) / TWOPI
        freq42 = np.sqrt(m4 / m2) / TWOPI
    if rows is None:
        dsrc = float(F(dursource(p, run.scale)))
        dpath = float(F(durpath(run.rmod, p)))
        durex = float(F(dsrc) + F(dpath))
    else:
        from .cells import durpath_cells

        cache = {}
        dsrc = np.array([cache.setdefault(id(sc), float(F(dursource(p, sc)))) for sc in rows.scales])
        dpath = durpath_cells(p, rows.rmod).astype(F).astype(float)
        durex = (dsrc.astype(F) + dpath.astype(F)).astype(float)
    ynull = F(YNULL)
    # trms and avib per period (reference code, scalar)
    trms = np.empty(n)
    avib = np.empty(n)
    avib_bj = np.empty(n)
    avib_lp = np.empty(n)
    ok = regular.copy()
    stub = RvResult()
    if rows is None:
        batch = _trms_batch(p, run, durex, deltay, perosc) if run.iaorins >= 2 else None
    elif run.iaorins >= 2:
        from .cells import _trms_cells

        fosc_r = (F(1.0) / perosc.astype(F)).astype(float) if run.iaorins == 2 else np.full(perosc.shape, 1.0)
        tr_, av_, bj_, lp_, ok_t = _trms_cells(p, run.iaorins, fosc_r, float(F(run.damp)), perosc, durex, deltay, rows.amag, rows.rmod)
        batch = (tr_, av_, bj_, lp_) if ok_t.all() else None
    else:
        batch = None
    if batch is not None:
        trms, avib, avib_bj, avib_lp = (np.asarray(a, dtype=float) for a in batch)
    else:
        for i in np.nonzero(regular)[0]:
            if run.iaorins >= 2:
                stub.durex = durex if rows is None else float(durex[i])
                stub.deltay = float(deltay[i])
                t = _trms_osc(p, _run_i(run if rows is None else rows.runs[i], perosc[i]), stub, float(perosc[i]), None)
                if t is None:
                    ok[i] = False
                    continue
                trms[i] = t
                avib[i], avib_bj[i], avib_lp[i] = stub.avib, stub.avib_bj84, stub.avib_lp99
            else:
                trms[i] = durex if rows is None else durex[i]
                avib[i] = avib_bj[i] = avib_lp[i] = _NAN
    if rows is None:
        td_rv_mod = float(F(_td_rv_mod(p, run))) if run.iaorins == 1 else 1.0
        if F(td_rv_mod) == ynull:
            ok[:] = False
    else:
        from .cells import td_rv_mod_cells

        if run.iaorins == 1:
            td_rv_mod, ok_m = td_rv_mod_cells(p, run.idva, rows.amag, rows.rmod)
            td_rv_mod = td_rv_mod.astype(F).astype(float)
            ok &= ok_m & (td_rv_mod.astype(F) != ynull)
        else:
            td_rv_mod = np.ones(n)
    # arrays for the regular periods
    idx = np.nonzero(ok)[0]
    res = [None] * n
    if idx.size:
        mm = [a[idx] for a in (m0, m1, m2, m4)]
        dy, xi_, eps_, f20, f42, tr = deltay[idx], xi[idx], eps_rv[idx], freq20[idx], freq42[idx], trms[idx]
        dur_i = durex if rows is None else durex[idx]  # the duration of excitation of each row
        with np.errstate(all="ignore"):
            rms = np.sqrt(mm[0] / tr)
            ane = 2.0 * f42 * dur_i
            anz = 2.0 * f20 * dur_i
            ane = np.where(ane <= 1.0, 1.002, ane)
            anz = np.where(anz <= 1.33, 1.33, anz)
            cl1 = np.sqrt(2.0 * np.log(anz))
            cl2 = cl1 + 0.5772 / cl1
            dyp = dy if run.iaorins == 1 else np.maximum(dy, damp)
            anzp = np.where(dyp <= 0.10, np.maximum(2.1, 2.0 * dyp * anz),
                            np.where(dyp <= 0.69, (1.63 * dyp ** 0.45 - 0.38) * anz, anz))
            dk1 = np.sqrt(2.0 * np.log(anzp))
            dk2 = dk1 + 0.5772 / dk1
            gt1 = anzp > 1.0
        cl68, zup_used = cl68_batch(ane, xi_, p.zup)
        na, pf = pf_dk80eq2pdf_batch(anz, dy, p.eps_int)
        if dur4n_block:  # the block that iflag = 0 switches off in Fortran: the duration of the rms (trms) replaces durex
            with np.errstate(all="ignore"):
                ane4 = np.where(2.0 * f42 * tr <= 1.0, 1.002, 2.0 * f42 * tr)
                anz4 = np.where(2.0 * f20 * tr <= 1.33, 1.33, 2.0 * f20 * tr)
                anzp4 = np.where(dyp <= 0.10, np.maximum(2.1, 2.0 * dyp * anz4),
                                 np.where(dyp <= 0.69, (1.63 * dyp ** 0.45 - 0.38) * anz4, anz4))
                dk14 = np.sqrt(2.0 * np.log(anzp4))
                dk24 = dk14 + 0.5772 / dk14
            cl684, zup4 = cl68_batch(ane4, xi_, p.zup)
        for k, i in enumerate(idx):
            r = RvResult()
            r.amom0, r.amom1, r.amom2, r.amom4 = (float(a[k]) for a in mm)
            r.deltay, r.xi, r.eps_rv = float(dy[k]), float(xi_[k]), float(eps_[k])
            r.freq20, r.freq42 = float(f20[k]), float(f42[k])
            if rows is None:
                r.dursource_calc, r.durpath_calc, r.durex = dsrc, dpath, durex
                tdm = td_rv_mod
            else:
                r.dursource_calc, r.durpath_calc, r.durex = float(dsrc[i]), float(dpath[i]), float(durex[i])
                tdm = float(td_rv_mod[i])
            r.trms = float(tr[k])
            r.rms_from_get_motion = float(rms[k])
            r.ane, r.anz = float(ane[k]), float(anz[k])
            r.arias_rv = (PI / (2.0 * 981.0) * r.amom0) if (run.iaorins == 1 and run.idva == 2) else 0.0 * r.amom0
            r.td_rv_mod = tdm
            r.pk_rms_cl_1, r.pk_rms_cl_2 = float(cl1[k]), float(cl2[k])
            r.zup_used = float(zup_used[k])
            r.pk_rms_cl_eq68 = float(cl68[k])
            r.pk_cl_eq68 = float(tdm * rms[k] * cl68[k])
            r.pk_cl_1, r.pk_cl_2 = float(tdm * rms[k] * cl1[k]), float(tdm * rms[k] * cl2[k])
            r.deltay_prime = float(dyp[k])
            r.anz_prime = float(anzp[k])
            if gt1[k]:
                r.pk_rms_dk_1, r.pk_rms_dk_2 = float(dk1[k]), float(dk2[k])
                r.pk_dk_2 = float(tdm * rms[k] * dk2[k])
            else:
                r.pk_rms_dk_1 = r.pk_rms_dk_2 = r.pk_dk_2 = YNULL
            r.na_dk80_eq2 = int(na[k])
            r.pk_rms_dk80_eq2 = float(pf[k])
            r.pk_dk80_eq2 = r.gmsim = float(tdm * rms[k] * pf[k])
            r.avib, r.avib_bj84, r.avib_lp99 = float(avib[i]), float(avib_bj[i]), float(avib_lp[i])
            for nm in ("ane_dur4n_trms", "anz_dur4n_trms", "anz_prime_dur4n_trms", "pk_rms_dk_1_dur4n_trms",
                       "pk_rms_dk_2_dur4n_trms", "pk_dk_2_dur4n_trms", "zup_used_dur4n_trms",
                       "pk_rms_cl_eq68_dur4n_trms", "pk_cl_eq68_dur4n_trms"):
                setattr(r, nm, YNULL)
            if dur4n_block:
                r.ane_dur4n_trms, r.anz_dur4n_trms, r.anz_prime_dur4n_trms = float(ane4[k]), float(anz4[k]), float(anzp4[k])
                r.pk_rms_dk_1_dur4n_trms, r.pk_rms_dk_2_dur4n_trms = float(dk14[k]), float(dk24[k])
                r.pk_dk_2_dur4n_trms = float(rms[k] * dk24[k])
                r.zup_used_dur4n_trms = float(zup4[k])
                r.pk_rms_cl_eq68_dur4n_trms = float(cl684[k])
                r.pk_cl_eq68_dur4n_trms = float(rms[k] * cl684[k])
            if run.iaorins == 1:  # avib is set only for oscillators
                r.avib = r.avib_bj84 = r.avib_lp99 = _NAN
            res[i] = r
    # other periods: the reference post-processing on the same moments (messages, ynull returns, infinities)
    for i in range(n):
        if res[i] is None:
            res[i] = _motion_ref(_run_i(run if rows is None else rows.runs[i], perosc[i]), float(perosc[i]), float(m0[i]),
                                 float(m1[i]), float(m2[i]), float(m4[i]), None, dur4n_block)
    return [common.merge(r) for r in res] if common is not None else res


# ------------------------------------------------------------------------------------------------------------
# drop-in for smsim.rv.gm_rv
_CACHE = {}
_CACHE_MAX = 256  # a QuadGrid holds about 0.3 MB; a table of tbl_rv_drvr needs one per magnitude and distance
_FP_FIELDS = {}  # per Params class: (names of scalar fields, names of array fields) that enter the fingerprint


def _fingerprint(run, fup):
    """Hashable summary of everything that changes the quadrature grid of a RunState.

    The grid holds the spectrum of the ground motion, not the instrument: for iaorins 1 and 2 the key leaves out iaorins, idva
    and the damping, so that PGA, PGV, PGD and the oscillator responses of one magnitude and distance share one grid. For
    iaorins 3 and 4 the grid depends on the instrument and its frequency and damping.
    """
    p = run.params
    names = _FP_FIELDS.get(p.__class__)
    if names is None:
        scal, arr = [], []
        for k, v in vars(p).items():
            if k in ("bt12wna", "bt12ena", "title"):
                continue
            (arr if isinstance(v, np.ndarray) else scal).append(k)
        names = _FP_FIELDS[p.__class__] = (tuple(scal), tuple(arr))
    d = vars(p)
    items = tuple(d[k] for k in names[0]) + tuple(d[k].tobytes() for k in names[1])
    sc, gs = run.scale, run.gs
    inst = (None, None, None) if run.iaorins in (1, 2) else (run.iaorins, run.idva, run.damp)
    return (items, run.amag, run.r, run.rmod, run.rrup, run.f_ff, sc.am0, sc.stress, sc.fa, sc.fb,
            sc.am0b_m0, gs.freq_indep_factor, float(fup), inst, run.iaorins in (1, 2))


def _cached_grid(run, fup):
    key = _fingerprint(replace(run, fosc=1.0), fup)
    g = _CACHE.get(key)
    if g is None:
        if len(_CACHE) >= _CACHE_MAX:
            _CACHE.pop(next(iter(_CACHE)))
        # the grid keeps a copy of the parameters: gm_rv changes r_ref and r1_dmb_gsprd of the live ones (gsprd options 1 and 2)
        g = _CACHE[key] = QuadGrid(replace(run, fosc=1.0, params=copy.copy(run.params)), fup)
    return g


def gm_rv_fast(run, fup, perosc=0.0, common=None, dur4n_block=False):
    """Drop-in for `smsim.rv.gm_rv`: peak motion by random-vibration theory with the fast quadrature (see module docstring).

    Same arguments and the same RvResult. The Gauss grid of a RunState is cached, so a driver that calls it for each period
    of one magnitude and distance pays for the grid once. dur4n_block=True runs the reference.
    """
    fosc = 1.0
    if run.iaorins == 2:
        with np.errstate(all="ignore"):
            fosc = float(np.float32(1.0) / np.float32(perosc))
    elif run.iaorins == 3:
        fosc = 0.5 * (1.0 / 1.0 + 1.0 / 0.75)
    idva = 0 if run.iaorins > 1 else run.idva
    r2 = replace(run, fosc=fosc, idva=idva)
    if not _fast_ok(r2, [float(np.float32(perosc))], float(run.damp), fup):
        return _gm_rv_ref(run, fup, perosc, common, dur4n_block)
    grid = _cached_grid(r2, fup)
    (res,) = motion_batch(r2, fup, [float(np.float32(perosc))], common, grid, dur4n_block=dur4n_block, copy_params=False)
    return res


def gm_rv_many_fast(run, fup, pers, common=None):
    """Drop-in for `smsim.rv.gm_rv_many`: the results for all periods of pers from one vectorised pass (see `motion_batch`)."""
    pers = [float(np.float32(x)) for x in pers]
    if not pers:
        return []
    return motion_batch(run, fup, pers, common, copy_params=False)


# ------------------------------------------------------------------------------------------------------------
@dataclass
class RvSpectra:
    """Output of rv_spectra. Arrays over periods unless noted."""

    periods: np.ndarray
    psv: np.ndarray  # pseudo-velocity (cm/s), DK80 eq. 2 peak
    sd: np.ndarray  # psv / omega (cm)
    psa: np.ndarray  # omega * psv (cm/s^2)
    pga: float
    pgv: float
    pgd: float
    arias: float
    oscillator: list  # RvResult per period
    pga_result: RvResult
    pgv_result: RvResult
    pgd_result: RvResult


def rv_spectra(p, amag, r, periods=(), damp=0.05, fup=None, rrup=0.0, rjb=None, h4rjb2rrup=0.0, common=None,
               h0=0.05, ngl=8):
    """PGA, PGV, PGD and the response spectrum of all periods for one magnitude and distance (what gm_rv_drvr tabulates).

    p: Params from read_params(file, tdflag=False). r: distance (km) as the params file expects it. fup: upper limit of the
    moment integrals (get_fup of the params if None). rrup = 0 as in gm_rv_drvr. Calls setup_run once per quantity,
    as the driver does, and evaluates the spectrum of all periods in one pass.
    """
    from ..rv import get_fup

    p = copy.copy(p)  # setup_run and the spectrum change r_ref and r1_dmb_gsprd of the Params (gsprd options 1 and 2)
    if fup is None:
        fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    periods = np.atleast_1d(np.asarray(periods, dtype=float))
    common = common if common is not None else RvCommon()
    out = {}
    for name, idva in (("pgd", 0), ("pgv", 1), ("pga", 2)):
        run = setup_run(p, amag, r, rjb=rjb, rrup=rrup, h4rjb2rrup=h4rjb2rrup, iaorins=1, idva=idva)
        (out[name],) = motion_batch(run, fup, [0.0], common, h0=h0, ngl=ngl, copy_params=False)
    osc = []
    if periods.size:
        run = setup_run(p, amag, r, rjb=rjb, rrup=rrup, h4rjb2rrup=h4rjb2rrup, iaorins=2, idva=0, damp=damp)
        per32 = periods.astype(F).astype(float)
        osc = motion_batch(run, fup, per32, common, h0=h0, ngl=ngl, copy_params=False)
    psv = np.array([o.gmsim for o in osc])
    w = TWOPI / periods if periods.size else periods
    return RvSpectra(periods, psv, psv / w if periods.size else psv, psv * w, out["pga"].gmsim, out["pgv"].gmsim,
                     out["pgd"].gmsim, out["pga"].arias_rv, osc, out["pga"], out["pgv"], out["pgd"])


def motion_from_moments_fast(run, perosc, amom0, amom1, amom2, amom4, common=None, dur4n_block=False):
    """The part of get_motion after the four moments (durations, extrema, rms, peak factors) for one period; float64.

    Same arguments and RvResult as `smsim.rv.motion_from_moments`. Used to test the code that follows the integration
    with the moments of the Fortran run.
    """
    r2 = _run_i(run, perosc)
    m = np.array([[amom0, amom1, amom2, amom4]], dtype=float)
    (res,) = _post(r2, np.array([float(perosc)]), float(run.damp), m, common, dur4n_block)
    return res
