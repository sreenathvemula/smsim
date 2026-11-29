"""Time-domain simulation in float64, batched over simulations (fast counterparts of acc_ts, gm_td and fs_td).

Method, as in `smsim.timedomain.acc_ts`: unit-variance Gaussian noise on samples nstart ... nstop, multiplied by the window,
transformed, divided by the square root of its mean squared amplitude, multiplied by the target Fourier amplitude
spectrum and transformed back. Differences from the reference:

* Everything is float64 and uses numpy's real FFT (`numpy.fft.rfft` and `irfft`), batched over simulations. The reference
  runs a float32 FFT written stage by stage (smsim.fft). The two series agree to about 1e-6 of the peak.
* The target spectrum is the same for all simulations of a run, so it is evaluated once (the reference evaluates it for
  every simulation). With gsprd option 1 or 2 it changes after the first simulation, because spect_amp changes COMMON
  variables there (see smsim.spectrum.gsprd_freq_side_effects). The code applies that change in the same way, so the
  spectrum of simulation 1 differs from that of simulations 2 ... as in the reference.
* The noise comes from `smsim.fast.rng.GaussStream`, which gives the Fortran sequence in bulk.
* The packed realft convention reduces to `acc = irfft(S) / dt` with `S_k = X_k * A(f_k) / sqrt(mean |X|^2)` for bins
  1 ... N/2 - 1 (`X = rfft` of the windowed noise, `A` the target spectrum), S_0 = 0 and the Nyquist bin scaled the same
  way. The reference factor 2 df cancels the realft inverse normalisation N/2 and leaves 1/dt.
* Response spectra use the exact Nigam-Jennings recurrence of `smsim.oscillator` (the acceleration is a straight line
  between samples), run in compiled code (numba) for all simulations and periods at once. Without numba the reference
  scipy filter runs per simulation and period.

Public API
    TdSim(p, run, grid, stream)              holds the window and the spectrum; .batch(n) gives n series (n, npw2)
    acc_ts_batch(p, run, grid, stream, n)    n simulated acceleration series at once, float64 (cm/s^2)
    gm_td_fast(p, run, grid, stream, per, damp, psvcalc, nacc_save, nsims) -> smsim.timedomain.GmTdResult
    a_ts_peaks(p, run, grid, stream, nsims)  peak acceleration of each simulation (what a_ts_drvr tabulates)
    peak_psv(acc, dt, per, damp)             pseudo-velocity omega * peak relative displacement, shape (nsims, nper)
    fs_td_fast(...)                          Fourier spectra of the series (fs_td without the file output)
    new_stream(p)                            GaussStream started from the seed of the params, as Rng(iseed_from_seed(p.seed))

Memory. A batch of B simulations holds about 4 float64 arrays of B * npw2 values. `max_bytes` (default 200 MB) sets B.
"""

import copy
import os
from dataclasses import replace

import numpy as np

from ..constants import PI, TWOPI
from ..path import const_am0_gsprd
from ..rng import iseed_from_seed
from ..spectrum import gsprd_freq_side_effects
from ..timedomain import GmTdResult
from .rng import GaussStream, HAVE_NUMBA, njit
from .spectrum import spect_amp_fast

try:
    from numba import prange
except ImportError:  # pragma: no cover
    prange = range

try:
    import scipy.fft as _sfft
except ImportError:  # pragma: no cover
    _sfft = None

DEFAULT_MAX_BYTES = 200e6
DEFAULT_WORKERS = min(8, os.cpu_count() or 1)  # threads of scipy.fft; numpy.fft is single-threaded


def new_stream(p, exact_crt_log=False):
    """GaussStream with the starting state of `Rng(iseed_from_seed(p.seed))`."""
    return GaussStream(iseed_from_seed(p.seed), exact_crt_log)


def _rfft(x, workers):
    if _sfft is not None and workers:
        return _sfft.rfft(x, axis=1, workers=workers)
    return np.fft.rfft(x, axis=1)


def _irfft(x, n, workers):
    if _sfft is not None and workers:
        return _sfft.irfft(x, n=n, axis=1, workers=workers)
    return np.fft.irfft(x, n=n, axis=1)


@njit(parallel=True, cache=True)
def _sumsq32(xf, out):
    """out[i] = sum of xf[i, 2:]**2 accumulated in float32 in index order (the REAL sum of avgsq_realft)."""
    n = xf.shape[1]
    for i in prange(xf.shape[0]):
        s = np.float32(0.0)
        for k in range(2, n):
            v = np.float32(xf[i, k])
            s = s + v * v
        out[i] = s


def _mean_square_amplitude(Xf, N, fortran_rounding):
    """Square root of the mean squared amplitude of bins 1 ... N/2 - 1 of each row, as float64 (avgsq_realft).

    Xf is the rfft output viewed as float64 (re, im interleaved). Fortran sums 131070 float32 squares in order, which
    rounds: for npw2 = 131072 the sum is low by 2.4e-5 relative, and the simulated series are high by 1.2e-5 (the same factor
    for every sample). fortran_rounding=True repeats that float32 sum on float32 copies of the float64 spectrum, which gives
    the Fortran factor to about 1e-7. False gives the float64 value.
    """
    nbin = N // 2 - 1
    if not fortran_rounding:
        return np.sqrt(np.einsum("ij,ij->i", Xf[:, 2:N], Xf[:, 2:N]) / nbin)
    tot = np.empty(Xf.shape[0], dtype=np.float32)
    if HAVE_NUMBA:
        _sumsq32(Xf[:, :N], tot)
    else:  # pragma: no cover
        for i in range(Xf.shape[0]):
            v = Xf[i, 2:N].astype(np.float32)
            tot[i] = np.cumsum(v * v, dtype=np.float32)[-1]
    return np.sqrt(tot / np.float32(nbin)).astype(float)


class TdSim:
    """Window, frequency grid and spectrum cache of one run; `batch(n)` returns n new series."""

    def __init__(self, p, run, grid, stream=None, max_bytes=DEFAULT_MAX_BYTES, workers=DEFAULT_WORKERS,
                 fortran_rounding=True, copy_params=True):
        # With gsprd option 1 or 2 the spectrum evaluation changes r1_dmb_gsprd and r_ref of the Params (the Fortran COMMON
        # block, see `smsim.spectrum.gsprd_freq_side_effects`). TdSim applies those changes to its own copy, so the Params
        # of the caller is not changed and a Params that a reference run has already changed is a valid input (it is the
        # state at which the next Fortran call would start). The program drop-ins (`copy_params=False`) change the
        # caller's Params as the reference routines do, because the next call of the program needs that state.
        if copy_params:
            p = copy.copy(p)
            run = replace(run, params=p)
        self.p, self.run, self.grid = p, run, grid
        self.fortran_rounding = fortran_rounding
        self.stream = stream if stream is not None else new_stream(p)
        self.max_bytes = max_bytes
        self.workers = workers
        self.dt = float(np.float32(p.dt))
        self.N = grid.npw2
        self.n = grid.nstop - grid.nstart + 1
        self.freq = np.arange(1, self.N // 2 + 1) / (self.N * self.dt)  # bins 1 ... N/2 (the last is Nyquist)
        self._window = self._make_window()
        self._spectra = {}

    # -- pieces ------------------------------------------------------------------------------------------
    def _make_window(self):
        p, g = self.p, self.grid
        n = self.n
        if p.indxwind == 0:
            i = np.arange(g.nstart, g.nstop + 1, dtype=float)
            w = np.ones(n)
            ramp = ~((i >= g.nstart + g.ntaper) & (i <= g.nstop - g.ntaper))
            if ramp.any():
                dum1 = (g.nstop + g.nstart) / 2.0
                dum2 = (g.nstop - g.nstart - g.ntaper) / 2.0
                arg = np.pi * (np.abs(i[ramp] - dum1) - dum2) / g.ntaper
                w[ramp] = 0.5 * (1.0 - np.sin(arg))
            return w
        # Sargoni and Hart window a (t/te)**b exp(-c t/te), peak 1 at t = eps_w te, eta_w at t = te
        eps, eta = float(np.float32(p.eps_w)), float(np.float32(p.eta_w))
        with np.errstate(all="ignore"):
            b = -eps * np.log(eta) / (1.0 + eps * (np.log(eps) - 1.0))
            c = b / eps
            a = (np.e / eps) ** b
            ratio = np.arange(n) * self.dt / g.te
            return a * ratio ** b * np.exp(-c * ratio)

    def _spectrum(self):
        """Target spectrum at bins 1 ... N/2 for the next simulation (const_am0_gsprd is recomputed as acc_ts does)."""
        p, run = self.p, self.run
        gs = const_am0_gsprd(p, run.scale.am0, run.amag, run.rmod, run.rrup)
        run.gs = gs  # const stays in COMMON after acc_ts: the run of the caller holds it (what fs_td and gm_td_drvr read afterwards)
        key = (gs.freq_indep_factor, p.r_ref, p.r1_dmb_gsprd)
        run1 = replace(run, iaorins=1, idva=2, gs=gs)
        if key not in self._spectra:
            self._spectra[key] = spect_amp_fast(self.freq, run1)
        gsprd_freq_side_effects(run1)  # spect_amp changes COMMON values for gsprd options 1 and 2
        return key, self._spectra[key]

    def batch_size(self):
        return max(1, int(self.max_bytes // (28 * self.N)))

    def _noise(self, nb):
        n = self.n
        if self.p.iran_type == 0:
            return self.stream.gasdev(nb * n).reshape(nb, n).astype(float)
        return self.stream.uniform(nb * n).reshape(nb, n).astype(float) - 0.5

    # -- series ------------------------------------------------------------------------------------------
    def batch(self, nb):
        """nb simulated acceleration series, float64, shape (nb, npw2), cm/s^2."""
        g, N = self.grid, self.N
        work = np.zeros((nb, N))
        work[:, g.nstart - 1:g.nstop] = self._noise(nb) * self._window
        X = _rfft(work, self.workers)  # (nb, N/2 + 1)
        del work
        Xf = X.view(np.float64)  # re, im interleaved: bins 1 ... N/2 - 1 are columns 2 ... N - 1
        sq = _mean_square_amplitude(Xf, N, self.fortran_rounding)
        # spectrum of each simulation (the first one can differ from the others, see the module docstring)
        keys, amps = [], []
        for _ in range(nb):
            k, a = self._spectrum()
            keys.append(k)
            amps.append(a)
        Xr = Xf.reshape(nb, N // 2 + 1, 2)
        start = 0
        while start < nb:
            stop = start
            while stop < nb and keys[stop] == keys[start]:
                stop += 1
            a = amps[start]
            Xr[start:stop, 1:-1, :] *= a[None, :-1, None]
            Xr[start:stop, -1, 0] *= a[-1]
            start = stop
        X[:, 0] = 0.0  # fine for acceleration, not for displacement
        acc = _irfft(X, N, self.workers)
        acc *= (1.0 / (self.dt * sq))[:, None]  # the division by sqrt(mean |X|^2) and the realft scaling 2 df N / 2 = 1 / dt
        return acc

    def batches(self, nsims):
        """Yield (first_index, series) for nsims simulations in batches that fit max_bytes."""
        b, done = self.batch_size(), 0
        while done < nsims:
            nb = min(b, nsims - done)
            yield done, self.batch(nb)
            done += nb


def acc_ts_batch(p, run, grid, stream, nsims, max_bytes=DEFAULT_MAX_BYTES, copy_params=True):
    """nsims simulated acceleration series, float64, shape (nsims, npw2). Replaces nsims calls of `acc_ts`.

    The generator `stream` is a GaussStream (new_stream(p) starts it as a_ts_drvr starts Rng). Series k of the result
    is series k of `acc_ts` for the same seed, to about 1e-6 of its peak. The whole array is held in memory.
    """
    sim = TdSim(p, run, grid, stream, max_bytes, copy_params=copy_params)
    out = np.empty((nsims, grid.npw2))
    for i0, acc in sim.batches(nsims):
        out[i0:i0 + acc.shape[0]] = acc
    return out


def a_ts_peaks(p, run, grid, stream, nsims, max_bytes=DEFAULT_MAX_BYTES, copy_params=True):
    """Peak absolute acceleration of each of nsims simulations (the pga column of a_ts_drvr), float64."""
    sim = TdSim(p, run, grid, stream, max_bytes, copy_params=copy_params)
    out = np.empty(nsims)
    for i0, acc in sim.batches(nsims):
        out[i0:i0 + acc.shape[0]] = np.maximum(acc.max(axis=1), -acc.min(axis=1))
    return out


# ------------------------------------------------------------------------------------------------------------
# Oscillator response: exact Nigam-Jennings recurrence for all simulations and periods
def _nj_coefficients(omega, damp, dt):
    """Matrix and forcing coefficients (a11 a12 a21 a22 b11 b12 b21 b22), one row per omega (as smsim.oscillator._coeffs)."""
    omega = np.atleast_1d(np.asarray(omega, dtype=float))
    with np.errstate(all="ignore"):
        d2 = np.sqrt(1.0 - damp * damp)
        bom = damp * omega
        omd = omega * d2
        om2 = omega * omega
        c1 = 1.0 / om2
        omt = omega * dt
        omdt = omd * dt
        c2 = 2.0 * damp / (om2 * omt)
        c3 = c1 + c2
        c4 = 1.0 / (omega * omt)
        ee = np.exp(-damp * omt)
        ss = np.sin(omdt) * ee
        cc = np.cos(omdt) * ee
        s1 = ss / omd
        s2 = s1 * bom
        s3 = s2 + cc
        s4 = c4 * (1.0 - s3)
        s5 = s1 * c4 + c2
        return np.stack([s3, s1, -om2 * s1, cc - s2, s3 * c3 - s5, -c2 * s3 + s5 - c1, -s1 + s4, -s4], axis=1)


@njit(parallel=True, cache=True)
def _peak_rd_kernel(acc, coef, out):
    """out[b, j] = max |y| over the states after samples 1 ... n - 1, four periods per job so that the recurrences overlap."""
    nb, n = acc.shape
    nper = coef.shape[0]
    nblk = (nper + 3) // 4
    for job in prange(nb * nblk):
        b = job // nblk
        j0 = (job % nblk) * 4
        c = np.empty((4, 8))
        for q in range(4):
            jj = min(j0 + q, nper - 1)
            for m in range(8):
                c[q, m] = coef[jj, m]
        y0 = y1 = y2 = y3 = 0.0
        v0 = v1 = v2 = v3 = 0.0
        p0 = p1 = p2 = p3 = 0.0
        a = acc[b]
        ap = a[0]
        for k in range(n - 1):
            an = a[k + 1]
            t = c[0, 0] * y0 + c[0, 1] * v0 + c[0, 4] * ap + c[0, 5] * an
            v0 = c[0, 2] * y0 + c[0, 3] * v0 + c[0, 6] * ap + c[0, 7] * an
            y0 = t
            t = c[1, 0] * y1 + c[1, 1] * v1 + c[1, 4] * ap + c[1, 5] * an
            v1 = c[1, 2] * y1 + c[1, 3] * v1 + c[1, 6] * ap + c[1, 7] * an
            y1 = t
            t = c[2, 0] * y2 + c[2, 1] * v2 + c[2, 4] * ap + c[2, 5] * an
            v2 = c[2, 2] * y2 + c[2, 3] * v2 + c[2, 6] * ap + c[2, 7] * an
            y2 = t
            t = c[3, 0] * y3 + c[3, 1] * v3 + c[3, 4] * ap + c[3, 5] * an
            v3 = c[3, 2] * y3 + c[3, 3] * v3 + c[3, 6] * ap + c[3, 7] * an
            y3 = t
            if abs(y0) > p0:
                p0 = abs(y0)
            if abs(y1) > p1:
                p1 = abs(y1)
            if abs(y2) > p2:
                p2 = abs(y2)
            if abs(y3) > p3:
                p3 = abs(y3)
            ap = an
        if j0 < nper:
            out[b, j0] = p0
        if j0 + 1 < nper:
            out[b, j0 + 1] = p1
        if j0 + 2 < nper:
            out[b, j0 + 2] = p2
        if j0 + 3 < nper:
            out[b, j0 + 3] = p3


def peak_rd(acc, dt, omega, damp):
    """Peak relative displacement (cm) of oscillators with angular frequencies omega for each series of acc, shape (nsims, nper).

    acc (nsims, n) in cm/s^2 at spacing dt. The oscillator starts at rest and the peak is taken over the states after
    samples 1 ... n - 1, as `smsim.oscillator.rdrvaa` does.
    """
    acc = np.atleast_2d(np.ascontiguousarray(acc, dtype=float))
    omega = np.atleast_1d(np.asarray(omega, dtype=float))
    out = np.empty((acc.shape[0], omega.size))
    if HAVE_NUMBA:
        _peak_rd_kernel(acc, np.ascontiguousarray(_nj_coefficients(omega, damp, dt)), out)
    else:  # pragma: no cover
        from ..oscillator import rdrvaa

        for i, a in enumerate(acc):
            for j, w in enumerate(omega):
                out[i, j] = rdrvaa(a, w, damp, dt)[0]
    return out


def peak_psv(acc, dt, per, damp):
    """Pseudo-velocity omega * peak relative displacement (cm/s), shape (nsims, nper), per in s."""
    omega = TWOPI / np.asarray(per, dtype=float)
    return peak_rd(acc, dt, omega, damp) * omega


# ------------------------------------------------------------------------------------------------------------
def _trapezoid_cumulative(y, dt):
    """Running trapezoidal integral along axis 1 with value 0 at the first sample (acc2vd without trend removal)."""
    out = np.zeros_like(y)
    np.cumsum((y[:, :-1] + y[:, 1:]) * (0.5 * dt), axis=1, out=out[:, 1:])
    return out


def _locate_rows(asq, x):
    """Per row the 0-based lower knot index of x in the ascending row (smsim.util.locate for a sorted table)."""
    n = asq.shape[1]
    j = np.empty(asq.shape[0], dtype=np.int64)
    for i in range(asq.shape[0]):
        k = int(np.searchsorted(asq[i], x[i], side="right")) - 1
        if x[i] == asq[i, 0]:
            k = 0
        elif x[i] == asq[i, -1]:
            k = n - 2
        j[i] = k
    return j


@njit(cache=True)
def _locate_sorted(a, x):
    """0-based lower knot index of x in the ascending array a (smsim.util.locate for a sorted table)."""
    k = np.searchsorted(a, x, side="right") - 1
    if x == a[0]:
        k = 0
    elif x == a[-1]:
        k = a.shape[0] - 2
    return k


@njit(parallel=True, cache=True)
def _measures_kernel(acc, dt, pga, pgv, pgd, asq_total, j05, j75, j95):
    """Peak acceleration, velocity and displacement, the integral of acc**2 and the indices of 5, 75 and 95 percent of it.

    One pass per series (in parallel over the series) replaces the cumulative sums of `_trapezoid_cumulative` and of the
    Arias integral, which make several passes over arrays of npw2 values. The operations and their order are those of the
    numpy code, so the results are equal to it.
    """
    nb, n = acc.shape
    h = 0.5 * dt
    c3 = dt / 3.0
    for b in prange(nb):
        a = acc[b]
        v = 0.0
        d = 0.0
        pa = abs(a[0])
        pv = 0.0
        pd = 0.0
        s = 0.0
        asq = np.empty(n)
        asq[0] = 0.0
        for k in range(1, n):
            a0 = a[k - 1]
            a1 = a[k]
            vn = v + (a0 + a1) * h
            d = d + (v + vn) * h
            v = vn
            if abs(a1) > pa:
                pa = abs(a1)
            if abs(v) > pv:
                pv = abs(v)
            if abs(d) > pd:
                pd = abs(d)
            s = s + (a0 * a0 + a0 * a1 + a1 * a1) * c3
            asq[k] = s
        pga[b] = pa
        pgv[b] = pv
        pgd[b] = pd
        asq_total[b] = s
        j05[b] = _locate_sorted(asq, 0.05 * s)
        j75[b] = _locate_sorted(asq, 0.75 * s)
        j95[b] = _locate_sorted(asq, 0.95 * s)


def _avg_std(x, itype):
    """Mean and sample standard deviation (itype 1) or geometric mean and factor (itype 2) over axis 0 (smsim.util.avg_std)."""
    x = np.asarray(x, dtype=float)
    n = x.shape[0]
    with np.errstate(all="ignore"):
        v = x if itype == 1 else np.log10(x)
        avg = v.mean(axis=0)
        sd = v.std(axis=0, ddof=1) if n > 1 else np.zeros_like(avg)
        if itype == 1:
            return avg, sd
        return 10.0 ** avg, 10.0 ** sd


def gm_td_fast(p, run, grid, stream, per=(), damp=0.05, psvcalc=True, nacc_save=1, nsims=None, max_bytes=DEFAULT_MAX_BYTES,
               copy_params=True):
    """Ground-motion measures from nsims time-domain simulations. Fast counterpart of `smsim.timedomain.gm_td`.

    Returns the same GmTdResult: means and standard deviations of PGA, PGV, PGD, Arias intensity, the 5-75 and 5-95
    percent durations and the pseudo-velocity at each period of per (s), over the simulations. The arrays are float64.
    stream: GaussStream from new_stream(p). The SD_sims.out file is not written (use result.psv4 / omega).
    """
    nsims = p.nsims if nsims is None else nsims
    per = np.asarray(per, dtype=float)
    nper = per.size
    dt = float(np.float32(p.dt))
    sim = TdSim(p, run, grid, stream, max_bytes, copy_params=copy_params)
    pga, pgv, pgd, asq4, d75, d95 = (np.zeros(nsims) for _ in range(6))
    psv4 = np.zeros((nsims, nper))
    saved = None
    for i0, acc in sim.batches(nsims):
        nb = acc.shape[0]
        sl = slice(i0, i0 + nb)
        if HAVE_NUMBA:
            j05, j75, j95 = (np.empty(nb, dtype=np.int64) for _ in range(3))
            _measures_kernel(np.ascontiguousarray(acc), dt, pga[sl], pgv[sl], pgd[sl], asq4[sl], j05, j75, j95)
            vel = None
        else:  # pragma: no cover  (without numba: whole-array numpy operations)
            vel = _trapezoid_cumulative(acc, dt)
            dis = _trapezoid_cumulative(vel, dt)
            pga[sl] = np.abs(acc).max(axis=1)
            pgv[sl] = np.abs(vel).max(axis=1)
            pgd[sl] = np.abs(dis).max(axis=1)
            del dis
            a1, a2 = acc[:, :-1], acc[:, 1:]
            asq = np.zeros_like(acc)
            np.cumsum((a1 * a1 + a1 * a2 + a2 * a2) * (dt / 3.0), axis=1, out=asq[:, 1:])
            amax = asq[:, -1]
            asq4[sl] = amax
            j05 = _locate_rows(asq, 0.05 * amax)
            j75 = _locate_rows(asq, 0.75 * amax)
            j95 = _locate_rows(asq, 0.95 * amax)
        d75[sl] = (j75 - j05) * dt
        d95[sl] = (j95 - j05) * dt
        if i0 < nacc_save <= i0 + nb:
            k = nacc_save - 1 - i0
            vk = _trapezoid_cumulative(acc[k:k + 1], dt) if vel is None else vel[k:k + 1]
            saved = (acc[k].copy(), vk[0].copy(), _trapezoid_cumulative(vk, dt)[0])
        if psvcalc and nper:
            psv4[sl] = peak_psv(acc, dt, per, damp)
    series = dict(pga=pga, pgv=pgv, pgd=pgd, asq=asq4, d75=d75, d95=d95)
    am = {k: _avg_std(v, 1) for k, v in series.items()}
    gm = {k: _avg_std(v, 2) for k, v in series.items()}
    if nper:
        psv, psv_sd = _avg_std(psv4, 1)
        psvg, psvg_f = _avg_std(psv4, 2)
    else:
        psv = psv_sd = psvg = psvg_f = np.zeros(0)
    fctr = PI / (2.0 * 981.0)  # Arias intensity: pi / (2 g), g in cm/s^2
    acc_save, vel_save, dis_save = saved if saved is not None else (None, None, None)
    return GmTdResult(
        psv, psv_sd, psvg, psvg_f,
        float(am["pga"][0]), float(am["pga"][1]), float(am["pgv"][0]), float(am["pgv"][1]),
        float(am["pgd"][0]), float(am["pgd"][1]),
        float(fctr * am["asq"][0]), float(fctr * am["asq"][1]),
        float(gm["pga"][0]), float(gm["pga"][1]), float(gm["pgv"][0]), float(gm["pgv"][1]),
        float(gm["pgd"][0]), float(gm["pgd"][1]),
        float(fctr * gm["asq"][0]), float(fctr * gm["asq"][1]),
        float(am["d75"][0]), float(gm["d75"][0]), float(am["d95"][0]), float(gm["d95"][0]),
        acc_save, vel_save, dis_save, psv4)


def fs_td_fast(p, run, grid, stream, nsims=None, max_bytes=DEFAULT_MAX_BYTES, copy_params=True):
    """Fourier amplitude spectra of nsims simulated series, as `fs_td` forms them (without file output).

    Returns (freq, fas_last, fas_avg, fas_sqavg, fas_log_avg): the frequencies k / (npw2 dt) for bins 0 ... npw2/2 - 1,
    the spectrum dt * |FFT| of the last simulation, the arithmetic mean E(fas), sqrt(E(fas^2)) and 10**E(log10 fas)
    over the simulations. The last is -999 where fas = 0 (f = 0).
    """
    nsims = p.nsims if nsims is None else nsims
    dt = float(np.float32(p.dt))
    N = grid.npw2
    sim = TdSim(p, run, grid, stream, max_bytes, copy_params=copy_params)
    s1 = np.zeros(N // 2)
    s2 = np.zeros(N // 2)
    s3 = np.zeros(N // 2)
    last = None
    with np.errstate(all="ignore"):
        for _, acc in sim.batches(nsims):
            fas = dt * np.abs(np.fft.rfft(acc, axis=1))[:, :N // 2]
            s1 += fas.sum(axis=0)
            s2 += (fas * fas).sum(axis=0)
            s3 += np.log10(fas).sum(axis=0)
            last = fas[-1]
        freq = np.arange(N // 2) / (N * dt)
        logavg = 10.0 ** (s3 / nsims)
    logavg[0] = -999.0
    return freq, last, s1 / nsims, np.sqrt(s2 / nsims), logavg
