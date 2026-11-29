"""Fast versions of the parts of the example programs that are not gm_rv, gm_td or acc_ts.

Each function has the arguments and the result of the reference function that `smsim.fast.drivers.use_fast` replaces:

    smsimfas_fast            smsim.spectrum.smsimfas (fas_drvr, fmrsk_loop_fas_drvr)
    write_fas_block_fast     write_fas_block of fmrsk_loop_fas_drvr (all frequencies of one magnitude and distance)
    fs_td_compat             smsim.fs_td.fs_td (fas_td_drvr): the simulations in batches, the Fourier-spectra file
    write_avd_series_fast    smsim.driver_io.write_avd_series (the saved acc, vel, dis series)
"""

import math
from dataclasses import replace
from pathlib import Path

import numpy as np

from ..constants import PI, TWOPI
from ..driver_io import index_last_dot, is_blank4, mag_dist_name
from ..fortran_io import at_col
from ..fs_td import FsTdResult, fs_td as _fs_td_exact
from ..path import const_am0_gsprd, q
from ..spectrum import gsprd_freq_side_effects
from ..util import trim_text
from .fmt import ffmt_table
from .spectrum import spect_amp_fast
from .td import DEFAULT_MAX_BYTES, TdSim, _trapezoid_cumulative, new_stream, peak_psv

_F = np.float32
_EPS32 = 2.0 ** -24  # half the float32 unit round-off
# fs_td_compat runs the exact code when the expected number of bins that Fortran's float32 transform returns as exactly zero reaches
# this value (see the comment in fs_td_compat)
_ZERO_BIN_RISK = 1.0e-3


def smsimfas_fast(freq, run):
    """Fourier amplitude spectrum on a frequency array in float64 (drop-in for `smsim.spectrum.smsimfas`)."""
    return spect_amp_fast(np.asarray(freq, dtype=float), run)


# ------------------------------------------------------------------------------------------------ fmrsk_loop_fas_drvr
_ROW = ("(1x,es11.4, 1x,es11.4, 1x,f6.3, 1x,f8.3, 1x,f5.2, 1x,f8.3, 1x,f7.2, 1x,f8.3, 1x,f6.4, 8x,i2, 1x,es12.5, "
        "1x,es14.7, 1x,es14.7, 1x,es13.6, 1x,es11.4, 1x,es11.4, 1x,es11.4)")


def write_fas_block_fast(nu_col, p, run, freqs, rjb, h4, rrup):
    """Compute_Write_FAS for all frequencies at once: spectrum, Q and spreading as arrays, the lines as whole columns."""
    freq = np.array([float(x) for x in freqs])
    n = freq.size
    if n == 0:
        return
    f32 = lambda x: np.asarray(x, dtype=np.float64).astype(_F).astype(np.float64)  # noqa: E731
    with np.errstate(all="ignore"):
        # Compute_Write_FAS runs const_am0_gsprd with the r_ref that COMMON holds, and the spectrum then sets r_ref = 1 (gsprd option 2):
        # the first line has the constant of the r_ref of the params file, every later line that of r_ref = 1 (as the example's
        # compute_write_fas does, line by line)
        run_first = replace(run, gs=const_am0_gsprd(p, run.scale.am0, run.amag, run.rmod, run.rrup))
        fds = np.empty(n)
        fds[:1] = spect_amp_fast(freq[:1], run_first)
        gsprd_freq_side_effects(run_first)
        if n > 1:
            run_rest = replace(run, gs=const_am0_gsprd(p, run.scale.am0, run.amag, run.rmod, run.rrup))
            fds[1:] = spect_amp_fast(freq[1:], run_rest)
            gsprd_freq_side_effects(run_rest)
        fds = f32(fds)
        fas = f32(f32(TWOPI * freq) ** 2 * fds)
        per4 = np.where(freq == 0.0, 9999.0, f32(1.0 / np.where(freq == 0.0, 1.0, freq)))
        pos = freq > 0.0
        fpos = np.where(pos, freq, 1.0)
        q4 = np.where(pos, f32(q(fpos, p, run.amag)), -999.0)
        gq = np.where(pos, f32(run.gs.gsprd) * f32(np.exp(-f32(f32(PI) * freq * f32(run.rmod)) / (f32(q4) * f32(p.c_q)))),
                      -999.0)
    stress = run.scale.stress if p.numsource in (1, 2, 11, 12, 13) else 0.0
    full = lambda v: np.full(n, v)  # noqa: E731
    cols = [freq, per4, full(run.amag), full(rjb), full(h4), full(rrup), full(run.f_ff), full(run.rmod), full(p.akappa),
            full(p.numsource), full(stress), fds, fas, f32(fas / 981.0), full(run.gs.gsprd), q4, gq]
    cols[9] = cols[9].astype(int)
    nu_col.write(ffmt_table(_ROW, cols))


# ------------------------------------------------------------------------------------------------ series file
_SERIES_ROW = "(1x,f11.6, 1x,es11.4, 1x,es11.4, 1x,es11.4)"


def write_avd_series_fast(fh, acc, vel, dis, npw2, dt):
    """The saved time series with whole columns formatted at once (same text as `smsim.driver_io.write_avd_series`)."""
    fh.write(at_col(at_col(at_col(at_col("", 12, "T"), 24, "A"), 36, "V"), 48, "D") + "\n")
    t = np.arange(npw2, dtype=_F) * _F(dt)
    fh.write(ffmt_table(_SERIES_ROW, [t, np.asarray(acc)[:npw2], np.asarray(vel)[:npw2], np.asarray(dis)[:npw2]]) + "\n")


# ------------------------------------------------------------------------------------------------ fas_td_drvr
_FS_ROW = ("(1x,f4.2, 1x,f6.2, 1x,f6.2, 1x,f6.2, 1x,es11.4, 1x,es11.4, 1x,es11.4, 1x,es11.4, 1x,es11.4, 1x,es11.4, "
           "1x,es11.4, 2x,es11.4)")
_FS_HEAD = ("    M      r   f_ff   rmod    freq(hz)   period(s)   model_fas     lastfas "
            "E(fa^2)^1/2 E(fa)       E(^2)/E 10^E(log fa)")


def fs_td_compat(p, run, grid, per=(), damp=0.05, psvcalc=True, nacc_save=0, nsims=None, f_params="", con=None,
                 workdir=".", max_bytes=DEFAULT_MAX_BYTES):
    """Drop-in for `smsim.fs_td.fs_td`: nsims simulations in batches, the spectra file, the means (float64 arrays).

    Same arguments, prompt, file and FsTdResult as the reference (see smsim/fs_td.py). The spectrum of a series is
    dt |rfft(acc)| for bins 0 ... npw2/2 - 1 (the reference forms it with FORK, which carries the factor 1/sqrt(npw2)). The
    random numbers start from the seed of the params file in every call, as in the reference.
    """
    nsims = p.nsims if nsims is None else nsims
    N = grid.npw2
    dt32 = _F(p.dt)
    dt = float(dt32)
    per = np.asarray(per, dtype=_F)
    nper = per.size
    nnyq = N // 2 + 1
    nfreqdb = nnyq - 1
    # The simulations run on a copy of the Params. Fortran stops the program ("fas_td_cabs <= 0") when its float32 transform returns
    # a bin of the series as exactly zero. A bin with a model amplitude near the rounding noise of the float32 series
    # (about dt 2^-24 sqrt(npw2) rms(acc)) is a random, quantised number that is zero with a probability of the order of
    # (noise / amplitude)^2, which a float64 transform cannot reproduce. When the sum over the bins of that ratio squared reaches
    # _ZERO_BIN_RISK the exact code (the float32 port, which stops where Fortran does) runs from the unchanged Params.
    sim = TdSim(p, run, grid, new_stream(p), max_bytes, copy_params=True)
    sig = 0.0
    s_avg = np.zeros(nfreqdb)
    s_sq = np.zeros(nfreqdb)
    s_log = np.zeros(nfreqdb)
    pga, pgv, pgd, asq4 = (np.zeros(nsims) for _ in range(4))
    psv4 = np.zeros((nsims, nper))
    saved = None
    cabs = None
    omega_per = per.astype(float)
    for i0, acc in sim.batches(nsims):
        nb = acc.shape[0]
        sl = slice(i0, i0 + nb)
        with np.errstate(all="ignore"):
            fas = dt * np.abs(np.fft.rfft(acc, axis=1))
            sig = max(sig, float((dt * _EPS32 * np.sqrt(N) * np.sqrt((acc ** 2).mean(axis=1))).max()))
            s_avg += fas[:, :nfreqdb].sum(axis=0)
            s_sq += (fas[:, :nfreqdb] ** 2).sum(axis=0)
            if np.any(fas[:, 1:nfreqdb] <= 0.0):
                raise RuntimeError("ERROR IN FS_TD: fas_td_cabs <= 0")
            s_log[1:] += np.log10(fas[:, 1:nfreqdb]).sum(axis=0)
        cabs = fas[-1]
        vel = _trapezoid_cumulative(acc, dt)
        dis = _trapezoid_cumulative(vel, dt)
        pga[sl] = np.abs(acc).max(axis=1)
        pgv[sl] = np.abs(vel).max(axis=1)
        pgd[sl] = np.abs(dis).max(axis=1)
        a1, a2 = acc[:, :-1], acc[:, 1:]
        asq = np.cumsum((a1 * a1 + a1 * a2 + a2 * a2) * (dt / 3.0), axis=1)
        asq4[sl] = asq[:, -1]
        if i0 < nacc_save <= i0 + nb:
            k = nacc_save - 1 - i0
            saved = (acc[k].copy(), vel[k].copy(), dis[k].copy())
        if psvcalc and nper:
            psv4[sl] = peak_psv(acc, dt, omega_per, damp)

    with np.errstate(all="ignore"):
        risk = float(((sig / (s_avg[1:nfreqdb] / nsims)) ** 2).sum()) if nfreqdb > 1 else 0.0
    if not risk < _ZERO_BIN_RISK:
        return _fs_td_exact(p, run, grid, per, damp, psvcalc, nacc_save, nsims, f_params, con, workdir)
    for name in ("r_ref", "r1_dmb_gsprd"):  # the changes that gsprd options 1 and 2 leave in COMMON
        setattr(p, name, getattr(sim.p, name))
    run.gs = sim.run.gs  # const of the last series stays in COMMON: the model spectrum below and the driver's printout use it

    # Fourier-spectra column file
    wd = Path(workdir)
    f_params = trim_text(f_params)
    indexp = index_last_dot(f_params, 1)
    f_suggest = mag_dist_name(f_params, indexp, ".mxxxxr00000_fs.td.col", _F(run.amag), float(_F(run.rmod)),
                              [(10.0, 9, 11, 3, 1), (100.0, 8, 11, 4, 1), (None, 7, 11, 5, 1)])
    if con is not None:
        con.prompt(" Enter name of column file to contain Fourier spectra (cr = " + f_suggest + "):")
        name = con.read_line()[:220]
    else:
        name = ""
    f_fas_td = f_suggest if is_blank4(name) else trim_text(name)
    df = _F(1.0) / (_F(N) * dt32)
    freq = (np.arange(nnyq, dtype=_F) * df).astype(_F)
    fk = freq[:nfreqdb].astype(float)
    model = np.asarray(spect_amp_fast(fk, run))
    n = float(nsims)
    with np.errstate(all="ignore"):
        avg = s_avg / n
        sqavg = np.sqrt(s_sq / n)
        ratio = np.where(avg != 0.0, sqavg / np.where(avg != 0.0, avg, 1.0), -1.0)
        lg = 10.0 ** (s_log / n)
        lg[0] = -999.0
        per4 = np.where(fk == 0.0, 9999.9, _F(1.0) / np.where(fk == 0.0, 1.0, fk).astype(_F))
    full = lambda v: np.full(nfreqdb, v)  # noqa: E731
    cols = [full(float(_F(run.amag))), full(float(_F(run.r))), full(float(_F(run.f_ff))), full(float(_F(run.rmod))), fk,
            per4, model, cabs[:nfreqdb], sqavg, avg, ratio, lg]
    text = " Program file: FAS_TD_DRVR\n Parameter file: " + f_params + "\n" + _FS_HEAD + "\n" + ffmt_table(_FS_ROW, cols)
    (wd / f_fas_td).write_text(text + "\n")

    def mean_std(x):
        return float(x.mean()), (float(x.std(ddof=1)) if nsims > 1 else 0.0)

    pgasim, pgasim_std = mean_std(pga)
    pgvsim, pgvsim_std = mean_std(pgv)
    pgdsim, pgdsim_std = mean_std(pgd)
    asq_m, asq_s = mean_std(asq4)
    fctr = PI / (2.0 * 981.0)
    if psvcalc and nper:
        psvsim = psv4.mean(axis=0)
        psvsim_std = psv4.std(axis=0, ddof=1) if nsims > 1 else np.zeros(nper)
    else:
        psvsim = psvsim_std = np.zeros(nper)
    acc_save, vel_save, dis_save = saved if saved is not None else (None, None, None)
    return FsTdResult(psvsim, psvsim_std, pgasim, pgasim_std, pgvsim, pgvsim_std, pgdsim, pgdsim_std, fctr * asq_m,
                      fctr * asq_s, acc_save, vel_save, dis_save, freq, cabs, avg, sqavg, lg, f_fas_td)
