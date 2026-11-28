"""Fourier spectra and ground-motion measures from time-domain simulations (port of fs_td.for).

Public API
    fs_td(p, run, grid, per, damp, psvcalc, nacc_save, nsims, f_params, con, workdir) -> FsTdResult
    fas_td_lines(...)   the lines of the column file of Fourier spectra (used by fs_td)

fs_td is gm_td with three differences. It makes nsims accelerograms (acc_ts) and for each one takes the
Fourier amplitude spectrum with FORK (fas = dt * sqrt(npw2) * abs(fork(acc, -1)), bins 0 ... npw2/2 - 1, the
Nyquist bin is not used). It averages those spectra as E(fas), sqrt(E(fas^2)) and 10**E(log10 fas), and writes
them with the model spectrum to a column file whose name it asks for on standard input AFTER the simulations
(the prompt and the write are in this subroutine, so fs_td here takes the Console and the working folder).
And it averages arithmetically only: the standard deviation uses sums of squares in double precision,
sqrt(n/(n-1) (sum x^2 / n - mean^2)), not avg_std. The pseudo-velocity comes from rd_calc, not rs_calc.

Fortran details kept. The random generator is started again from the seed of the params file on every call.
spect_amp in the model column is evaluated with iaorins = 1 and idva = 2, the values acc_ts leaves in
COMMON, so it is the acceleration spectrum. asqint_std is set only if nsims > 1; for nsims = 1 the Fortran
variable is uninitialised, and this port uses 0 (gfortran gave 0).
A zero Fourier amplitude at a bin above the first stops the program (RuntimeError here).
"""

from dataclasses import dataclass

import numpy as np

from .constants import PI, TWOPI
from .fortran_io import es_, f_, f32
from .driver_io import index_last_dot, is_blank4, mag_dist_name
from .util import trim_text
from .fft import fork
from .oscillator import rd_calc
from .rng import Rng, iseed_from_seed
from .spectrum import spect_amp
from .timedomain import acc2vd, acc_ts, accsqint
from .util import mnmax

_f32 = np.float32


@dataclass
class FsTdResult:
    psvsim: np.ndarray
    psvsim_std: np.ndarray
    pgasim: float
    pgasim_std: float
    pgvsim: float
    pgvsim_std: float
    pgdsim: float
    pgdsim_std: float
    arias: float
    arias_std: float
    acc_save: np.ndarray
    vel_save: np.ndarray
    dis_save: np.ndarray
    fas_td_freq: np.ndarray  # nnyq values, f = k / (npw2 dt)
    fas_td_cabs: np.ndarray  # spectrum of the last simulation (nnyq)
    fas_td_cabs_avg: np.ndarray  # E(fas), first nnyq - 1 bins
    fas_td_cabs_sqavg: np.ndarray  # sqrt(E(fas^2))
    fas_td_log_fas_avg: np.ndarray  # 10**E(log10 fas), -999 at f = 0
    f_fas_td: str = ""  # name of the column file


def fs_td(p, run, grid, per=(), damp=0.05, psvcalc=True, nacc_save=0, nsims=None, f_params="",
          con=None, workdir="."):
    """Run nsims simulations, ask for the file name through con, write the spectra file, return the means.

    p Params, run RunState for the M and R (iaorins 1, idva 2 for the model spectrum), grid TdGrid.
    per periods (s) for the response spectra, used if psvcalc. f_params is the params file name (it forms
    the suggested file name). Ports fs_td.
    """
    from pathlib import Path
    nsims = p.nsims if nsims is None else nsims
    npw2 = grid.npw2
    dt = _f32(p.dt)
    per = np.asarray(per, dtype=_f32)
    nper = per.size
    rng = Rng(iseed_from_seed(p.seed))
    nnyq = npw2 // 2 + 1
    nfreqdb = nnyq - 1
    avgpsv = np.zeros(nper, dtype=_f32)
    psvcumsq = np.zeros(nper)  # double precision in Fortran
    avgpga = avgpgv = avgpgd = avgasqint = _f32(0.0)
    pgacumsq = pgvcumsq = pgdcumsq = asqintcumsq = 0.0
    cabs_avg = np.zeros(nnyq, dtype=_f32)
    cabs_sqavg = np.zeros(nnyq, dtype=_f32)
    log_avg = np.zeros(nnyq, dtype=_f32)
    df = _f32(1.0) / (_f32(npw2) * dt)
    fas_td_freq = (np.arange(nnyq, dtype=_f32) * df).astype(_f32)  # f = (i-1)*df, REAL
    fas_td_fact = dt * np.sqrt(_f32(npw2))
    omega = _f32(TWOPI) / per if nper else per
    acc_save = vel_save = dis_save = None
    cabs = None
    for isim in range(1, nsims + 1):
        acc = acc_ts(p, run, grid, rng)
        work = fork(acc.astype(np.complex64), -1.0)
        cabs = (fas_td_fact * np.abs(work[:nnyq])).astype(_f32)
        cabs_avg[:nfreqdb] += cabs[:nfreqdb]
        cabs_sqavg[:nfreqdb] += (cabs[:nfreqdb] * cabs[:nfreqdb]).astype(_f32)
        log_avg[0] = _f32(-999.0)
        if np.any(cabs[1:nfreqdb] <= 0.0):
            raise RuntimeError("ERROR IN FS_TD: fas_td_cabs <= 0")
        log_avg[1:nfreqdb] += np.log10(cabs[1:nfreqdb]).astype(_f32)
        # (the Fortran adds sequentially bin by bin, so each bin sums its own values in the same order)
        _, vel, dis = acc2vd(acc, dt, False, 0.0, 0.0)
        asq, _ = accsqint(acc, dt, False)
        if isim == nacc_save:
            acc_save, vel_save, dis_save = acc.copy(), vel.copy(), dis.copy()
        pk = []
        for s in (acc, vel, dis):
            lo, hi = mnmax(s)
            pk.append(max(abs(lo), abs(hi)))
        pga, pgv, pgd = (_f32(v) for v in pk)
        asqint = asq[-1]
        avgpga += pga
        avgpgv += pgv
        avgpgd += pgd
        avgasqint += asqint
        pgacumsq += float(pga * pga)
        pgvcumsq += float(pgv * pgv)
        pgdcumsq += float(pgd * pgd)
        asqintcumsq += float(asqint * asqint)
        if psvcalc:
            for i in range(nper):
                rd = _f32(rd_calc(acc, omega[i], damp, dt, 0.0, 0.0))
                psv = omega[i] * rd
                avgpsv[i] += psv
                psvcumsq[i] += float(psv * psv)

    # Column file of Fourier spectra (the same prompt and write as in fs_td)
    wd = Path(workdir)
    f_params = trim_text(f_params)
    indexp = index_last_dot(f_params, 1)
    f_suggest = mag_dist_name(f_params, indexp, ".mxxxxr00000_fs.td.col", _f32(run.amag), f32(run.rmod),
                              [(10.0, 9, 11, 3, 1), (100.0, 8, 11, 4, 1), (None, 7, 11, 5, 1)])
    if con is not None:
        con.prompt(" Enter name of column file to contain Fourier spectra (cr = " + f_suggest + "):")
        name = con.read_line()[:220]
    else:
        name = ""
    f_fas_td = f_suggest if is_blank4(name) else trim_text(name)
    freq_model = np.asarray(spect_amp(fas_td_freq[:nfreqdb].astype(float), run))
    rows = []
    amag, r, f_ff, rmod = _f32(run.amag), _f32(run.r), f32(run.f_ff), f32(run.rmod)
    n = _f32(nsims)
    for k in range(nfreqdb):
        avg = _f32(cabs_avg[k] / n)
        sqavg = np.sqrt(_f32(cabs_sqavg[k] / n))
        ratio = _f32(-1.0)
        if avg != 0.0:
            ratio = _f32(sqavg / avg)
        if k == 0:
            lg = _f32(-999.0)
        else:
            lg = _f32(10.0) ** _f32(log_avg[k] / n)
        cabs_avg[k], cabs_sqavg[k], log_avg[k] = avg, sqavg, lg
        fk = fas_td_freq[k]
        per4output = _f32(9999.9) if fk == 0.0 else _f32(1.0) / fk
        rows.append((fk, per4output, freq_model[k], cabs[k], sqavg, avg, ratio, lg))
    lines = [" Program file: FAS_TD_DRVR", " Parameter file: " + f_params,
             "    M      r   f_ff   rmod    freq(hz)   period(s)   model_fas     lastfas "
             "E(fa^2)^1/2 E(fa)       E(^2)/E 10^E(log fa)"]
    for fk, p4, mod, last, sq, av, ra, lg in rows:
        lines.append(" " + f_(4, 2, amag) + " " + f_(6, 2, r) + " " + f_(6, 2, f_ff) + " " + f_(6, 2, rmod) + " "
                     + es_(11, 4, fk) + " " + es_(11, 4, p4) + " " + es_(11, 4, mod) + " " + es_(11, 4, last)
                     + " " + es_(11, 4, sq) + " " + es_(11, 4, av) + " " + es_(11, 4, ra) + "  " + es_(11, 4, lg))
    (wd / f_fas_td).write_text("\n".join(lines) + "\n")

    # Averages
    pgasim, pgvsim, pgdsim = (_f32(v / n) for v in (avgpga, avgpgv, avgpgd))
    asqint = _f32(avgasqint / n)
    psvsim = (avgpsv / n).astype(_f32) if psvcalc else np.zeros(nper, dtype=_f32)
    pgasim_std = pgvsim_std = pgdsim_std = _f32(0.0)
    asqint_std = _f32(0.0)
    psvsim_std = np.zeros(nper, dtype=_f32)
    if nsims > 1:
        factr = float(_f32(nsims) / _f32(nsims - 1))

        def sd(cum, mean):
            x = factr * (cum / nsims - float(mean * mean))
            return _f32(np.sqrt(x)) if x >= 0 else _f32(np.nan)

        pgasim_std, pgvsim_std, pgdsim_std = sd(pgacumsq, pgasim), sd(pgvcumsq, pgvsim), sd(pgdcumsq, pgdsim)
        asqint_std = sd(asqintcumsq, asqint)
        if psvcalc:
            psvsim_std = np.array([sd(psvcumsq[i], psvsim[i]) for i in range(nper)], dtype=_f32)
    g = _f32(981.0)
    arias_fctr = _f32(PI) / (_f32(2.0) * g)
    arias, arias_std = _f32(arias_fctr * asqint), _f32(arias_fctr * asqint_std)
    return FsTdResult(psvsim, psvsim_std, pgasim, pgasim_std, pgvsim, pgvsim_std, pgdsim, pgdsim_std,
                      float(arias), float(arias_std), acc_save, vel_save, dis_save,
                      fas_td_freq, cabs, cabs_avg, cabs_sqavg, log_avg, f_fas_td)
