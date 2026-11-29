"""Time-domain stochastic simulation: acc_ts, gm_td and the series routines they call.

Public API
    acc_ts(params, run, grid, rng, stages=None)  -> acceleration series (float32, cm/s^2, length npw2)
    gm_td(params, run, grid, rng, per, damp, ...) -> GmTdResult, peak values and response spectra
                                                    averaged over params.nsims simulations
    write_sd_sims(path, per, psv4)               -> SD_sims.out, the response of every simulation
    white_noise, acc2vd, accsqint, rmvtrend, dcdt, trapezoidal_integration

Typical use, equivalent to a_ts_drvr:

    p = read_params("ena.params")
    run = setup_run(p, amag, r, rrup=0.0)      # a_ts_drvr leaves rrup = 0 in COMMON
    grid = get_npts_for_td_calcs(p, run)
    rng = Rng(iseed_from_seed(p.seed))         # one generator for all simulations
    acc = acc_ts(p, run, grid, rng)

Method. White Gaussian noise of unit variance lasts from sample nstart to nstop. It is multiplied by a
window (box with cosine tapers, or exponential), transformed to the frequency domain with realft,
and normalised by the square root of its mean squared amplitude (so that the expected spectrum of
the noise is 1 at all frequencies). It is then multiplied by the target Fourier amplitude spectrum
spect_amp(f) and transformed back. The factor 2 df at the end is the realft inverse normalisation
(2/N) times N dt, the discrete-to-continuous spectrum scaling, with df = 1/(N dt).

Arrays are float32 where Fortran uses REAL, and the single-precision FFT is reproduced operation
for operation (see fft.py). The Gaussian noise (rng.py), the window (window.py) and the target spectrum
(spectrum.spect_amp, which evaluates the Fortran operations in float32) use the same C-runtime functions as the
Fortran executable, so the series equals the Fortran series bit for bit (tests/test_td_stages.py).
"""

from dataclasses import dataclass, replace

import numpy as np

from .constants import PI, TWOPI
from .fft import avgsq_realft, realft
from .fortran_io import f_, ffmt
from .oscillator import rs_calc
from .path import const_am0_gsprd
from .spectrum import gsprd_freq_side_effects, spect_amp
from .util import avg_std, locate, mnmax
from .window import wind_box, wind_exp

_f32 = np.float32


def white_noise(rng, n, iran_type):
    """n noise samples: unit-variance Gaussian (iran_type 0, gasdev) or uniform ran1 - 0.5 (otherwise)."""
    if iran_type == 0:
        return rng.gasdev_array(n)
    return rng.ran1_array(n) - _f32(0.5)


def acc_ts(p, run, grid, rng, stages=None):
    """One simulated acceleration time series (cm/s^2, float32, npw2 samples). Ports acc_ts.

    p is Params, run the RunState for the M and R, grid the TdGrid, rng the Rng that all simulations
    of one run share (the generator state carries over between calls, as iseed does in Fortran).
    If stages is a dict it receives the intermediate arrays: noise (samples nstart to nstop),
    windowed (the whole work array), fft (packed spectrum), spect (target amplitudes at bins
    1 ... npw2/2 - 1, then Nyquist), sqrt_avgsqamp, scaled (packed spectrum after shaping).

    Like the Fortran routine it works on COMMON: it stores const_am0_gsprd in run.gs and, for gsprd option 2 (option 1),
    sets p.r_ref = 1 (p.r1_dmb_gsprd) as spect_amp does. A second call on the same p and run therefore uses the changed
    values; pass p.copy() and a new setup_run for an independent run (see params.Params).
    """
    # acc_ts calls const_am0_gsprd for every series, so a change that spect_amp made to r_ref in the
    # previous series (gsprd option 2, see spectrum.gsprd_freq_side_effects) enters const here.
    gs = const_am0_gsprd(p, run.scale.am0, run.amag, run.rmod, run.rrup)
    # const stays in COMMON after the call: the caller's run holds it too, so what the drivers print as const
    # (gm_td_drvr, fas_td_drvr) and what fs_td uses for the model spectrum is the value of the last series.
    run.gs = gs
    run = replace(run, iaorins=1, idva=2, gs=gs)  # acc_ts sets ground-motion acceleration
    npw2, nstart, nstop = grid.npw2, grid.nstart, grid.nstop
    dt = _f32(p.dt)
    work = np.zeros(npw2, dtype=_f32)
    n = nstop - nstart + 1
    noise = white_noise(rng, n, p.iran_type)
    work[nstart - 1:nstop] = noise  # rmean = 0: the mean of the noise is not removed
    if stages is not None:
        stages["noise"] = noise.copy()
    if p.indxwind == 0:
        i = np.arange(nstart, nstop + 1)
        work[nstart - 1:nstop] = wind_box(i, nstart, nstop, grid.ntaper) * work[nstart - 1:nstop]
    else:
        t = np.arange(n, dtype=_f32) * dt
        work[nstart - 1:nstop] = wind_exp(t, grid.te, p.eps_w, p.eta_w) * work[nstart - 1:nstop]
    if stages is not None:
        stages["windowed"] = work.copy()
    work = realft(work, +1)
    if stages is not None:
        stages["fft"] = work.copy()
    sqrt_avgsqamp = np.sqrt(avgsq_realft(work))  # float32
    df = _f32(1.0) / (_f32(npw2) * dt)
    k = np.arange(1, npw2 // 2)  # Fortran i = 2 ... npw2/2, f = (i - 1) df
    f = k.astype(_f32) * df
    amp = spect_amp(f.astype(float), run).astype(_f32)
    sfact = amp / sqrt_avgsqamp
    fnyq = _f32(1.0) / (_f32(2.0) * dt)
    spect_nyq = _f32(spect_amp(float(fnyq), run))
    if stages is not None:
        stages["spect"] = np.concatenate((amp, [spect_nyq])).astype(_f32)
        stages["sqrt_avgsqamp"] = sqrt_avgsqamp
    work[2 * k] = sfact * work[2 * k]
    work[2 * k + 1] = sfact * work[2 * k + 1]
    work[0] = _f32(0.0)  # fine for acceleration, not for displacement
    work[1] = spect_nyq * work[1] / sqrt_avgsqamp
    if stages is not None:
        stages["scaled"] = work.copy()
    work = realft(work, -1)
    afact = _f32(2.0) * df
    gsprd_freq_side_effects(run)
    return (afact * work).astype(_f32)


def rmvtrend(y):
    """y minus the straight line through its first and last points (float32). Ports rmvtrend."""
    y = np.asarray(y, dtype=_f32)
    n = y.size
    y1, y2 = y[0], y[-1]
    slope = _f32((y2 - y1) / _f32(n - 1))
    return (y - (y1 + slope * np.arange(n, dtype=_f32))).astype(_f32)


def dcdt(y, dt, indx1, indx2, ldc, ldt):
    """Remove the mean (ldc) or the least-squares line (ldt) fitted over samples indx1 ... indx2 (1-based).

    Returns a float32 copy, subtracting from the whole series. The mean is removed in preference to
    the trend if both flags are set, as in Fortran. Ports dcdt (without its debug print).
    """
    y = np.array(y, dtype=_f32)
    if not ldc and not ldt:
        return y
    dt = _f32(dt)
    nsum = indx2 - indx1 + 1
    i = np.arange(indx1, indx2 + 1)
    x = (i - 1).astype(_f32) * dt
    yy = y[indx1 - 1:indx2]
    sumxy = np.cumsum(x * yy, dtype=_f32)[-1]
    sumx = np.cumsum(x, dtype=_f32)[-1]
    sumx2 = np.cumsum(x * x, dtype=_f32)[-1]
    sumy = np.cumsum(yy, dtype=_f32)[-1]
    if ldc:
        return (y - _f32(sumy / _f32(nsum))).astype(_f32)
    bxy = _f32((sumxy - sumx * sumy / _f32(nsum)) / (sumx2 - sumx * sumx / _f32(nsum)))
    axy = _f32((sumy - bxy * sumx) / _f32(nsum))
    qxy = dt * bxy
    return (y - (axy + np.arange(y.size, dtype=_f32) * qxy)).astype(_f32)


def trapezoidal_integration(y, dt, yint_0):
    """Running trapezoidal integral of y with initial value yint_0, accumulated in float64, returned as float32.

    Element 0 is yint_0. Ports Trapezoidal_Integration.
    """
    y = np.asarray(y, dtype=_f32).astype(float)
    ddt_2 = 0.5 * float(_f32(dt))
    out = np.empty(y.size, dtype=_f32)
    out[0] = yint_0
    out[1:] = (np.cumsum((y[:-1] + y[1:]) * ddt_2) + float(_f32(yint_0))).astype(_f32)
    return out


def acc2vd(acc, dt, rmv_trnd=False, vel0=0.0, dis0=0.0):
    """Velocity and displacement by trapezoidal integration of acceleration. Ports acc2vd.

    Returns (acc, vel, dis). acc is the input, or a copy with the straight line between its first and
    last points removed if rmv_trnd (Fortran replaces the input in place). Units follow acc and dt.
    vel0 and dis0 are the initial velocity and displacement.
    """
    acc = np.asarray(acc, dtype=_f32)
    if rmv_trnd:
        acc = rmvtrend(acc)
    vel = trapezoidal_integration(acc, dt, vel0)
    dis = trapezoidal_integration(vel, dt, dis0)
    return acc, vel, dis


def accsqint(acc, dt, rmv_trnd=False):
    """Running integral of acceleration squared (straight lines between samples), for Arias intensity.

    Returns (a_sq_int, acc) with a_sq_int float32 (0 at the first sample) and acc detrended by
    least squares if rmv_trnd. Ports accsqint.
    """
    acc = np.asarray(acc, dtype=_f32)
    if rmv_trnd:
        acc = dcdt(acc, dt, 1, acc.size, False, True)
    ddt_3 = float(_f32(dt) / _f32(3.0))
    a = acc.astype(float)
    a1, a2 = a[:-1], a[1:]
    out = np.zeros(a.size, dtype=_f32)
    out[1:] = np.cumsum((a1 ** 2 + a1 * a2 + a2 ** 2) * ddt_3).astype(_f32)
    return out, acc


@dataclass
class GmTdResult:
    """Outputs of gm_td, named as in the Fortran argument list (psv arrays run over the periods)."""

    psvsim: np.ndarray  # arithmetic mean of pseudo-velocity (cm/s)
    psvsim_std: np.ndarray
    psvsimgm: np.ndarray  # geometric mean
    psvsimgm_fctr: np.ndarray
    pgasim: float
    pgasim_std: float
    pgvsim: float
    pgvsim_std: float
    pgdsim: float
    pgdsim_std: float
    arias: float
    arias_std: float
    pgasimgm: float
    pgasimgm_fctr: float
    pgvsimgm: float
    pgvsimgm_fctr: float
    pgdsimgm: float
    pgdsimgm_fctr: float
    ariasgm: float
    ariasgm_fctr: float
    dur_75_05: float
    dur_75_05gm: float
    dur_95_05: float
    dur_95_05gm: float
    acc_save: np.ndarray  # simulation number nacc_save
    vel_save: np.ndarray
    dis_save: np.ndarray
    psv4: np.ndarray = None  # pseudo-velocity of every simulation at every period, shape (nsims, nper)


def write_sd_sims(path, per, psv4):
    """Write SD_sims.out, which Fortran gm_td writes when response spectra are computed.

    per: periods (s). psv4: omega * rd of every simulation, shape (nsims, nper). The header is 'isim' and
    one column head per period: 'SD__' + F5.3 below 10 s, 'SD_' + F6.3 below 100 s, 'SD' + F7.3 above.
    Row isim holds isim and psv4(isim, i)/omega, where omega is the value the last pass of the oscillator
    loop leaves, 2 pi / per(nper), so every column is divided by the SAME omega. Fortran does this and
    the port reproduces it. A record holds 410 periods, the rest continues on the next record.
    """
    per = np.asarray(per, dtype=_f32)
    heads = []
    for pr in per:
        if pr < 10.0:
            heads.append("SD__" + f_(5, 3, pr))
        elif pr < 100.0:
            heads.append("SD_" + f_(6, 3, pr))
        else:
            heads.append("SD" + f_(7, 3, pr))
    omega_last = _f32(TWOPI) / per[-1]
    lines = [ffmt("(1x,a4, 410(4x,a9))", "isim", *heads)]
    for isim in range(psv4.shape[0]):
        lines.append(ffmt("(1x,i4, 410(1x,es12.5))", isim + 1, *[psv4[isim, i] / omega_last for i in range(per.size)]))
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def gm_td(p, run, grid, rng, per=(), damp=0.05, psvcalc=True, nacc_save=1, nsims=None, sd_sims=None):
    """Ground-motion measures from nsims time-domain simulations. Ports gm_td.

    For each simulation: acc_ts, velocity and displacement (acc2vd without trend removal), the
    Arias integral and the 5-75 percent and 5-95 percent durations from the integral of acc^2, peak
    acceleration, velocity and displacement, and, if psvcalc, the pseudo-velocity omega * rd at each
    period in per (s) with oscillator damping damp. Then arithmetic and geometric means (with
    standard deviation or factor) over the simulations. nsims defaults to p.nsims. rng is the
    generator, started by the caller from iseed_from_seed(p.seed) (gm_td seeds it itself in Fortran).
    sd_sims: path of the file SD_sims.out that Fortran gm_td writes to the working folder when psvcalc
    is true (None writes nothing): one row per simulation with psv/omega, where omega is that of the
    last period for every column, as in Fortran. Units: acc in cm/s^2, Arias in cm/s.
    """
    nsims = p.nsims if nsims is None else nsims
    per = np.asarray(per, dtype=_f32)
    nper = per.size
    dt = _f32(p.dt)
    pga4, pgv4, pgd4, asq4 = (np.zeros(nsims, dtype=_f32) for _ in range(4))
    d75, d95 = np.zeros(nsims, dtype=_f32), np.zeros(nsims, dtype=_f32)
    psv4 = np.zeros((nsims, nper), dtype=_f32)
    acc_save = vel_save = dis_save = None
    omega = _f32(TWOPI) / per if nper else per
    for isim in range(1, nsims + 1):
        acc = acc_ts(p, run, grid, rng)
        _, vel, dis = acc2vd(acc, dt, False, 0.0, 0.0)
        asq, _ = accsqint(acc, dt, False)
        amax_sq = asq[-1]
        # Fortran locate returns the 1-based index of the lower knot; the port's is 0-based
        j05 = locate(asq, _f32(0.05) * amax_sq) + 1
        j75 = locate(asq, _f32(0.75) * amax_sq) + 1
        j95 = locate(asq, _f32(0.95) * amax_sq) + 1
        d75[isim - 1] = _f32(j75 - j05) * dt
        d95[isim - 1] = _f32(j95 - j05) * dt
        if isim == nacc_save:
            acc_save, vel_save, dis_save = acc.copy(), vel.copy(), dis.copy()
        for arr, s in ((pga4, acc), (pgv4, vel), (pgd4, dis)):
            lo, hi = mnmax(s)
            arr[isim - 1] = max(abs(lo), abs(hi))
        asq4[isim - 1] = asq[-1]
        if psvcalc:
            for i in range(nper):
                rd, _rv, _aa = rs_calc(acc, omega[i], damp, dt, 0.0, 0.0, False)
                psv4[isim - 1, i] = omega[i] * _f32(rd)
    if psvcalc and sd_sims is not None:
        write_sd_sims(sd_sims, per, psv4)
    series = dict(pga=pga4, pgv=pgv4, pgd=pgd4, asq=asq4, d75=d75, d95=d95)
    am = {k: avg_std(v, 1) for k, v in series.items()}
    gm = {k: avg_std(v, 2) for k, v in series.items()}
    psv = [avg_std(psv4[:, i], 1) for i in range(nper)]
    psvg = [avg_std(psv4[:, i], 2) for i in range(nper)]
    fctr = _f32(PI) / (_f32(2.0) * _f32(981.0))  # Arias: pi / (2 g), g in cm/s^2
    return GmTdResult(
        np.array([a for a, _ in psv]), np.array([s for _, s in psv]),
        np.array([a for a, _ in psvg]), np.array([s for _, s in psvg]),
        am["pga"][0], am["pga"][1], am["pgv"][0], am["pgv"][1], am["pgd"][0], am["pgd"][1],
        float(fctr * _f32(am["asq"][0])), float(fctr * _f32(am["asq"][1])),
        gm["pga"][0], gm["pga"][1], gm["pgv"][0], gm["pgv"][1], gm["pgd"][0], gm["pgd"][1],
        float(fctr * _f32(gm["asq"][0])), float(fctr * _f32(gm["asq"][1])),
        am["d75"][0], gm["d75"][0], am["d95"][0], gm["d95"][0],
        acc_save, vel_save, dis_save, psv4)
