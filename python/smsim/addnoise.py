"""Time-domain simulations with added noise and filtering (port of gm_add_noise_td.for).

Public API
    gm_add_noise_td(p, run, grid, rng, per, damp, iseed2, ...) -> AddNoiseResult

gm_add_noise_td.for is a subroutine of Boore's source folder that no program calls. It is an older relative
of gm_td with these extra steps for each simulation: (1) acc_ts, (2) add white noise and sinusoidal spikes
from ran1(iseed2), (3) remove a mean, (4) pad (acausal filter only), (5) filter, (6) peak values, response
spectra or WA / WWSSN-SP response, (8) Fourier spectrum (rms over the simulations) at the original frequencies.

Differences from the Fortran file, all forced by the file being out of date with the other source files
(the original cannot be linked as it stands):
  * It calls `filter` with nine arguments. The current `filter` (since 2017) has a filter-type argument and one
    causality flag per filter. The port builds the type as the pre-2017 filter did: NOTCH if flc = fhc /= 0,
    BAND if both are nonzero, LC if only flc, HC if only fhc, with icaus_lc = icaus_hc = icaus_bn = icaus.
  * It calls rscalc_interp_acc, which no source file defines. The port calls rs_calc with no straight-line
    interpolation and zero initial conditions, as gm_td does since 2018.
  * `damp`, `pi`, `twopi` and `dt` come from smsim.fi in Fortran. Here damp is an argument, pi and twopi are the
    float32 constants and dt is p.dt.
  * Fortran arrays acc_save, vel_save, dis_save have npw2 elements. With a WA or WWSSN-SP response of a padded
    series, Fortran stores nout > npw2 values in vel_save (a memory overrun). The port stores the first npw2.
  * The shared ran1 table. ran1 keeps its shuffle table in SAVE variables, so ran1(iseed2) in this routine and
    the ran1 calls of acc_ts (through gasdev, with iseed) use one table but two seeds. The first call with a
    negative iseed2 refills the table, which changes the stream that acc_ts continues. The port keeps the two
    seeds apart and shares one table by swapping rng.idum around the noise calls.
"""

import math
from dataclasses import dataclass

import numpy as np

from .constants import PI, TWOPI
from .fft import fork
from .util import locate
from .oscillator import rs_calc
from .tdfilter import acc2seismo_response, filter as td_filter, get_npw2, smcpadf
from .timedomain import acc2vd, acc_ts, accsqint
from .util import avg_std, mnmax

_f32 = np.float32
_PI32, _TWOPI32 = _f32(PI), _f32(TWOPI)


@dataclass
class AddNoiseResult:
    """Outputs of gm_add_noise_td, named as in the Fortran argument list (psv arrays run over the periods)."""

    psvsim: np.ndarray
    psvsim_std: np.ndarray
    psvsimgm: np.ndarray
    psvsimgm_std: np.ndarray  # the geometric factor, as avg_std returns it
    pgasim: float
    pgasim_std: float
    pgvsim: float
    pgvsim_std: float
    pgdsim: float
    pgdsim_std: float
    arias: float
    arias_std: float
    pgasimgm: float
    pgasimgm_std: float
    pgvsimgm: float
    pgvsimgm_std: float
    pgdsimgm: float
    pgdsimgm_std: float
    ariasgm: float
    ariasgm_std: float
    dur_75_05: float
    dur_75_05gm: float
    acc_save: np.ndarray
    vel_save: np.ndarray
    dis_save: np.ndarray
    freq_fas_sim: np.ndarray
    fas_sim: np.ndarray
    psvcalc: str
    npad: int
    nlz: int
    npts_out: int


def _noise_pads(p, flc, fhc, nslope_lc, nslope_hc, icaus):
    """Filter orders and pad length as at the top of gm_add_noise_td. Returns nslope_lc, nslope_hc,
    nroll_lc, nroll_hc, d4notch, npad."""
    f32 = _f32
    d4notch = f32(0.0)
    nroll_lc = nroll_hc = 0
    if flc > 0.0 or fhc > 0.0:
        if flc == fhc and flc != 0.0:
            d4notch = f32(nslope_lc) * f32(10.0) ** f32(-abs(float(nslope_hc)))
        elif icaus == 0:
            nslope_lc = max(nslope_lc, 4)
            nslope_hc = max(nslope_hc, 4)
            nslope_lc = 4 * int(f32(nslope_lc) / f32(4.0))
            nslope_hc = 4 * int(f32(nslope_hc) / f32(4.0))
            nroll_lc, nroll_hc = nslope_lc // 4, nslope_hc // 4
        else:
            nslope_lc = max(nslope_lc, 2)
            nslope_hc = max(nslope_hc, 2)
            nslope_lc = 2 * int(f32(nslope_lc) / f32(2.0))
            nslope_hc = 2 * int(f32(nslope_hc) / f32(2.0))
            nroll_lc, nroll_hc = nslope_lc // 2, nslope_hc // 2
    dt = f32(p.dt)
    if flc == 0.0 and fhc == 0.0:
        npad = 0
    elif flc == fhc and flc != 0.0:
        npad = 0 if icaus == 1 else int(f32(3.0) * _PI32 / d4notch)
    else:
        nroll_bp = max(nroll_lc, nroll_hc)
        if icaus == 1:
            npad = 0
        elif flc == 0.0:
            npad = int(f32(3.0) * f32(nroll_hc) / (f32(fhc) * dt))
        elif fhc == 0.0:
            npad = int(f32(3.0) * f32(nroll_lc) / (f32(flc) * dt))
        else:
            npad1 = int(f32(3.0) * f32(nroll_lc) / (f32(flc) * dt))
            npad2 = int(f32(6.0) * f32(nroll_bp) / ((f32(fhc) - f32(flc)) * dt))
            npad = max(npad1, npad2)
    return nslope_lc, nslope_hc, nroll_lc, nroll_hc, d4notch, npad


def _filter_type(flc, fhc):
    if flc == fhc and flc != 0.0:
        return "NOTCH"
    if flc != 0.0 and fhc != 0.0:
        return "BAND"
    return "LC" if flc != 0.0 else "HC"


def gm_add_noise_td(p, run, grid, rng, per, damp, iseed2, acc_noise_white, freq_acc_noise_spike,
                    acc_noise_spike, save_fas, nfreq_fas, nacc_save, itype_mean, t4mean_strt_in,
                    t4mean_stop_in, spec_mean, flc, nslope_lc, fhc, nslope_hc, icaus, taper_beginning,
                    taper_end, psvcalc="N", nsims=None):
    """Ground-motion measures from nsims simulations with noise, mean removal and filtering. Ports gm_add_noise_td.

    p, run, grid, rng: Params, RunState, TdGrid and the Rng that acc_ts uses (started from iseed_from_seed(p.seed),
    as gm_td does). per: periods (s). per[0] = -3 asks for the WWSSN-SP response and -2 for Wood-Anderson (the peak
    of the response goes into psv with one period), per[0] > 0 for response spectra with damping damp.
    iseed2: negative seed of the noise generator ran1 (-abs(seed2)). acc_noise_white: amplitude of the white
    noise (cm/s^2, 0 for none); freq_acc_noise_spike (Hz) and acc_noise_spike (cm/s^2): sinusoids with random
    phase (an amplitude <= 0 is skipped). save_fas 'Y': return the rms over the simulations of the Fourier
    spectrum of the filtered series at the first nfreq_fas frequencies i / (npw2 dt).
    itype_mean: 0 no mean removed, -1 remove spec_mean, 1 remove the mean between t4mean_strt_in and
    t4mean_stop_in (s); anything else raises ValueError (Fortran stops). flc, fhc: low and high cut
    frequencies (Hz; flc = fhc /= 0 is a notch with d = nslope_lc * 10**(-|nslope_hc|)); nslope_lc, nslope_hc:
    roll-off (made a multiple of 4, acausal, or 2, causal); icaus 1 causal, 0 acausal. taper_beginning and
    taper_end (s) are the cosine tapers smcpadf applies before the pads of an acausal filter.
    nacc_save: simulation whose acc, vel, dis are returned (pads removed). Returns AddNoiseResult.
    """
    f32 = _f32
    nsims = p.nsims if nsims is None else nsims
    per = np.asarray(per, dtype=f32)
    nper = per.size
    npw2 = grid.npw2
    dt = f32(p.dt)
    nslope_lc, nslope_hc, nroll_lc, nroll_hc, d4notch, npad = _noise_pads(p, flc, fhc, nslope_lc, nslope_hc, icaus)
    npad4alloc = npad
    nlz = ntz = npad // 2
    npts4alloc = npw2 + 2 * npad4alloc + 2
    do_filter = flc > 0.0 or fhc > 0.0
    instrument = per[0] == -3.0 or per[0] == -2.0
    ftype = _filter_type(flc, fhc)

    pga4, pgv4, pgd4, asq4, d75 = (np.zeros(nsims, dtype=f32) for _ in range(5))
    psv4 = np.zeros((nsims, nper), dtype=f32)
    fas_sim = np.zeros(nfreq_fas, dtype=f32)
    freq_fas_sim = np.zeros(nfreq_fas, dtype=f32)
    acc_save = vel_save = dis_save = np.zeros(npw2, dtype=f32)
    idum2 = int(iseed2)

    def ran1_seed2():
        # one shuffle table, two seeds: swap the seed around the call
        nonlocal idum2
        idum1, rng.idum = rng.idum, idum2
        v = rng.ran1()
        idum2, rng.idum = rng.idum, idum1
        return v

    sps = f32(1.0) / dt
    tend = f32(npw2 - 1) * dt
    for isim in range(1, nsims + 1):
        acc_temp = acc_ts(p, run, grid, rng).astype(f32).copy()
        # Step 2: noise
        if acc_noise_white > 0.0:
            for i in range(npw2):
                acc_temp[i] = acc_temp[i] + f32(acc_noise_white) * (f32(2.0) * ran1_seed2() - f32(1.0))
        for j in range(len(acc_noise_spike)):
            if acc_noise_spike[j] > 0.0:
                rphase = _PI32 * (f32(2.0) * ran1_seed2() - f32(1.0))
                i = np.arange(npw2, dtype=f32)
                arg = _TWOPI32 * f32(freq_acc_noise_spike[j]) * i * dt + rphase
                acc_temp = (acc_temp + f32(acc_noise_spike[j]) * np.sin(arg.astype(f32)).astype(f32)).astype(f32)
        acc = np.zeros(max(npts4alloc, npw2) + 2 * npad + 2, dtype=f32)
        # Step 3: mean
        t4mean_strt, t4mean_stop = f32(t4mean_strt_in), f32(t4mean_stop_in)
        if itype_mean == 0:
            avg_all = f32(0.0)
        elif itype_mean == -1:
            avg_all = f32(spec_mean)
        elif itype_mean == 1:
            if t4mean_strt < 0.0:
                t4mean_strt = f32(0.0)
            if t4mean_stop > tend:
                t4mean_stop = tend
            n1 = int(math.floor(float(sps * t4mean_strt + f32(1.1)) + 0.5))
            n2 = int(math.floor(float(sps * t4mean_stop + f32(1.1)) + 0.5))
            n4 = n2 - n1 + 1
            avg_dp = float(np.cumsum(acc_temp[n1 - 1:n2].astype(np.float64))[-1])
            avg_all = f32(avg_dp / float(f32(n4)))
        else:
            raise ValueError(f"improper value of itype_mean = {itype_mean}")
        acc[:npw2] = acc_temp - avg_all
        # Step 4: pads for an acausal filter
        if do_filter and icaus == 0:
            nlz = ntz = npad // 2
            npts_out, _, _, _ = smcpadf(acc, npw2, sps, nlz, ntz, True, taper_beginning, taper_end,
                                        True, False, True, True, True, True)[:4]
        else:
            nlz = ntz = 0
            npts_out = npw2
        # Step 5: filter
        if do_filter:
            td_filter(acc, npts_out, dt, flc, nroll_lc, icaus, fhc, nroll_hc, icaus, icaus, d4notch, ftype)
        # Step 6: measures
        a, vel, dis = acc2vd(acc[:npts_out], dt, False, 0.0, 0.0)
        if isim == nacc_save:
            acc_save = acc[nlz:nlz + npw2].copy()
            vel_save = vel[nlz:nlz + npw2].copy()
            dis_save = dis[nlz:nlz + npw2].copy()
        for arr, s in ((pga4, acc[:npts_out]), (pgv4, vel), (pgd4, dis)):
            lo, hi = mnmax(s)
            arr[isim - 1] = max(abs(lo), abs(hi))
        asq, _ = accsqint(acc[:npts_out], dt, False)
        amax_sq = asq[npts_out - 1]
        asq4[isim - 1] = amax_sq
        j05 = locate(asq, f32(0.05) * amax_sq) + 1
        j75 = locate(asq, f32(0.75) * amax_sq) + 1
        d75[isim - 1] = f32(j75 - j05) * dt
        if instrument:
            yout = np.zeros(max(npts_out, get_npw2(npts_out, 1.0)) + 2, dtype=f32)
            instr = "WWSSN-SP" if per[0] == -3.0 else "WA"
            nout = acc2seismo_response(acc, npts_out, dt, instr, 0.0, 0.0, "Y", yout)
            n4mnmax = min(nout, npts_out)
            lo, hi = mnmax(yout[:n4mnmax])
            psv4[isim - 1, 0] = max(abs(lo), abs(hi))
            psvcalc = "Y"
            if isim == nacc_save:
                vel_save = np.zeros(npw2, dtype=f32)
                m = min(nout, npw2)
                vel_save[:m] = yout[:m]
        elif per[0] > 0.0:
            psvcalc = "Y"
            omega = _TWOPI32 / per
            for i in range(nper):
                rd, _, _ = rs_calc(acc[:npts_out], omega[i], damp, dt, 0.0, 0.0, False)
                psv4[isim - 1, i] = omega[i] * f32(rd)
        # Step 8: Fourier spectrum
        if save_fas[:1] == "Y":
            npw2_fas = get_npw2(npts_out, +1.0)
            work = np.zeros(npw2_fas, dtype=np.complex64)
            if instrument:
                work[:n4mnmax] = yout[:n4mnmax]
            else:
                work[:npts_out] = acc[:npts_out]
            work = fork(work, -1.0)
            df = f32(1.0) / (f32(npw2) * dt)
            fact = dt * np.sqrt(f32(npw2_fas))
            i = np.arange(nfreq_fas)
            freq_fas_sim[:] = (i.astype(f32) * df).astype(f32)
            i_fas = i * (npw2_fas // npw2)
            amp = (fact * np.abs(work[i_fas])).astype(f32)
            fas_sim += (amp * amp).astype(f32)
    if save_fas[:1] == "Y":
        fas_sim = np.sqrt(fas_sim / f32(nsims)).astype(f32)

    ar, gm = {}, {}
    for key, arr in (("pga", pga4), ("pgv", pgv4), ("pgd", pgd4), ("asq", asq4), ("d75", d75)):
        ar[key], gm[key] = avg_std(arr, 1), avg_std(arr, 2)
    psvsim = np.zeros(nper, dtype=f32)
    psvsim_std, psvsimgm, psvsimgm_std = psvsim.copy(), psvsim.copy(), psvsim.copy()
    if psvcalc in ("y", "Y"):
        for i in range(nper):
            psvsim[i], psvsim_std[i] = avg_std(psv4[:, i], 1)
            psvsimgm[i], psvsimgm_std[i] = avg_std(psv4[:, i], 2)
    arias_fctr = _PI32 / (f32(2.0) * f32(981.0))  # g = 981 cm/s^2
    return AddNoiseResult(
        psvsim, psvsim_std, psvsimgm, psvsimgm_std,
        ar["pga"][0], ar["pga"][1], ar["pgv"][0], ar["pgv"][1], ar["pgd"][0], ar["pgd"][1],
        float(arias_fctr * f32(ar["asq"][0])), float(arias_fctr * f32(ar["asq"][1])),
        gm["pga"][0], gm["pga"][1], gm["pgv"][0], gm["pgv"][1], gm["pgd"][0], gm["pgd"][1],
        float(arias_fctr * f32(gm["asq"][0])), float(arias_fctr * f32(gm["asq"][1])),
        ar["d75"][0], gm["d75"][0], acc_save, vel_save, dis_save, freq_fas_sim, fas_sim, psvcalc,
        npad, nlz, npts_out)
