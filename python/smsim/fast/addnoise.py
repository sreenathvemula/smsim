"""Fast gm_add_noise_td: simulations with added noise and filtering (counterpart of `smsim.addnoise.gm_add_noise_td`).

The steps are those of the reference (see smsim/addnoise.py): acc_ts, white noise and sinusoidal spikes from ran1(iseed2), mean
removal, pads, filter, peak values, response spectra or Wood-Anderson / WWSSN-SP response, Fourier spectrum. What changes:

* The series of acc_ts come from `TdSim` (numpy FFT, the random numbers of `GaussStream`, which gives the Fortran sequence).
* The noise of ran1(iseed2) is drawn in bulk from the same generator object. Fortran has one shuffle table for both seeds, so
  `GaussStream` keeps one table and the seed of the noise is swapped in and out around its draws, as the reference does with `Rng`.
* The response spectra use the compiled Nigam-Jennings recurrence (`peak_psv`), the Fourier spectrum numpy's FFT.
* The filters, the pads and the Wood-Anderson and WWSSN-SP responses are the reference routines (scipy lfilter inside).

Series and spectra are float32 after the first step, as in the reference. A run with a clock seed or an Rng that was already used
is passed to the reference.
"""

import math

import numpy as np

from ..addnoise import AddNoiseResult, _PI32, _TWOPI32, _filter_type, _noise_pads, gm_add_noise_td as _gm_add_noise_td_ref
from ..tdfilter import acc2seismo_response, filter as td_filter, get_npw2, smcpadf
from ..timedomain import acc2vd, accsqint
from ..util import avg_std, locate, mnmax
from .rng import GaussStream
from .td import TdSim, peak_psv

_f32 = np.float32


def _stream_from_rng(rng):
    return GaussStream(rng.idum)


def gm_add_noise_td_fast(p, run, grid, rng, per, damp, iseed2, acc_noise_white, freq_acc_noise_spike,
                         acc_noise_spike, save_fas, nfreq_fas, nacc_save, itype_mean, t4mean_strt_in, t4mean_stop_in,
                         spec_mean, flc, nslope_lc, fhc, nslope_hc, icaus, taper_beginning, taper_end, psvcalc="N",
                         nsims=None):
    """Drop-in for `smsim.addnoise.gm_add_noise_td` (same arguments and AddNoiseResult; see the module docstring)."""
    f32 = _f32
    if rng.iy != 0 or rng.iset != 0:
        return _gm_add_noise_td_ref(p, run, grid, rng, per, damp, iseed2, acc_noise_white, freq_acc_noise_spike,
                                    acc_noise_spike, save_fas, nfreq_fas, nacc_save, itype_mean, t4mean_strt_in,
                                    t4mean_stop_in, spec_mean, flc, nslope_lc, fhc, nslope_hc, icaus, taper_beginning,
                                    taper_end, psvcalc, nsims)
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

    stream = _stream_from_rng(rng)
    sim = TdSim(p, run, grid, stream, copy_params=False)  # drop-in: changes p as the reference does
    idum2 = int(iseed2)

    def uniform_seed2(n):
        # one shuffle table, two seeds: swap the seed around the draws
        nonlocal idum2
        idum1 = int(stream.sc[0])
        stream.sc[0] = idum2
        u = stream.uniform(n)
        idum2 = int(stream.sc[0])
        stream.sc[0] = idum1
        return u

    sps = f32(1.0) / dt
    tend = f32(npw2 - 1) * dt
    for isim in range(1, nsims + 1):
        acc_temp = sim.batch(1)[0].astype(f32)
        if acc_noise_white > 0.0:
            u = uniform_seed2(npw2)
            acc_temp = (acc_temp + f32(acc_noise_white) * (f32(2.0) * u - f32(1.0))).astype(f32)
        for j in range(len(acc_noise_spike)):
            if acc_noise_spike[j] > 0.0:
                rphase = _PI32 * (f32(2.0) * uniform_seed2(1)[0] - f32(1.0))
                i = np.arange(npw2, dtype=f32)
                arg = _TWOPI32 * f32(freq_acc_noise_spike[j]) * i * dt + rphase
                acc_temp = (acc_temp + f32(acc_noise_spike[j]) * np.sin(arg.astype(f32)).astype(f32)).astype(f32)
        acc = np.zeros(max(npts4alloc, npw2) + 2 * npad + 2, dtype=f32)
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
        if do_filter and icaus == 0:
            nlz = ntz = npad // 2
            npts_out, _, _, _ = smcpadf(acc, npw2, sps, nlz, ntz, True, taper_beginning, taper_end,
                                        True, False, True, True, True, True)[:4]
        else:
            nlz = ntz = 0
            npts_out = npw2
        if do_filter:
            td_filter(acc, npts_out, dt, flc, nroll_lc, icaus, fhc, nroll_hc, icaus, icaus, d4notch, ftype)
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
            psv4[isim - 1] = peak_psv(acc[:npts_out].astype(float)[None, :], float(dt), per.astype(float), damp)[0]
        if save_fas[:1] == "Y":
            npw2_fas = get_npw2(npts_out, +1.0)
            work = np.zeros(npw2_fas)
            if instrument:
                work[:n4mnmax] = yout[:n4mnmax]
            else:
                work[:npts_out] = acc[:npts_out]
            spec = np.fft.rfft(work)  # |fork| = |fft| / sqrt(n): the factor dt sqrt(n) leaves dt |fft|
            df = f32(1.0) / (f32(npw2) * dt)
            i = np.arange(nfreq_fas)
            freq_fas_sim[:] = (i.astype(f32) * df).astype(f32)
            i_fas = i * (npw2_fas // npw2)
            amp = (float(dt) * np.abs(spec[i_fas])).astype(f32)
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
    arias_fctr = _PI32 / (f32(2.0) * f32(981.0))
    return AddNoiseResult(
        psvsim, psvsim_std, psvsimgm, psvsimgm_std,
        ar["pga"][0], ar["pga"][1], ar["pgv"][0], ar["pgv"][1], ar["pgd"][0], ar["pgd"][1],
        float(arias_fctr * f32(ar["asq"][0])), float(arias_fctr * f32(ar["asq"][1])),
        gm["pga"][0], gm["pga"][1], gm["pgv"][0], gm["pgv"][1], gm["pgd"][0], gm["pgd"][1],
        float(arias_fctr * f32(gm["asq"][0])), float(arias_fctr * f32(gm["asq"][1])),
        ar["d75"][0], gm["d75"][0], acc_save, vel_save, dis_save, freq_fas_sim, fas_sim, psvcalc,
        npad, nlz, npts_out)
