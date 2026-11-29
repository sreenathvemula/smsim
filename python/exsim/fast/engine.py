"""EXSIM_DMB in float64, vectorised over frequency, subfaults and simulations (see README_fast.md).

run_exsim_fast(p, outdir=".", stages=None, threads=1, max_bytes=..., use_numba=True) has the arguments and the output
files of exsim.simulate.run_exsim. What is computed in float32, in the Fortran order, because it decides integers:
the subfault distances, durations, arrival times, delays and sample counts (the same code as the exact port, which
evaluates only a few hundred values per site). What is computed in float64: the subfault spectra, the Fourier transforms,
the sums of the subfault series, the peak motions, the Husid curve, the response spectra and all averages.
"""

import os

import numpy as np
from scipy import fft as sfft

from smsim import ff_subs
from smsim.fortran_io import fstop, ld_line
from smsim.util import date_and_time, time_diff

from .. import _f32 as fm
from .. import geometry as geo
from .. import output as out
from ..params import get_amps, write_params
from ..path import dur_path_cmp
from ..source import source_const
from . import _writers
from . import response as resp
from .rng import FastRng

F = np.float32
_f64 = np.float64
_PI_W = 3.141593  # window uses the literal, wind2 the literal 3.141592654
_PI_W2 = 3.141592654
DEFAULT_MAX_BYTES = 768 * 1024 * 1024


# ------------------------------------------------------------------------------------------------ windows

def _window_box(nstop, ntaper):
    """Cosine-tapered box window of unit height on samples 1 ... nstop (nstart = 1)."""
    i = np.arange(1, nstop + 1)
    w = np.ones(nstop)
    ramp = ~((i >= 1 + ntaper) & (i <= nstop - ntaper))
    if ramp.any():
        dum1 = (nstop + 1) / 2.0
        dum2 = (nstop - 1 - ntaper) / 2.0
        arg = _PI_W * (np.abs(i[ramp] - dum1) - dum2) / ntaper
        w[ramp] = 0.5 * (1.0 - np.sin(arg))
    return w


def _window_exp(nstop, ntaper, tw, eps=0.2, eta=0.2):
    """Saragoni and Hart window with sine tapers on samples 1 ... nstop (nstart = 1)."""
    i = np.arange(1, nstop + 1)
    w = np.zeros(nstop)
    with np.errstate(all="ignore"):
        b = -eps * np.log(eta) / (1.0 + eps * (np.log(eps) - 1.0))
        c = b / (eps * tw)
        a = (2.7182818 / (eps * tw)) ** b
        mid = (i >= 1 + ntaper) & (i <= nstop - ntaper)
        lo = i < 1 + ntaper
        hi = ~mid & ~lo
        span = nstop - 1 - 2 * ntaper
        if mid.any():
            t = (tw / span) * (i[mid] - 1 - ntaper + 1)
            w[mid] = a * t ** b * np.exp(-c * t)
        if lo.any():
            t1 = tw / span
            w[lo] = np.abs(np.sin((i[lo] - 1) / ntaper * _PI_W2 / 2.0)) * (a * t1 ** b * np.exp(-c * t1))
        if hi.any():
            w[hi] = np.abs(np.sin((nstop - i[hi]) / ntaper * _PI_W2 / 2.0)) * (a * tw ** b * np.exp(-c * tw))
    return w


# ------------------------------------------------------------------------------------------------ tables

def _amplf(f, afreq, amp, n):
    """Amplification at f (float64 array) by straight-line interpolation of the table, constant outside."""
    afreq = np.asarray(afreq, dtype=np.float64)[:n]
    amp = np.asarray(amp, dtype=np.float64)[:n]
    if n > 1 and np.any(np.diff(afreq) < 0):  # not ascending: the Fortran loop, point by point
        res = np.empty(f.shape)
        for k, x in enumerate(f):
            if x <= afreq[0]:
                res[k] = amp[0]
            elif x >= afreq[-1]:
                res[k] = amp[-1]
            else:
                idx = np.flatnonzero(x <= afreq[1:])
                if not len(idx):
                    raise ValueError("amplf: no interval found (frequency table not ascending)")
                i = idx[0] + 1
                res[k] = amp[i - 1] + (amp[i] - amp[i - 1]) / (afreq[i] - afreq[i - 1]) * (x - afreq[i - 1])
        return res
    i = np.clip(np.searchsorted(afreq, f, side="left"), 1, max(n - 1, 1))
    lo = i - 1
    with np.errstate(all="ignore"):
        d = (amp[i] - amp[lo]) / (afreq[i] - afreq[lo]) * (f - afreq[lo]) if n > 1 else 0.0
    return np.where(f <= afreq[0], amp[0], np.where(f >= afreq[n - 1], amp[n - 1], amp[lo] + d))


def _yintrf(x, xin, yin):
    """Straight-line interpolation at x of (xin ascending, yin), constant outside (yintrf)."""
    n = len(xin)
    if not (xin[n - 1] < xin[0]):
        if x <= xin[0]:
            return yin[0]
        if x >= xin[n - 1]:
            return yin[n - 1]
    else:
        if x >= xin[0]:
            return yin[0]
        if x <= xin[n - 1]:
            return yin[n - 1]
        xin, yin = xin[::-1], yin[::-1]
    j = int(np.searchsorted(xin, x, side="right")) - 1
    j = min(max(j, 0), n - 2)
    with np.errstate(all="ignore"):
        return yin[j] + (x - xin[j]) * (yin[j + 1] - yin[j]) / (xin[j + 1] - xin[j])


def _gsprd(p, dist):
    """Geometrical spreading at the distances dist (float64 array) from the segment table of p (gsprd_f)."""
    n = int(p.nsprd_segs)
    rlow = np.asarray(p.rlow[:n], dtype=np.float64)
    a_s = np.asarray(p.a_s[:n], dtype=np.float64)
    b_s = np.asarray(p.b_s[:n], dtype=np.float64)
    m_s = np.asarray(p.m_s[:n], dtype=np.float64)
    amag = float(p.amag)
    slope = a_s + b_s * (amag - m_s)
    geff = np.empty(n)
    geff[0] = float(p.r_ref) / rlow[0]
    for i in range(1, n):
        geff[i] = geff[i - 1] * (rlow[i] / rlow[i - 1]) ** slope[i - 1]
    j = np.clip(np.searchsorted(rlow, dist, side="right") - 1, 0, n - 1)
    j = np.where(dist <= rlow[0], 0, j)
    return geff[j] * (dist / rlow[j]) ** slope[j]


class _Source:
    """Source spectrum of the subfaults: the factors that depend only on the frequency grid are computed once per grid."""

    def __init__(self, p, total_moment, f0main, dt64):
        self.p = p
        self.dt = dt64
        self.const = _f64(source_const(p))
        self.nsubs = _f64(F(p.nsubs))
        self.total_moment = _f64(total_moment)
        self.avg_moment = _f64(F(total_moment) / F(p.nsubs))
        self.f0main = _f64(f0main)
        self.pi = float(p.pi)
        self.twopi = float(p.twopi)
        self.grids = {}
        self.sum2 = {}

    def grid(self, n):
        g = self.grids.get(n)
        if g is not None:
            return g
        p = self.p
        nnyq = n // 2 + 1
        f = np.arange(nnyq) / (n * self.dt)
        w = self.twopi * f
        with np.errstate(all="ignore"):
            akappa, fmax = float(p.akappa), float(p.fmax)
            if akappa == 0.0:
                highc = 1.0 / np.sqrt(1.0 + (f / fmax) ** 8)
            elif fmax == 0.0:
                highc = np.exp(-self.pi * akappa * f)
            else:
                highc = 1.0 / np.sqrt(1.0 + (f / fmax) ** 8) * np.exp(-self.pi * akappa * f)
            qr1, fr1, s1q, qt1, ft1, stq, ft2, qr2, fr2, s2q = (float(v) for v in (
                p.qr1, p.fr1, p.s1q, p.qt1, p.ft1, p.stq, p.ft2, p.qr2, p.fr2, p.s2q))
            q = np.where(f <= ft1, qr1 * (f / fr1) ** s1q,
                         np.where(f >= ft2, qr2 * (f / fr2) ** s2q, qt1 * (f / ft1) ** stq))
            q = np.where(f == 0.0, 9999.0, q)
            gamma = np.where(f == 0.0, 0.0, w / (2.0 * q * float(p.c_q)))
            am1 = _amplf(f, p.freq_crustal_amps, p.amp_crustal_amps, p.n_crustal_amps)
            am2 = _amplf(f, p.freq_site_amps, p.amp_site_amps, p.n_site_amps)
            fcut = float(p.flocut)
            norder = int(p.nslope / 2)
            if fcut == 0.0:
                low = np.ones_like(f)
            else:
                low = np.where(f == 0.0, 0.0, 1.0 / (1.0 + (fcut / f) ** (2.0 * norder)))
            pw = 1.0 if p.iflagscalefactor == 1 else 2.0
            wp = w ** pw
            shape1 = 1.0 / (1.0 + (f / self.f0main) ** 2)
            s1 = self.const * self.total_moment * wp * shape1 * highc
            sum1 = _f64(np.sum(s1 * s1 / self.nsubs))
        g = dict(f2=f * f, gamma=gamma, g0=highc * am1 * am2 * low * w * w, wp=wp, highc=highc, sum1=sum1)
        self.grids[n] = g
        return g

    def scaling(self, n, f0):
        """Scaling factor of the subfaults (array f0, float64) for the series length n."""
        if self.p.iflagscalefactor == 3:
            return np.sqrt(self.nsubs) * (self.f0main / f0) ** 2
        g = self.grid(n)
        out_ = np.empty(f0.shape)
        for v in np.unique(f0):
            key = (n, float(v))
            s2sum = self.sum2.get(key)
            if s2sum is None:
                with np.errstate(all="ignore"):
                    s2 = self.const * self.avg_moment * g["wp"] / (1.0 + g["f2"] / (v * v)) * g["highc"]
                    s2sum = _f64(np.sum(s2 * s2))
                self.sum2[key] = s2sum
            with np.errstate(all="ignore"):
                out_[f0 == v] = np.sqrt(g["sum1"] / s2sum)
        return out_

    def rows(self, n, am0, dist, f0, scal, ga):
        """Acceleration amplitude spectra (one row per subfault) for moments am0, distances dist, corner frequencies f0,
        scaling factors scal and spreading ga."""
        g = self.grid(n)
        with np.errstate(all="ignore"):
            c4 = np.sqrt(self.nsubs) / scal
            fc4 = f0 / np.sqrt(c4)
            coef = self.const * am0 * scal * c4 * ga
            a = g["g0"][None, :] / (1.0 + g["f2"][None, :] / (fc4 * fc4)[:, None])
            a *= np.exp(-g["gamma"][None, :] * dist[:, None])
            a *= coef[:, None]
        return a


def _fint(x):
    """INT of a REAL array: truncation toward zero, -2147483648 for NaN, Infinity and values outside the 32-bit range."""
    x = np.asarray(x, dtype=np.float64)
    bad = ~np.isfinite(x) | (x >= 2147483648.0) | (x <= -2147483649.0)
    return np.where(bad, -2147483648, np.trunc(np.where(bad, 0.0, x)).astype(np.int64)).astype(np.int64)


def _bad_flag(name, flag):
    fstop(ld_line(f" ERROR, {name} not 1, 2, or 3; = ", int(flag)))


def _avg_y(accum, ny, flag):
    """computeAverageY for float64 arrays."""
    with np.errstate(all="ignore"):
        if flag == 1:
            return accum / ny
        if flag == 2:
            return np.where(accum == 0.0, -9.99, 10.0 ** (accum / ny))
        if flag == 3:
            return np.sqrt(accum / ny)
    _bad_flag("iflagpsa_avg", flag)


def _pulse(n, p, amag, dt):
    """Velocity-pulse acceleration series of MavroPapa (float64)."""
    gama, nu, t0, peak = _f64(p.PapaGama), _f64(p.PapaNu), _f64(p.PapaT0), _f64(p.PapaPeak)
    pi = _f64(p.pi)
    tp = _f64(10.0) ** (-2.9 + 0.5 * _f64(amag))
    fp = 1.0 / tp
    t = np.arange(n) * dt
    pulse = np.zeros(n)
    with np.errstate(all="ignore"):
        inside = (t >= (t0 - gama / 2.0 / fp)) & (t <= (t0 + gama / 2.0 / fp))
        tt = t[inside]
        arg1 = 2.0 * pi * fp * (tt - t0)
        c1 = peak * pi * fp / gama
        c2 = np.sin(arg1 / gama) * np.cos(arg1 + nu)
        c3 = gama * np.sin(arg1 + nu)
        c4 = 1.0 + np.cos(arg1 / gama)
        pulse[inside] = c1 * (c2 + c3 * c4)
    return pulse


def _mavropapa(total, pulse, workers):
    """Replace the amplitude of the stochastic spectrum by | |A| - |A_pulse| |, keep its phase, add the pulse. total is (S, n)."""
    n = total.shape[1]
    ct = sfft.rfft(total, axis=1, workers=workers)
    cp = sfft.rfft(pulse, workers=workers)
    re, im = ct.real, ct.imag
    with np.errstate(all="ignore"):
        ph = np.arctan(im / re)
        phase = np.where(re >= 0, ph, ph + np.pi)
        amp = np.abs(np.abs(ct) - np.abs(cp)[None, :])
    ctemp = amp * np.cos(phase) + 1j * (amp * np.sin(phase))
    return sfft.irfft(ctemp, n, axis=1, workers=workers) + pulse[None, :]


def run_exsim_fast(p, outdir=".", stages=None, threads=1, max_bytes=DEFAULT_MAX_BYTES, use_numba=True):
    """Run the simulation described by p (exsim.params.read_params) and write the files of exsim.simulate.run_exsim.

    threads: workers of the Fourier transforms and numba threads of the response spectra; 0 means all cores.
    max_bytes: upper limit of the working arrays of the subfault transforms.
    use_numba: False forces the numpy and scipy path for the response spectra (the random numbers use numba if installed).
    stages: optional list that receives (tag, values) tuples with the tags of exsim.simulate.run_exsim:
    f0, nact, smom, rise, sdep, sdist, dpath, dsub, ravg, hyp, hypt, tarr, dely, noise, scal, wave, ints, stut, total,
    total2, husid, simsc, psa, fa, avgpsa, avgfa, avgpg, avgavgpsa, avgavgfas, avgavgpsa_out, avgavgfas_out, site1.
    Series are float64 here (the exact port gives float32).
    """
    with np.errstate(all="ignore"):  # NaN and Infinity are legitimate results of absurd input, as in Fortran
        return _run(p, outdir, stages, threads, max_bytes, use_numba)


def _run(p, outdir, stages, threads, max_bytes, use_numba):
    st = stages
    workers = (os.cpu_count() or 1) if threads == 0 else int(threads)
    if resp.HAVE_NUMBA and use_numba:
        try:
            import numba
            numba.set_num_threads(max(1, min(workers, numba.config.NUMBA_NUM_THREADS)))
        except Exception:  # noqa: BLE001
            pass

    def stage(tag, *vals):
        if st is not None:
            st.append((tag,) + tuple(np.array(v, copy=True) if isinstance(v, np.ndarray) else v for v in vals))

    nl, nw, nsims, nfreq, nfout = p.nl, p.nw, p.nsims, p.nfreq, p.nfout
    dt = F(p.dt)
    dt64 = float(dt)
    pi = F(p.pi)
    beta = F(p.beta)
    amag = F(p.amag)
    stem = p.f_stem
    fpar = stem + "_parameters.out"
    one = F(1.0)
    third = F(1.0) / F(3.0)
    freq_out = np.asarray(p.freq_out, dtype=F)
    nsubfaults = nl * nw

    print(ld_line(" amag, stress = ", amag, F(p.stress)))
    if p.freq_crustal_amps is None:
        get_amps(p)
    vrup = F(p.vrup_beta) * beta
    sub_fault_radius = fm.sqrt(F(p.dl) * F(p.dw) / pi)
    rise_time_original = F(sub_fault_radius / vrup)

    rng = FastRng.from_rng(p.rng)
    files = []

    def opened(path):
        fh = open(path, "w", newline="\n", encoding="ascii")
        files.append(fh)
        return fh

    def site_file(kind, isite):
        return os.path.join(outdir, f"{stem}_{kind}_s{isite:03d}.out")

    try:
        fh_par = opened(os.path.join(outdir, fpar))
        write_params(fh_par, p, iseed=p.rng.idum)
        npadl = fm.fint(F(p.tpadl) / dt)
        npadt = fm.fint(F(p.tpadt) / dt)
        fh_h = opened(os.path.join(outdir, stem + "_h_f0.out"))
        out.write_h_f0_header(fh_h)
        fh_dur = opened(os.path.join(outdir, stem + "_hypo_info_dur_75_05.out"))
        out.write_dur_header(fh_dur)

        freq = np.zeros(max(nfreq, 1), dtype=F)
        freq[0] = F(p.freq1)
        if nfreq >= 2:
            frinc = fm.log(F(p.freq2) / F(p.freq1)) / F(nfreq - 1)
            freq[1:nfreq] = F(p.freq1) * fm.exp(np.arange(1, nfreq, dtype=F) * frinc)
        omega = (F(2.0) * pi * freq[:nfreq]).astype(F).astype(np.float64)  # REAL values, as the oscillator gets them
        damp_fraction = float(F(F(p.damp) * F(0.01)))

        no_effective = geo.no_of_effective_subfaults(nl, p.pulsingPercent)
        total_moment = fm.power(F(10.0), F(1.5) * amag + F(16.05))
        p.totalMoment = total_moment
        avg_sub_moment = total_moment / F(nw * nl)
        stress = F(p.stress)
        first_element_f0 = F(4.906e6) * beta * fm.power(stress / avg_sub_moment, third)
        f0main = F(4.906e6) * beta * fm.power(stress / total_moment, third)
        weighted_moment = geo.find_subfault_moment(p.slipWeights, total_moment)

        fh_dist = opened(os.path.join(outdir, stem + "_distances_psa.out"))
        out.write_dist_psa_header(fh_dist, nsims, p.n_hypocenters, p.RandomHypocenters, p.isitecoordflag_reset,
                                  freq_out, nfout)
        fh_par.write("\n")

        sub_depth = geo.find_subfault_depth(np.arange(1, nw + 1), p.dw, p.FaultDip, p.h)
        sub_moment = weighted_moment
        n_active = np.ones((nl, nw), dtype=int)
        if p.iDynamicFlag != 0:  # NumberOfPulsingSubs with i0 = j0 = 0 (see exsim.simulate), counted in closed form
            ii, jj = np.meshgrid(np.arange(1, nl + 1), np.arange(1, nw + 1), indexing="ij")
            rmax = np.maximum(ii, jj)
            rmin = np.maximum(rmax - no_effective, 0)

            def cnt(r):
                return np.minimum(r, nl) * np.minimum(r, nw)

            k = cnt(rmax) - cnt(rmin)
            n_active = np.where(k == 0, 1, k)
        f0 = (first_element_f0 * fm.power(n_active.astype(F), -third)).astype(F)
        stress_param = (sub_moment * (lambda x: x * x * x)(f0 / (F(4.906e6) * beta))).astype(F)
        if p.i_rise_time == 1:
            risetime = np.full((nl, nw), rise_time_original, dtype=F)
        elif p.i_rise_time == 2:
            risetime = (one / f0).astype(F)
        else:
            fstop(ld_line(" ERROR: invalid value of i_rise_time, = ", p.i_rise_time))
        stage("f0", f0.ravel(order="F"))
        stage("nact", n_active.ravel(order="F"))
        stage("smom", sub_moment.ravel(order="F"))
        stage("rise", risetime.ravel(order="F"))
        stage("sdep", sub_depth)

        write_site_files = p.write_site_files
        iflag_sims = p.iflagpsa_avg_over_sims
        iflag_fas = p.iflagfas_avg
        source = _Source(p, total_moment, f0main, dt64)
        f0_flat = f0.astype(np.float64).ravel()
        am0_flat = sub_moment.astype(np.float64).ravel()
        rise_flat = risetime.ravel()

        for isite in range(1, p.numberOfSites + 1):
            _d, time_start = date_and_time()
            site_lat = F(p.siteLocation[isite - 1, 0])
            site_lon = F(p.siteLocation[isite - 1, 1])
            print(ld_line("Working on Site #", isite, site_lat, site_lon))
            site_lat_degrees, site_lon_degrees = geo.site_coords_in_degrees(
                p.FaultLat, p.FaultLon, site_lat, site_lon, p.isitecoordflag)
            d3 = ff_subs.dist_3df(False, site_lat_degrees, site_lon_degrees, p.FaultLat, p.FaultLon, p.h,
                                  p.FaultStrike, p.FaultDip, F(0.0), p.FaultWidth, F(0.0), p.FaultLength, F(3.0))
            d_jb, rx_nga, ry_nga, d_cd2f = d3.d_jb, d3.rx_nga, d3.ry0_nga, d3.d_cd2f
            r_site, fi2 = geo.find_distance_and_azimuth(p.FaultLat, p.FaultLon, site_lat, site_lon, p.isitecoordflag)

            sub_distance = geo.subfault_distances(r_site, p.h, p.FaultStrike, fi2, p.FaultDip, p.dl, p.dw, nl, nw)
            inv_rij_sq = (one / (sub_distance * sub_distance)).astype(F)
            dur_path = dur_path_cmp(sub_distance, p.rpathdur, p.pathdur, p.durslope, p.ndur_hinges)
            dur_sub = (dur_path + risetime).astype(F)
            stage("sdist", sub_distance.ravel(order="F"))
            stage("dpath", dur_path.ravel(order="F"))
            stage("dsub", dur_sub.ravel(order="F"))
            avg_inv = F(np.cumsum(inv_rij_sq.ravel(order="C"), dtype=F)[-1] / F(inv_rij_sq.size))
            ravg = one / fm.sqrt(avg_inv)
            stage("ravg", ravg, F(avg_inv), F(0.0))

            # discrete quantities of the subfault series (float32 as in Fortran)
            dsub_f = dur_sub.ravel()
            nsubsource = _fint(F(F(npadl) + F(dsub_f / dt)) + F(npadt))
            ifftsub = np.array([fm.get_npw2(int(v), 1.0) for v in nsubsource], dtype=np.int64)
            ndur = _fint(dsub_f / dt)
            ntaper = _fint(F(p.taper) * ndur.astype(F))
            nstop = np.array([fm.wrap32(int(a) + int(b) + int(b)) for a, b in zip(ndur, ntaper)], dtype=np.int64)
            dist64 = sub_distance.astype(np.float64).ravel()
            ga_flat = _gsprd(p, dist64)
            site_cache = {}

            alog_psa_sum = np.zeros(nfreq)
            alog_fas_sum = np.zeros(nfreq)
            n_psa_sum = np.zeros(nfreq, dtype=int)
            n_fas_sum = np.zeros(nfreq, dtype=int)
            alog_pga_sum = _f64(0.0)
            alog_pgv_sum = _f64(0.0)
            hypo_distance = np.zeros(max(p.n_hypocenters, 1), dtype=F)
            min_pga = max_pga = 0.0

            for ihypo in range(1, p.n_hypocenters + 1):
                if p.RandomHypocenters:
                    i0 = fm.nint(rng.ran1() * F(nl))
                    i0 = min(max(i0, 1), nl)
                    j0 = fm.nint(rng.ran1() * F(nw))
                    j0 = min(max(j0, 1), nw)
                else:
                    i0, j0 = p.i0_in, p.j0_in
                print(ld_line(" Working on hypocenter # ", ihypo))
                print(ld_line(" located at i0, j0 = ", i0, j0))

                risetime_max = F(0.0)
                ii = np.arange(1, nl + 1, dtype=F)[:, None] - F(i0)
                jj = np.arange(1, nw + 1, dtype=F)[None, :] - F(j0)
                with np.errstate(all="ignore"):
                    dist_hyp = fm.sqrt(fm.power(F(p.dl) * ii, F(2.0)) + fm.power(F(p.dw) * jj, F(2.0)))
                    delay = np.where((ii != 0) | (jj != 0), dist_hyp / vrup, F(0.0)).astype(F)
                t_arrive = (delay + sub_distance / beta).astype(F)
                t_arrive_min = F(np.fmin.reduce(t_arrive.ravel(), initial=F(10000.0)))
                t_end = (t_arrive + dur_sub).astype(F)
                t_end_max = F(np.fmax.reduce(t_end.ravel(), initial=F(0.0)))
                imax = jmax = 0
                hit = np.flatnonzero(t_end.ravel(order="C") == t_end_max) if t_end_max > 0.0 else []
                if len(hit):
                    imax, jmax = int(hit[0]) // nw + 1, int(hit[0]) % nw + 1
                npts_total = fm.fint((((t_end_max - t_arrive_min + F(p.tpadl)) + F(p.tpadt)) + risetime_max) / dt)
                npw2_total = fm.get_npw2(npts_total, 1.0)
                stage("hyp", isite, ihypo, i0, j0, npts_total, npw2_total)
                stage("hypt", t_arrive_min, t_end_max, risetime_max)
                stage("tarr", t_arrive.ravel(order="F"))
                stage("dely", delay.ravel(order="F"))

                if write_site_files and ihypo == 1:
                    with open(site_file("times", isite), "w", newline="\n") as ft:
                        out.write_times_header(ft, npts_total, npw2_total)
                        for i in range(1, nl + 1):
                            for j in range(1, nw + 1):
                                out.write_times_row(
                                    ft, ihypo, i0, j0, i, j, t_arrive[i0 - 1, j0 - 1], t_arrive_min,
                                    t_arrive[i - 1, j - 1], risetime[i - 1, j - 1], risetime_max,
                                    dur_path[i - 1, j - 1], dur_sub[i - 1, j - 1], imax, jmax,
                                    t_arrive[imax - 1, jmax - 1], dur_sub[imax - 1, jmax - 1], t_end_max)
                hypo_distance[ihypo - 1] = sub_distance[i0 - 1, j0 - 1]

                # the checks that Fortran makes at the first subfault that fails (earlier subfaults have written h_f0 rows)
                fail = None
                for k in range(nsubfaults):
                    if dsub_f[k] < 0.0:
                        fail = (k, "neg")
                    elif nstop[k] > ifftsub[k]:
                        fail = (k, "long")
                    elif p.iwind not in (0, 1):
                        fail = (k, "iwind")
                    elif p.iflagscalefactor not in (1, 2, 3):
                        fail = (k, "scale")
                    if fail:
                        break
                kmax_ok = nsubfaults if fail is None else fail[0]

                if "scal" not in site_cache:  # scaling factors do not depend on the hypocentre
                    scal = np.ones(nsubfaults)
                    for n in np.unique(ifftsub[:kmax_ok]):
                        sel = np.flatnonzero(ifftsub[:kmax_ok] == n)
                        scal[sel] = source.scaling(int(n), f0_flat[sel])
                    site_cache["scal"] = scal
                scal = site_cache["scal"]
                with np.errstate(all="ignore"):
                    c4_all = np.sqrt(source.nsubs) / scal
                    fc4_all = f0_flat / np.sqrt(c4_all)

                for k in range(kmax_ok if nsims >= 1 else 0):  # h_f0 rows of the first simulation
                    i, j = k // nw, k % nw
                    out.write_h_f0_row(
                        fh_h, isite, ihypo, i0, j0, i + 1, j + 1, nsubfaults, sub_depth[j],
                        p.slipWeights[i, j], sub_distance[i, j], F(t_arrive[i, j] - t_arrive[i0 - 1, j0 - 1]),
                        F(no_effective), F(n_active[i, j]), f0main, first_element_f0, f0[i, j], F(scal[k]),
                        p.iflagscalefactor, rise_time_original, dur_sub[i, j], sub_moment[i, j],
                        F(total_moment / sub_moment[i, j]), stress_param[i, j])
                if fail is not None:
                    kind = fail[1]
                    if kind == "neg":
                        fstop(ld_line("STOPPING!!! Negative duration. Check duration model"))
                    if kind == "long":
                        fstop(ld_line("PROGRAM STOPS: subsource duration too long."),
                              ld_line("Options to fix the problem:"),
                              ld_line("1) Increase iFFTsub or dt, or"),
                              ld_line("2) Reduce distance to observation point, or"),
                              ld_line("3) Change parameters of duration model"))
                    if kind == "iwind":
                        fstop(ld_line("STOPPING: invalid value of iwind (= ", p.iwind, ")"))
                    fstop(ld_line(" ERROR, iflagscalefactor = ", p.iflagscalefactor),
                          ld_line("; not a legal value; QUITTING!!!"))

                if "win" not in site_cache:
                    wins = []
                    for k in range(nsubfaults):
                        if nstop[k] <= 0:
                            wins.append(np.zeros(0))
                        elif p.iwind == 0:
                            wins.append(_window_box(int(nstop[k]), int(ntaper[k])))
                        else:
                            wins.append(_window_exp(int(nstop[k]), int(ntaper[k]), float(dsub_f[k])))
                    site_cache["win"] = wins
                    site_cache["groups"] = {int(n): np.flatnonzero(ifftsub == n) for n in np.unique(ifftsub)}
                wins, groups = site_cache["win"], site_cache["groups"]
                pulse = _pulse(npw2_total, p, amag, dt64) if int(p.iPapaFlag) == 1 else None

                accum_psa = np.zeros(nfreq)
                accum_fas = np.zeros(nfreq)
                nn_fa = np.zeros(nfreq, dtype=int)
                accum_pga = accum_pgv = accum_dur = accum_arias = _f64(0.0)
                min_pga, max_pga = 1.0e20, 0.0

                counts = np.maximum(nstop, 0)
                sumc = int(counts.sum())
                offs = np.concatenate(([0], np.cumsum(counts)))
                per_sim_bytes = 4 * sumc + 8 * npw2_total * 6
                chunk = max(1, int(max_bytes // 4 // max(per_sim_bytes, 1)))
                ratio = (t_arrive - t_arrive_min).ravel()
                isim0 = 0
                while isim0 < nsims:
                    S = min(chunk, nsims - isim0)
                    noise, u = rng.draw(counts, S)
                    stutter = (u * rise_flat[None, :]).astype(F)  # float32, as in Fortran
                    ishift = _fint((ratio[None, :] + stutter) / dt)
                    nhigh = np.minimum(ifftsub[None, :], ((npw2_total - ishift) + 2 ** 31) % 2 ** 32 - 2 ** 31)
                    total = np.zeros((S, npw2_total))
                    keep = {} if st is not None else None
                    for n, ks in groups.items():
                        nnyq = n // 2 + 1
                        afact_n = 1.0 / dt64  # afact = sqrt(n)/tmax times the sqrt(n) of the unitary inverse transform, over n of irfft
                        rows = max(1, int(max_bytes // max(S * n * 8 * 4, 1)))
                        for b0 in range(0, len(ks), rows):
                            kb = ks[b0:b0 + rows]
                            m = len(kb)
                            A = source.rows(n, am0_flat[kb], dist64[kb], f0_flat[kb], scal[kb], ga_flat[kb])
                            X = np.zeros((S, m, n))
                            for s in range(S):
                                base = s * sumc
                                for r, k in enumerate(kb):
                                    L = min(int(nstop[k]), n - npadl)
                                    if L > 0:
                                        X[s, r, npadl:npadl + L] = wins[k][:L] * noise[base + offs[k]:base + offs[k] + L]
                            if keep is not None:
                                for s in range(S):
                                    for r, k in enumerate(kb):
                                        keep[(s, int(k), "noise")] = X[s, r].astype(F)
                            Sx = sfft.rfft(X, axis=2, workers=workers)
                            del X
                            V = Sx.view(np.float64).reshape(S, m, 2 * nnyq)
                            avamp = np.sqrt(np.einsum("smj,smj->sm", V, V) / nnyq)
                            with np.errstate(all="ignore"):
                                fac = afact_n / avamp
                            Sx *= A[None, :, :]
                            Sx *= fac[:, :, None]
                            Y = sfft.irfft(Sx, n, axis=2, workers=workers)
                            del Sx
                            for s in range(S):
                                for r, k in enumerate(kb):
                                    nh = int(nhigh[s, k])
                                    if nh > 0:
                                        a0 = int(ishift[s, k])
                                        total[s, a0:a0 + nh] += Y[s, r, :nh]
                                    if keep is not None:
                                        keep[(s, int(k), "wave")] = Y[s, r].astype(F)
                    total_stoch = total
                    if int(p.iPapaFlag) == 1:
                        total = _mavropapa(total_stoch, pulse, workers)
                    if st is not None:
                        for s in range(S):
                            for k in range(nsubfaults):
                                i, j = k // nw, k % nw
                                stage("noise", keep[(s, k, "noise")])
                                stage("scal", F(scal[k]), F(c4_all[k]), F(fc4_all[k]))
                                stage("wave", keep[(s, k, "wave")])
                                stage("ints", isite, ihypo, isim0 + s + 1, i + 1, j + 1, int(nsubsource[k]),
                                      int(ifftsub[k]), int(ishift[s, k]), int(nhigh[s, k]))
                                stage("stut", stutter[s, k], t_arrive[i, j], delay[i, j], dur_sub[i, j])
                            stage("total", total_stoch[s])
                            stage("total2", total[s])

                    # ----- peak motions, duration and Husid curve (before the last 5 s are zeroed)
                    if iflag_sims not in (1, 2, 3):
                        _bad_flag("iflagpsa_avg", iflag_sims)
                    pga = np.abs(total).max(axis=1)
                    vel = np.zeros_like(total)
                    vel[:, 1:] = np.cumsum((total[:, :-1] + total[:, 1:]) * (0.5 * dt64), axis=1)
                    pgv = np.abs(vel).max(axis=1)
                    del vel
                    a1, a2 = total[:, :-1], total[:, 1:]
                    husid = np.zeros_like(total)
                    husid[:, 1:] = np.cumsum((a1 * a1 + a1 * a2 + a2 * a2) * (dt64 / 3.0), axis=1)
                    husid_end = husid[:, -1].copy()
                    with np.errstate(all="ignore"):
                        husid /= husid_end[:, None]
                    j05 = np.sum(husid <= 0.05, axis=1)  # locate(husid, x) + 1 of the Fortran
                    j75 = np.sum(husid <= 0.75, axis=1)
                    with np.errstate(all="ignore"):
                        dur_j = (j75 - j05) * dt64
                        arias_sim = float(pi) / (2.0 * 981.0) * husid_end
                        accum_dur += float(np.sum(np.log10(dur_j)))
                        accum_arias += float(np.sum(np.log10(arias_sim)))
                    min_pga = min(min_pga, float(pga.min()))
                    max_pga = max(max_pga, float(pga.max()))

                    def acc_vals(v):
                        with np.errstate(all="ignore"):
                            return v if iflag_sims == 1 else (np.log10(v) if iflag_sims == 2 else v * v)

                    accum_pga += float(np.sum(acc_vals(pga)))
                    accum_pgv += float(np.sum(acc_vals(pgv)))
                    for s in range(S):
                        isim = isim0 + s + 1
                        stage("husid", husid[s])
                        stage("simsc", F(pga[s]), F(pgv[s]), F(j05[s]), F(j75[s]), F(husid_end[s]))
                        if write_site_files and ihypo == 1 and isim == 1:
                            with open(site_file("acc", isite), "w", newline="\n", encoding="ascii") as fa_:
                                _writers.writeacc(fa_, total[s].astype(F), npw2_total, F(pga[s]), isim, isite,
                                             hypo_distance[ihypo - 1], d_cd2f, fpar, dt)
                            with open(site_file("husid", isite), "w", newline="\n", encoding="ascii") as fhus:
                                _writers.writehus(fhus, husid[s].astype(F), npw2_total, F(arias_sim[s]), F(dur_j[s]),
                                             isim, isite, hypo_distance[ihypo - 1], d_cd2f, fpar, dt)
                    del husid

                    # ----- response and Fourier spectra (the last 5 s of the series are zeroed first, as in Fortran)
                    dur = F(F(npw2_total - 1) * dt - F(5.0))
                    n_z = fm.fint(dur / dt)
                    ntime = fm.fint(F(dur + F(5.0)) / dt)
                    total[:, n_z:ntime] = 0.0
                    psa = np.zeros((S, nfreq))
                    for s in range(S):
                        sd = resp.peak_displacement(total[s, :ntime], omega, damp_fraction, dt64, use_numba)
                        psa[s] = sd * omega * omega
                    ncall = npw2_total // 2 + 1
                    dfr = F(1.0) / (dt * F(npw2_total))
                    spec = total.copy()
                    fft_c = sfft.rfft(total, axis=1, workers=workers)
                    fft_c[:, ncall - 1] = 0
                    spec[:, :ncall] = dt64 * np.abs(fft_c)  # dt sqrt(n) |fork|, fork being the unitary transform
                    del fft_c
                    with np.errstate(all="ignore"):
                        itarg = np.trunc((freq[:nfreq] / dfr).astype(np.float64)).astype(np.int64) + 1
                    okf = itarg >= 4
                    fa = np.full((S, nfreq), -9.999)
                    if okf.any():
                        idx = itarg[okf][:, None] + np.arange(-2, 3)[None, :] - 1
                        xv = spec[:, idx]
                        s5 = np.sum(0.2 * xv * xv, axis=2)
                        fa[:, okf] = np.where(s5 == 0, -9.999, np.sqrt(s5))
                    del spec
                    accum_psa += np.sum(acc_vals(psa), axis=0)
                    pos = fa > 0
                    if iflag_fas not in (1, 2, 3) and pos.any():
                        _bad_flag("iflagfas_avg", iflag_fas)
                    nn_fa += pos.sum(axis=0)
                    with np.errstate(all="ignore"):
                        if iflag_fas == 1:
                            accum_fas += np.sum(np.where(pos, fa, 0.0), axis=0)
                        elif iflag_fas == 2:
                            accum_fas += np.sum(np.where(pos, np.log10(np.where(pos, fa, 1.0)), 0.0), axis=0)
                        elif iflag_fas == 3:
                            accum_fas += np.sum(np.where(pos, fa * fa, 0.0), axis=0)  # divided by the count below
                    for s in range(S):
                        stage("psa", psa[s])
                        stage("fa", fa[s])
                    isim0 += S
                    del total, total_stoch
                # ---------------------------------------------------------------- end of simulations
                with np.errstate(all="ignore"):
                    if iflag_sims not in (1, 2, 3):
                        _bad_flag("iflagpsa_avg", iflag_sims)
                    average_pga = float(_avg_y(np.array([accum_pga]), nsims, iflag_sims)[0])
                    alog_pga_sum += np.log10(average_pga)
                    average_pgv = float(_avg_y(np.array([accum_pgv]), nsims, iflag_sims)[0])
                    alog_pgv_sum += np.log10(average_pgv)
                    average_psa = _avg_y(accum_psa, nsims, iflag_sims)
                    if iflag_fas == 3:
                        fas_acc = np.where(nn_fa > 0, accum_fas / np.maximum(nn_fa, 1), 0.0)
                    else:
                        fas_acc = accum_fas
                    if iflag_fas == 2:
                        average_fa = np.where(fas_acc == 0.0, -9.99, 10.0 ** (fas_acc / nn_fa))
                    elif iflag_fas == 1:
                        average_fa = fas_acc / nn_fa
                    elif iflag_fas == 3:
                        average_fa = np.sqrt(fas_acc)
                    else:
                        _bad_flag("iflagfas_avg", iflag_fas)
                    gp = average_psa > 0
                    alog_psa_sum[gp] += np.log10(average_psa[gp])
                    n_psa_sum[gp] += 1
                    gf = average_fa > 0
                    alog_fas_sum[gf] += np.log10(average_fa[gf])
                    n_fas_sum[gf] += 1
                    dur_75_05 = 10.0 ** (accum_dur / nsims)
                    arias = 10.0 ** (accum_arias / nsims)
                stage("avgpsa", average_psa)
                stage("avgfa", average_fa)
                stage("avgpg", F(average_pga), F(average_pgv), F(accum_dur))
                out.write_dur_row(fh_dur, isite, ihypo, i0, j0, hypo_distance[ihypo - 1], F(dur_75_05), F(arias))
            # -------------------------------------------------------------------- end of hypocentres
            with np.errstate(all="ignore"):
                avgavg_pga = 10.0 ** (alog_pga_sum / p.n_hypocenters)
                avgavg_pgv = 10.0 ** (alog_pgv_sum / p.n_hypocenters)
                avgavg_psa = 10.0 ** (alog_psa_sum / n_psa_sum)
                avgavg_fas = 10.0 ** (alog_fas_sum / n_fas_sum)
            f64 = freq[:nfreq].astype(np.float64)
            avgavg_psa_out = np.zeros(max(nfout, 1))
            avgavg_fas_out = np.zeros(max(nfout, 1))
            for i in range(nfout):
                if freq_out[i] == F(-1.0):
                    avgavg_psa_out[i] = avgavg_pgv
                    avgavg_fas_out[i] = -999.0
                elif freq_out[i] >= F(99.0):
                    avgavg_psa_out[i] = avgavg_pga
                    avgavg_fas_out[i] = -999.0
                else:
                    avgavg_psa_out[i] = _yintrf(float(freq_out[i]), f64, avgavg_psa)
                    avgavg_fas_out[i] = _yintrf(float(freq_out[i]), f64, avgavg_fas)
            stage("avgavgpsa", avgavg_psa)
            stage("avgavgfas", avgavg_fas)
            stage("avgavgpsa_out", avgavg_psa_out[:nfout])
            stage("avgavgfas_out", avgavg_fas_out[:nfout])
            stage("site1", F(avgavg_pga), F(avgavg_pgv), r_site, fi2)

            if write_site_files:
                with open(site_file("psa_fs", isite), "w", newline="\n", encoding="ascii") as fps:
                    amag = out.writepsa_fa(fps, freq, F(avgavg_pga), F(avgavg_pgv), F(min_pga), F(max_pga),
                                           avgavg_psa.astype(F), nfreq, nsims, p.damp, amag, p.isitecoordflag,
                                           site_lat, site_lon, p.h, r_site, fi2, d_cd2f, avgavg_fas.astype(F),
                                           isite, hypo_distance, p.n_hypocenters, fpar, nl, nw)
            out.write_dist_psa_row(fh_dist, isite, site_lat, site_lon, p.isitecoordflag, site_lat_degrees,
                                   site_lon_degrees, rx_nga, ry_nga, d_jb, d_cd2f, ravg, freq_out,
                                   avgavg_fas_out.astype(F), avgavg_psa_out.astype(F), nfout)
            _d, time_stop = date_and_time()
            out.write_site_elapsed(fh_par, isite, time_diff(time_start, time_stop))
    finally:
        for fh in files:
            fh.close()
