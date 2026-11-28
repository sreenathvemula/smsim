"""Time-series routines of EXSIM_DMB: windows, padding, spectra and the accelerogram of one subfault.

Public API (Fortran name in lower case. Arrays are float32 where Fortran has REAL. Indices are 0-based
except the sample index i of window and wind2, which is 1-based as in Fortran.)
    window(i, nstart, nstop, ntaper)                 cosine-tapered box window                        window
    wind2(i, nstart, nstop, ntaper, tw, eps, eta)    Saragoni and Hart window with sine end tapers    wind2
    padding(x, n)                                    zero-pad to the next power of two -> (x, n)      padding
    makeitcomplex(x, n)                              complex64 copy of x[:n], imaginary part zero      makeItComplex
    avg(n, s)                                        mean squared amplitude of s[:n]                   avg
    findpeakvalue(n, x)                              largest absolute value of x[:n]                   findPeakValue
    acc2v(acc, dt, rmv_trnd)                         velocity by trapezoidal integration               acc2v
    computefaccn(total_wave, npts, dt, nfreq, freq)  Fourier amplitudes at freq (uses exsim.spectrum.sample)  computeFACCN
    computestochasticwave(...)                       accelerogram of one subfault                      computeStochasticWave

The routines of the same name in the SMSIM port (fork, locate, accsqint, avg_std, dcdt, rmvtrend, get_npw2,
rs_calc, ran1, gasdev) are used from there.

Precision. The Fortran runs in REAL. The sums and products below repeat its operations in float32 in
the same order, so the integer sample counts and delays derived from them come out equal. Library
functions (sin, exp, log, pow) are evaluated in float64 and rounded once to float32, as the
single-precision C functions return the correctly rounded value except in rare ties.
"""

import numpy as np

from smsim.fft import fork
from smsim.fortran_io import fstop, ld_line
from smsim.timedomain import rmvtrend

from . import _f32 as fm
from .source import high_cut, source_const
from .spectrum import sample

F32 = np.float32
_PI_WINDOW = F32(3.141593)  # window uses the literal, wind2 the literal 3.141592654
_PI_WIND2 = F32(3.141592654)


def window(i, nstart, nstop, ntaper):
    """Cosine-tapered box window of unit height at the 1-based sample index i (scalar or array). Ports window.

    0 outside nstart ... nstop, 1 from nstart + ntaper to nstop - ntaper, a half-cosine ramp in the two
    tapers. Differs from smsim wind_box only in pi (the literal 3.141593 here, 4 atan(1) there).
    """
    i = np.asarray(i)
    w = np.zeros(i.shape, dtype=F32)
    inside = (i >= nstart) & (i <= nstop)
    w[inside] = 1.0
    ramp = inside & ~((i >= nstart + ntaper) & (i <= nstop - ntaper))
    if np.any(ramp):
        dum1 = F32(nstop + nstart) / F32(2.0)
        dum2 = F32(nstop - nstart - ntaper) / F32(2.0)
        arg = _PI_WINDOW * (np.abs(i[ramp].astype(F32) - dum1) - dum2) / F32(ntaper)
        w[ramp] = F32(0.5) * (F32(1.0) - fm.sin(arg))
    return w if w.ndim else w[()]


def wind2(i, nstart, nstop, ntaper, tw, eps, eta):
    """Saragoni and Hart (1974) window between nstart + ntaper and nstop - ntaper, sine tapers outside.

    i is the 1-based sample index (scalar or array), tw the duration (s), eps the fraction of tw at
    the peak, eta the fraction of the peak amplitude at tw. The window is 0 outside nstart ... nstop.
    Ports wind2.
    """
    i = np.asarray(i)
    tw, eps, eta = F32(tw), F32(eps), F32(eta)
    w = np.zeros(i.shape, dtype=F32)
    inside = (i >= nstart) & (i <= nstop)
    if not np.any(inside):
        return w if w.ndim else w[()]
    one = F32(1.0)
    b = -eps * fm.log(eta) / (one + eps * (fm.log(eps) - one))
    c = b / (eps * tw)
    a = fm.power(F32(2.7182818) / (eps * tw), b)
    mid = inside & (i >= nstart + ntaper) & (i <= nstop - ntaper)
    lo = inside & (i < nstart + ntaper)
    hi = inside & ~mid & ~lo
    if np.any(mid):
        t = (tw / F32(nstop - nstart - 2 * ntaper)) * (i[mid] - nstart - ntaper + 1).astype(F32)
        w[mid] = a * fm.power(t, b) * fm.exp(-c * t)
    if np.any(lo):
        t1 = tw / F32(nstop - nstart - 2 * ntaper)
        wf = a * fm.power(t1, b) * fm.exp(-c * t1)
        w[lo] = np.abs(fm.sin((i[lo] - nstart).astype(F32) / F32(ntaper) * _PI_WIND2 / F32(2.0))) * wf
    if np.any(hi):
        wf = a * fm.power(tw, b) * fm.exp(-c * tw)
        w[hi] = np.abs(fm.sin((nstop - i[hi]).astype(F32) / F32(ntaper) * _PI_WIND2 / F32(2.0))) * wf
    return w if w.ndim else w[()]


def padding(x, n):
    """Zero-pad x to ncheck = 2**k, the smallest power of two (k >= 1) with ncheck >= n. Ports padding.

    Returns (out, ncheck): out is a float32 copy of x, extended with zeros to ncheck samples if needed,
    with out[n:ncheck] = 0. The input array is not changed. The Fortran arrays hold 70000 samples and
    the routine stops above 131072 points. Here any n is padded.
    """
    x = np.asarray(x, dtype=F32)
    ncheck = 2
    while ncheck < n:
        ncheck *= 2
    out = np.zeros(max(ncheck, len(x)), dtype=F32)
    out[:len(x)] = x
    out[n:ncheck] = 0.0
    return out, ncheck


def makeitcomplex(x, n):
    """complex64 array cx[k] = x[k] + 0i for k < n. Ports makeItComplex."""
    return np.asarray(x[:n], dtype=F32).astype(np.complex64)


def avg(n, s):
    """Mean of |s|^2 over s[:n] (float32 sum in index order). Ports avg."""
    amp = fm.cabs(np.asarray(s[:n], dtype=np.complex64))
    return F32(np.cumsum(amp * amp, dtype=F32)[-1] / F32(n))


def findpeakvalue(n, x):
    """Largest absolute value of x[:n], 0 if all are zero or NaN. Ports findPeakValue."""
    return F32(np.fmax.reduce(np.abs(np.asarray(x[:n], dtype=F32)), initial=F32(0.0)))  # a NaN is never above the peak


def acc2v(acc, dt, rmv_trnd=False):
    """Velocity from acceleration, straight lines between samples, accumulated in float64. Ports acc2v.

    Returns (vel, acc): vel float32 with vel[0] = 0, acc the input, replaced by a copy with the
    straight line through its first and last points removed if rmv_trnd (Fortran replaces it in place).
    """
    acc = np.asarray(acc, dtype=F32)
    if rmv_trnd:
        acc = rmvtrend(acc)
    ddt_2 = 0.5 * float(F32(dt))
    a = acc.astype(float)
    vel = np.zeros(a.size, dtype=F32)
    vel[1:] = np.cumsum((a[:-1] + a[1:]) * ddt_2).astype(F32)
    return vel, acc


def computefaccn(total_wave, npts, dt, nfreq, freq):
    """Fourier amplitude spectrum (cm/s) of total_wave[:npts] sampled at freq. Ports computeFACCN.

    The spectrum dt sqrt(npts) |fork(x)| is formed for bins 0 ... npts/2 (Nyquist set to 0) and passed
    to sample. Bins above the Nyquist keep the time-series values, as in Fortran, where the work
    array spectrum starts as a copy of totalWave. total_wave is not changed.
    """
    dt = F32(dt)
    spectrum = np.array(total_wave[:npts], dtype=F32)
    fft = fork(makeitcomplex(spectrum, npts), -1.0)
    ncall = npts // 2 + 1
    df = F32(1.0) / (dt * F32(npts))
    fft[ncall - 1] = 0
    spectrum[:ncall] = (dt * fm.sqrt(F32(npts))) * fm.cabs(fft[:ncall])
    return sample(spectrum, ncall, df, nfreq, freq)


def computestochasticwave(p, rng, npadl, subfault_moment, subfault_distance, f0main, f0, dur_sub,
                          iflagscalefactor, ifftsub, spectra, stages=None):
    """Accelerogram (cm/s^2, float32, ifftsub samples) of one subfault. Ports computeStochasticWave.

    Windowed Gaussian noise (placed after npadl zeros) is transformed, normalised to unit mean-square
    amplitude, multiplied by the subfault source spectrum and transformed back. Returns
    (seism, hij, c4taper, fc4taper): hij is the scaling factor and the last two are the taper
    constants Fortran leaves in COMMON for sourceSpectra.

    p: object with the COMMON /params/ and /par/ values, named as in Fortran (the Params of
       exsim.params): rho, beta, prtitn, rtp, fs, fmax, akappa, taper, iwind, totalMoment, nsubs, dt, pi.
    npadl: number of zero samples before the noise (int(tpadl/dt)); it is in COMMON /par/ in Fortran.
    rng: smsim.rng.Rng holding iseed and the generator state.
    spectra: callable spectra(f, subfault_distance, const, scaling_factor, subfault_moment, f0,
       c4taper, fc4taper) -> float32 array of sourceSpectra at the frequency array f.
    stages: optional dict that receives noise (windowed noise, ifftsub samples), spectrum (packed
       complex after the first transform), avamp, scaling factor and the spectral amplitudes.
    """
    one = F32(1.0)
    dt = F32(p.dt)
    pi = F32(p.pi)
    n = int(ifftsub)
    tmax = F32(n) * dt
    df = one / tmax
    const = source_const(p)
    nnyq = n // 2 + 1

    dur_sub = F32(dur_sub)
    if dur_sub < 0.0:
        fstop(ld_line("STOPPING!!! Negative duration. Check duration model"))
    ndur = fm.fint(dur_sub / dt)
    ntaper = fm.fint(F32(p.taper) * F32(ndur))
    nstop = fm.wrap32(ndur + ntaper + ntaper)
    if nstop > n:
        fstop(ld_line("PROGRAM STOPS: subsource duration too long."),
              ld_line("Options to fix the problem:"),
              ld_line("1) Increase iFFTsub or dt, or"),
              ld_line("2) Reduce distance to observation point, or"),
              ld_line("3) Change parameters of duration model"))

    s = np.zeros(n, dtype=np.complex64)
    ii = np.arange(1, nstop + 1)
    if p.iwind == 0:
        wnd = window(ii, 1, nstop, ntaper)
    elif p.iwind == 1:
        wnd = wind2(ii, 1, nstop, ntaper, dur_sub, 0.2, 0.2)
    else:
        fstop(ld_line("STOPPING: invalid value of iwind (= ", p.iwind, ")"))
    noise = rng.gasdev_array(nstop)
    s[npadl:npadl + nstop] = (wnd * noise).astype(F32)
    if stages is not None:
        stages["noise"] = s.real.copy()
    s = fork(s, -1.0)
    if stages is not None:
        stages["spectrum"] = s.copy()

    nsubs = F32(p.nsubs)
    total_moment = F32(p.totalMoment)
    average_moment = total_moment / nsubs
    f = np.arange(nnyq, dtype=F32) * df
    if iflagscalefactor == 3:
        scaling = F32(np.sqrt(nsubs)) * (lambda q: q * q)(F32(f0main) / F32(f0))
    else:
        if iflagscalefactor not in (1, 2):
            fstop(ld_line(" ERROR, iflagscalefactor = ", iflagscalefactor),
                  ld_line("; not a legal value; QUITTING!!!"))
        with np.errstate(all="ignore"):
            highc = high_cut(f, p.akappa, p.fmax, pi)
            two_pi_f = F32(2.0) * pi * f
            shape1 = one / (one + fm.power(f / F32(f0main), F32(2.0)))  # **2. is powf
            shape2 = one / (one + fm.power(f / F32(f0), F32(2.0)))
            if iflagscalefactor == 1:
                s1 = const * total_moment * two_pi_f * shape1 * highc
                s2 = const * average_moment * two_pi_f * shape2 * highc
            else:
                s1 = const * total_moment * fm.power(two_pi_f, F32(2.0)) * shape1 * highc
                s2 = const * average_moment * fm.power(two_pi_f, F32(2.0)) * shape2 * highc
        sum1 = np.cumsum(s1 * s1 / nsubs, dtype=F32)[-1]
        sum2 = np.cumsum(s2 * s2, dtype=F32)[-1]
        scaling = F32(np.sqrt(F32(sum1 / sum2)))
    c4taper = F32(np.sqrt(nsubs)) / scaling
    fc4taper = F32(f0) / F32(np.sqrt(c4taper))

    avamp = F32(np.sqrt(avg(nnyq, s)))
    amp = spectra(f, subfault_distance, const, scaling, subfault_moment, f0, c4taper, fc4taper)
    amp = np.asarray(amp, dtype=F32)
    half = (amp * s.real[:nnyq]) / avamp
    halfi = (amp * s.imag[:nnyq]) / avamp
    s2 = np.zeros(n, dtype=np.complex64)
    s2[:nnyq] = half + 1j * halfi
    # s(n + 2 - i) = conjg(s(i)) for i = 2 ... nnyq; the Nyquist bin maps onto itself
    s2[n - np.arange(1, nnyq)] = np.conj(s2[1:nnyq])
    s2[nnyq - 1] = F32(s2[nnyq - 1].real)
    if stages is not None:
        stages["scaled"] = s2.copy()
        stages["avamp"] = avamp
        stages["amp"] = amp.copy()
    s2 = fork(s2, +1.0)
    afact = F32(np.sqrt(F32(n))) / tmax
    seism = (afact * s2.real).astype(F32)
    return seism, F32(scaling), c4taper, fc4taper
