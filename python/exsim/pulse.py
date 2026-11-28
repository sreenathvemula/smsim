"""Mavroeidis and Papageorgiou (2003) velocity pulse added to the simulated acceleration (iPapaFlag = 1).

Public API (REAL float32)
    mavropapa(total_wave, npts, papa_gama, papa_nu, papa_t0, amag, papa_peak, dt)
                                                  -> (total_wave, npts)                                       MavroPapa

mavropapa replaces the amplitude of the stochastic spectrum by | |A_stochastic| - |A_pulse| |, keeps its phase,
transforms back and adds the pulse. The pulse has period Tp = 10**(-2.9 + 0.5 amag) and frequency Fp = 1/Tp.
papa_nu enters the sine and cosine as in the Fortran, without conversion from degrees. Arrays are sized from the
input, so the Fortran limit of 70000 samples does not apply. The Fortran loop that makes the spectrum Hermitian also
writes element npts + 1, which is not used afterwards and is not kept. The peak of total_wave that Fortran computes at
the start is not used and is not computed. The padding and complex conversion are exsim.timeseries.padding and
makeitcomplex.
"""

import numpy as np

from smsim.fft import fork

from . import _f32 as fm
from .timeseries import makeitcomplex, padding

F = np.float32


def pulse_series(n, papa_gama, papa_nu, papa_t0, amag, papa_peak, dt):
    """The velocity-pulse acceleration series of MavroPapa on n samples (float32): the time-domain part of the routine."""
    pi = fm.pi()
    two = F(2.0)
    gama, nu, t0, peak, dt = F(papa_gama), F(papa_nu), F(papa_t0), F(papa_peak), F(dt)
    tp = fm.power(F(10.0), F(-2.9) + F(0.5) * F(amag))  # 10**(-2.9+0.5*aMag), REAL exponent
    fp = F(1.0) / tp
    t = np.arange(n, dtype=F) * dt  # (i-1)*dt
    pulse = np.zeros(n, dtype=F)
    with np.errstate(all="ignore"):
        inside = (t >= (t0 - gama / two / fp)) & (t <= (t0 + gama / two / fp))
        tt = t[inside]
        arg1 = two * pi * fp * (tt - t0)
        c1 = peak * pi * fp / gama
        c2 = fm.sin(arg1 / gama) * fm.cos(arg1 + nu)
        c3 = gama * fm.sin(arg1 + nu)
        c4 = F(1.0) + fm.cos(arg1 / gama)
        pulse[inside] = (c1 * (c2 + c3 * c4)).astype(F)
    return pulse


def mavropapa(total_wave, npts, papa_gama, papa_nu, papa_t0, amag, papa_peak, dt):
    """Add the Mavroeidis and Papageorgiou pulse to total_wave[0:npts] (float32). Ports MavroPapa.

    Returns (new total_wave array, npts after padding). The input array is not changed.
    """
    pi = fm.pi()
    n = npts
    pulse = pulse_series(n, papa_gama, papa_nu, papa_t0, amag, papa_peak, dt)

    # the stochastic series to the frequency domain
    wave, n = padding(total_wave, n)
    ctotal = fork(makeitcomplex(wave, n), -1.0)

    # the pulse to the frequency domain
    pulse, n = padding(pulse, n)
    cpulse = fork(makeitcomplex(pulse, n), -1.0)

    # keep the phase of the stochastic spectrum, amplitude ||A| - |A_pulse||
    re = ctotal.real
    im = ctotal.imag
    with np.errstate(all="ignore"):
        ph = fm.atan(im / re)
        phase = np.where(re >= 0, ph, ph + pi).astype(F)
    amp = np.abs(fm.cabs(ctotal) - fm.cabs(cpulse)).astype(F)
    x = (amp * fm.cos(phase)).astype(F)
    y = (amp * fm.sin(phase)).astype(F)
    ctemp = (x + 1j * y).astype(np.complex64)
    # element n/2+1 (1-based) times (1,0), then the upper half is the conjugate of the lower half
    half = n // 2
    ctemp[half] = ctemp[half] * np.complex64(1.0 + 0.0j)
    ctemp[half + 1:n] = np.conj(ctemp[half - 1:0:-1])  # i = 2 ... n/2: ctemp(n+2-i) = conjg(ctemp(i)); i = 1 writes element n+1
    ctemp[half] = np.conj(ctemp[half])  # i = n/2+1 maps onto itself
    cres = fork(ctemp, 1.0)
    out = (cres.real + pulse[:n]).astype(F)
    return out, n
