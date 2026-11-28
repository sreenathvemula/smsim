"""Response spectrum of the summed accelerogram (port of computeResponse from exsim_dmb.for).

computeresponse(a, dt, dur, damp, nfreq, freq) -> psa
    Peak pseudo-acceleration (cm/s^2, float32) of damped oscillators at freq (Hz) for the
    acceleration series a (cm/s^2, float32).
Side effect, as in Fortran: samples n + 1 ... ntime of a are set to zero, with n = int(dur/dt) and
ntime = int((dur + 5)/dt). The main program calls it with dur = (npts - 1) dt - 5, so the last 5
seconds of the series are zeroed (the FAS computed afterwards from the same array sees the zeros).
"""

import numpy as np

from smsim.f32math import pi as _pi32

from . import _f32 as fm
from smsim.oscillator import rdrvaa

F32 = np.float32


def _coefficients(omega, damp, dt):
    """Coefficients of rdrvaa in double precision with IEEE division, sqrt, exp, sin and cos (0/0 and the square root
    of a negative number give NaN, x/0 gives Infinity), as the compiled Fortran does. Order: a11, a12, a21, a22,
    b11, b12, b21, b22, om2, d3."""
    omega, damp, dt = (np.float64(float(F32(v))) for v in (omega, damp, dt))
    with np.errstate(all="ignore"):
        d2 = np.sqrt(1.0 - damp * damp)
        bom = damp * omega
        d3 = 2.0 * bom
        omd = omega * d2
        om2 = omega * omega
        c1 = 1.0 / om2
        omt = omega * dt
        omdt = omd * dt
        c2 = 2.0 * damp / (om2 * omt)
        c3 = c1 + c2
        c4 = 1.0 / (omega * omt)
        ee = np.exp(-(damp * omt))
        ss = np.sin(omdt) * ee
        cc = np.cos(omdt) * ee
        s1 = ss / omd
        s2 = s1 * bom
        s3 = s2 + cc
        s4 = c4 * (1.0 - s3)
        s5 = s1 * c4 + c2
        return [float(v) for v in (s3, s1, -om2 * s1, cc - s2, s3 * c3 - s5, -c2 * s3 + s5 - c1, -s1 + s4, -s4,
                                   om2, d3)]


def _rdrvaa_loop(acc, c):
    """The loop of rdrvaa, sample by sample as in Fortran. A NaN state is never larger than the peak so far, an
    Infinity is. Returns the peak relative displacement (rv and aa are not needed by computeResponse)."""
    a11, a12, a21, a22, b11, b12, b21, b22, _om2, _d3 = c
    a = np.asarray(acc, dtype=np.float64).tolist()
    y = ydot = 0.0
    rd = 0.0
    for i in range(len(a) - 1):
        y1 = a11 * y + a12 * ydot + b11 * a[i] + b12 * a[i + 1]
        ydot = a21 * y + a22 * ydot + b21 * a[i] + b22 * a[i + 1]
        y = y1
        z = abs(y)
        if z > rd:
            rd = z
    return rd


def _peak_displacement(acc, omega, damp, dt):
    """rd of rdrvaa(acc, omega, damp, dt) with zero initial state. The recursive-filter port of smsim.oscillator is
    used when the coefficients and the series are finite, the sample loop otherwise."""
    c = _coefficients(omega, damp, dt)
    if np.all(np.isfinite(c)) and np.all(np.isfinite(acc)):
        return rdrvaa(acc, omega, damp, dt)[0]
    return _rdrvaa_loop(acc, c)


def computeresponse(a, dt, dur, damp, nfreq, freq):
    """PSA at nfreq frequencies; a is changed in place as described above. Ports computeResponse.

    damp is the percent of critical damping. rs_calc is called without straight-line interpolation,
    with zero initial displacement and velocity.
    """
    dt, dur, damp = F32(dt), F32(dur), F32(damp)
    pi = _pi32()
    damp_fraction = damp * F32(0.01)
    maxtim = dur + F32(5.0)
    n = fm.fint(dur / dt)
    ntime = fm.fint(maxtim / dt)
    a[n:ntime] = 0.0
    psa = np.zeros(nfreq, dtype=F32)
    acc = a[:ntime]
    for k in range(nfreq):
        omega = F32(2.0) * pi * F32(freq[k])
        sd = _peak_displacement(acc, omega, damp_fraction, dt)
        with np.errstate(all="ignore"):
            psa[k] = F32(F32(F32(sd) * omega) * omega)
    return psa
