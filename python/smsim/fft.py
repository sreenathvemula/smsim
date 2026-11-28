"""Single-precision FFTs: Numerical Recipes four1 and realft, avgsq_realft, and the Brenner-Claerbout fork.

Public API
    fork(cx, signi)       complex64 array of length lx (a power of 2), scaled by sqrt(1/lx); equal to the Fortran FORK bit for bit
    four1(data, isign)    complex FFT of an interleaved (re, im) float32 array, unnormalised
    realft(data, isign)   FFT of a real series packed as in Numerical Recipes (see below)
    avgsq_realft(s)       mean of squared spectral amplitude, excluding the DC and Nyquist values

Convention (Boore's copy of Numerical Recipes). isign = +1 is the forward transform with kernel
exp(+2 pi i j k / N), so for a real series x it returns the complex conjugate of numpy.fft.rfft(x).
isign = -1 is the unnormalised inverse: realft(realft(x, +1), -1) = (N / 2) x. The packed spectrum
holds bin k at data[2k], data[2k + 1] (real, imaginary) for k = 1 ... N/2 - 1 (0-based), with the real
DC value in data[0] and the real Nyquist value in data[1]. Bin k is at frequency k / (N dt).

Why a port and not numpy.fft. The Fortran executable runs in float32, with twiddle factors from a
double-precision recurrence rounded to float32. This module repeats the same operations in the same
order on float32 arrays, so that the result agrees with the executable to float32 rounding (in
practice bit for bit, checked on n = 8 ... 131072). A float64 FFT would differ from it by about 1e-6 of the largest amplitude,
which exceeds rtol 1e-5 for samples far below the peak. Arrays are processed stage by stage, not
element by element.

Convention. FORK computes cx(k) = sqrt(1/lx) * sum_j cx(j) exp(2 pi i signi (j-1)(k-1) / lx). With signi = -1
and a real series y this is dt-scaled so that F(w) = dt sqrt(lx) cx(k) is the continuous Fourier amplitude
at f = (k-1)/(lx dt), k = 1 ... lx/2 + 1 (Fortran numbering), that is index k = 0 ... lx/2 here. The
result for signi = -1 is the complex conjugate of the one for signi = +1 on real input, so
abs(fork(y, -1)) = abs(fork(y, +1)) = sqrt(1/lx) abs(numpy.fft.fft(y)).

The butterfly stages repeat the Fortran operations on complex64 arrays. The twiddle factor of
each stage is cexp(i pi signi (m-1) / l) evaluated in float32, as in the Fortran, so the result agrees
with the executable to float32 rounding.
"""

import math
from functools import lru_cache

import numpy as np

_f32 = np.float32


@lru_cache(maxsize=None)
def _bitrev(nn):
    """Index permutation applied by the first loop of four1 (bit reversal of nn complex points)."""
    bits = nn.bit_length() - 1
    idx = np.arange(nn)
    rev = np.zeros(nn, dtype=np.int64)
    for b in range(bits):
        rev |= ((idx >> b) & 1) << (bits - 1 - b)
    return rev


@lru_cache(maxsize=None)
def _twiddle(h, isign):
    """float32 (wr, wi) for the h butterflies of one four1 stage, from the double recurrence of four1."""
    theta = 6.28318530717959 / (isign * 2 * h)
    wpr = -2.0 * math.sin(0.5 * theta) ** 2
    wpi = math.sin(theta)
    wr, wi = 1.0, 0.0
    out = np.empty((2, h))
    for k in range(h):
        out[0, k] = wr
        out[1, k] = wi
        wtemp = wr
        wr = wr * wpr - wi * wpi + wr
        wi = wi * wpr + wtemp * wpi + wi
    out = out.astype(_f32)
    out.setflags(write=False)
    return out


def four1(data, isign):
    """Complex FFT of nn points held as interleaved float32 pairs; ports four1 (nn = len(data)/2).

    Returns a new float32 array. isign = +1 or -1, no normalisation. nn must be a power of two.
    """
    data = np.asarray(data, dtype=_f32)
    nn = data.size // 2
    if nn < 1 or nn & (nn - 1):
        raise ValueError("four1 needs a power-of-two number of complex points")
    perm = _bitrev(nn)
    re = np.ascontiguousarray(data[0::2][perm])
    im = np.ascontiguousarray(data[1::2][perm])
    h = 1
    while h < nn:  # Fortran mmax = 2h (array units); butterflies pair complex points k and k + h
        wr, wi = _twiddle(h, isign)
        re3 = re.reshape(-1, 2, h)
        im3 = im.reshape(-1, 2, h)
        lo_r, hi_r = re3[:, 0, :].copy(), re3[:, 1, :].copy()
        lo_i, hi_i = im3[:, 0, :].copy(), im3[:, 1, :].copy()
        tempr = wr * hi_r - wi * hi_i
        tempi = wr * hi_i + wi * hi_r
        re3[:, 1, :] = lo_r - tempr
        im3[:, 1, :] = lo_i - tempi
        re3[:, 0, :] = lo_r + tempr
        im3[:, 0, :] = lo_i + tempi
        h *= 2
    out = np.empty(2 * nn, dtype=_f32)
    out[0::2] = re
    out[1::2] = im
    return out


@lru_cache(maxsize=None)
def _realft_twiddle(n, isign):
    """float32 (wr, wi) for i = 2 ... n/4 of realft."""
    theta = 3.141592653589793 / (n // 2)
    if isign != 1:
        theta = -theta
    wpr = -2.0 * math.sin(0.5 * theta) ** 2
    wpi = math.sin(theta)
    wr = 1.0 + wpr
    wi = wpi
    m = max(n // 4 - 1, 0)
    out = np.empty((2, m))
    for k in range(m):
        out[0, k] = wr
        out[1, k] = wi
        wtemp = wr
        wr = wr * wpr - wi * wpi + wr
        wi = wi * wpr + wtemp * wpi + wi
    out = out.astype(_f32)
    out.setflags(write=False)
    return out


def realft(data, isign):
    """FFT of a real series of n float32 values (n a power of two, n >= 4); ports realft.

    isign = +1: forward transform of the series into the packed spectrum described in the module
    docstring. isign = -1: inverse of that packing, scaled so that the round trip multiplies by n/2.
    Returns a new float32 array of length n.
    """
    d = np.array(data, dtype=_f32)
    n = d.size
    c1 = _f32(0.5)
    if isign == 1:
        c2 = _f32(-0.5)
        d = four1(d, +1)
    else:
        c2 = _f32(0.5)
    if n >= 8:
        wr, wi = _realft_twiddle(n, isign)
        i = np.arange(2, n // 4 + 1)
        a1, a2 = d[2 * i - 2].copy(), d[2 * i - 1].copy()  # Fortran data(i1), data(i2)
        a3, a4 = d[n + 2 - 2 * i].copy(), d[n + 3 - 2 * i].copy()  # data(i3), data(i4)
        h1r = c1 * (a1 + a3)
        h1i = c1 * (a2 - a4)
        h2r = -c2 * (a2 + a4)
        h2i = c2 * (a1 - a3)
        d[2 * i - 2] = h1r + wr * h2r - wi * h2i
        d[2 * i - 1] = h1i + wr * h2i + wi * h2r
        d[n + 2 - 2 * i] = h1r - wr * h2r + wi * h2i
        d[n + 3 - 2 * i] = -h1i + wr * h2i + wi * h2r
    if isign == 1:
        h1r = d[0]
        d[0] = h1r + d[1]
        d[1] = h1r - d[1]
    else:
        h1r = d[0]
        d[0] = c1 * (h1r + d[1])
        d[1] = c1 * (h1r - d[1])
        d = four1(d, -1)
    return d


def avgsq_realft(s):
    """Mean squared amplitude of a packed spectrum, bins 1 ... n/2 - 1 only (not DC, not Nyquist).

    Ports avgsq_realft. The Fortran sum runs in float32 in the order re^2, im^2 of bin 1, bin 2, ...
    The cumulative sum below keeps that order, so the float32 rounding is the same.
    """
    s = np.asarray(s, dtype=_f32)
    npts = s.size
    sq = s[2:npts] * s[2:npts]
    total = np.cumsum(sq, dtype=_f32)[-1]
    return _f32(total / _f32(npts // 2 - 1))


def fork(cx, signi):
    """Scaled complex FFT of cx (power-of-2 length lx); returns a new complex64 array. Ports FORK."""
    cx = np.asarray(cx, dtype=np.complex64)
    lx = cx.size
    if lx & (lx - 1):
        raise ValueError("fork needs a power-of-2 length")
    pi = _f32(4.0) * np.arctan(_f32(1.0))  # pi = 4.0*atan(1.0), REAL
    sc = np.sqrt(_f32(1.0) / _f32(lx))
    # First loop: bit-reversal permutation with every element scaled once by sc.
    x = (cx[_bitrev(lx)] * sc).astype(np.complex64)
    l = 1
    while l < lx:
        istep = 2 * l
        temp = pi * _f32(signi) / _f32(l)
        m = np.arange(l, dtype=_f32)  # (m-1) of the Fortran loop, REAL
        # carg = (0,1)*temp*(m-1); cexp(carg) = cos(arg) + i sin(arg) of the float32 argument
        arg = (_f32(1.0) * temp * m).astype(_f32)
        # cexpf of the C runtime returns the correctly rounded float32 cosine and sine of the argument (checked bit for bit
        # against the Fortran FORK for n = 8 ... 65536), which a float64 cos and sin rounded once give. numpy's float32 cos
        # and sin differ from them in the last bit.
        arg64 = arg.astype(np.float64)
        c = np.cos(arg64).astype(_f32)[None, :]
        sn = np.sin(arg64).astype(_f32)[None, :]
        v = x.reshape(-1, istep)
        a, b = v[:, :l], v[:, l:]
        # complex product in separate float32 operations (re = cr*br - ci*bi, im = cr*bi + ci*br), as the compiled
        # Fortran does it; a complex64 array product may use fused multiply-add instructions
        ctemp = np.empty(b.shape, dtype=np.complex64)
        ctemp.real = c * b.real - sn * b.imag
        ctemp.imag = c * b.imag + sn * b.real
        v[:, l:] = a - ctemp
        v[:, :l] = a + ctemp
        l = istep
    return x
