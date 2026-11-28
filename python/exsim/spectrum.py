"""Sampling of a Fourier amplitude spectrum at the response-spectrum frequencies.

Public API
    sample(x, npts, df, nfreq, freq) -> FA   root of the mean square of five spectral values around each frequency   sample

x is the amplitude spectrum, x[k-1] at frequency (k-1) df (k = 1 ... ncall in Fortran numbering).
"""

import numpy as np

F = np.float32


def sample(x, npts, df, nfreq, freq):
    """Sample the spectrum x at freq[0:nfreq] (Hz). Ports sample. Returns a float32 array of length nfreq.

    For each frequency, itarg = int(freq/df) + 1 is the 1-based bin. A frequency with itarg < 4 gives -9.999.
    Otherwise FA = sqrt(sum over bins itarg-2 ... itarg+2 of 0.2 x**2), or -9.999 if that sum is 0.
    npts is not used by Fortran either (it only dimensions the caller's array): a bin beyond len(x) raises IndexError,
    where Fortran reads whatever follows the array.
    """
    x = np.asarray(x, dtype=F)
    freq = np.asarray(freq, dtype=F)[:nfreq]
    fa = np.zeros(nfreq, dtype=F)
    with np.errstate(all="ignore"):
        ratio = freq / F(df)
    itarg = np.trunc(ratio.astype(np.float64)).astype(np.int64) + 1  # ifix(freq/df) + 1
    ok = itarg >= 4
    fa[~ok] = F(-9.999)
    if np.any(ok):
        t = itarg[ok]
        s = np.zeros(t.shape, dtype=F)
        for ii in range(-2, 3):
            xv = x[t + ii - 1]
            s = F(0.2) * xv * xv + s
        fa[ok] = np.where(s == 0, F(-9.999), np.sqrt(s)).astype(F)
    return fa
