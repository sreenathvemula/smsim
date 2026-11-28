"""Random numbers that reproduce SMSIM's Fortran sequence (ran1 and gasdev of Numerical Recipes).

The generator state (the integer idum, the shuffle table iv, iy, and the gasdev pair state) lives
in an Rng object, where Fortran keeps it in SAVE variables and in the COMMON variable iseed.
Integer arithmetic is exact. Outputs and the gasdev rejection test use float32, as in Fortran,
so that a rare accept or reject cannot differ from the Fortran run.
gasdev needs a float32 log. The Fortran exe uses the logf of the C runtime (ucrtbase.dll on Windows), which is not
always correctly rounded, so gasdev calls the same function through ctypes (f32math.logf) and equals the Fortran value
bit for bit. Without that library (SMSIM_NO_CRT set, or no C library found) it rounds a float64 logarithm, and about
0.1 percent of deviates then differ by up to 2 ulp.
"""

import time

import numpy as np

from .f32math import ifix, logf, sqrtf, wrap32

_f32 = np.float32

IA, IM, IQ, IR, NTAB = 16807, 2147483647, 127773, 2836, 32
NDIV = 1 + (IM - 1) // NTAB
AM = _f32(1.0) / _f32(IM)  # Fortran 1./IM: IM converted to REAL, giving 2**-31
RNMX = _f32(1.0) - _f32(1.2e-7)


def iseed_from_seed(seed, icount=None):
    """Return the initial iseed that acc_ts, gm_td and a_ts_drvr derive from the params seed.

    Fortran: iseed = -abs(icount) if seed == -999 (icount from SYSTEM_CLOCK), else -abs(seed),
    where seed is REAL and iseed INTEGER, so a fractional seed is truncated toward zero.
    A negative iseed makes the first ran1 call start a new series.
    """
    if seed == -999:
        if icount is None:
            icount = int(time.time() * 1000) % IM
        return -abs(int(icount))
    # REAL seed: -abs(seed) is a REAL, converted to INTEGER by truncation. A value outside the 32-bit range
    # (and NaN) gives -2147483648, which is what the x86 conversion instruction returns.
    return ifix(-abs(_f32(seed)))


class Rng:
    """State of ran1/gasdev for one run. Ports ran1 and gasdev (td_subs_from_make_file.for)."""

    def __init__(self, iseed):
        self.idum = int(iseed)
        self.iv = [0] * NTAB
        self.iy = 0
        self.iset = 0
        self.gset = _f32(0.0)

    def ran1(self):
        """Uniform deviate in (0, 1) as float32; the shuffled generator of Numerical Recipes."""
        if self.idum <= 0 or self.iy == 0:
            self.idum = max(wrap32(-self.idum), 1)  # -(-2147483648) wraps around to -2147483648, so idum = 1
            for j in range(NTAB + 8, 0, -1):  # warm up, filling the table with the last NTAB values
                k = self.idum // IQ
                self.idum = IA * (self.idum - k * IQ) - IR * k
                if self.idum < 0:
                    self.idum += IM
                if j <= NTAB:
                    self.iv[j - 1] = self.idum
            self.iy = self.iv[0]
        k = self.idum // IQ
        self.idum = IA * (self.idum - k * IQ) - IR * k
        if self.idum < 0:
            self.idum += IM
        j = self.iy // NDIV  # Fortran j = 1 + iy/NDIV, here 0-based
        self.iy = self.iv[j]
        self.iv[j] = self.idum
        return min(AM * _f32(self.iy), RNMX)

    def gasdev(self):
        """Normal deviate (zero mean, unit variance) as float32, Box-Muller with rejection."""
        if self.idum < 0:
            self.iset = 0
        if self.iset == 0:
            while True:
                v1 = _f32(2.0) * self.ran1() - _f32(1.0)
                v2 = _f32(2.0) * self.ran1() - _f32(1.0)
                rsq = v1 * v1 + v2 * v2
                if not (rsq >= _f32(1.0) or rsq == _f32(0.0)):
                    break
            # fac = sqrt(-2.*log(rsq)/rsq) with logf of the C runtime and sqrtf
            fac = sqrtf(_f32(-2.0) * logf(rsq) / rsq)
            self.gset = v1 * fac
            self.iset = 1
            return v2 * fac
        self.iset = 0
        return self.gset

    def ran1_array(self, n):
        """n successive ran1 values as a float32 array."""
        return np.array([self.ran1() for _ in range(n)], dtype=np.float32)

    def gasdev_array(self, n):
        """n successive gasdev values as a float32 array."""
        return np.array([self.gasdev() for _ in range(n)], dtype=np.float32)
