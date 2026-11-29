"""ran1 and gasdev with the exact accept/reject sequence of the Fortran executable, in bulk.

`smsim.rng.Rng` draws one number per Python call (2.5 microseconds for ran1, 11 microseconds for gasdev), so the
noise of one simulation (20000 samples) costs 0.2 s. This module produces the same numbers faster.

1. ran1 is a Bays-Durham shuffle of a linear congruential generator. The shuffle makes each output depend on the
   previous one, so the loop stays sequential. The loop, the Box-Muller pair test and the float32 arithmetic of gasdev
   (v = 2 u - 1, rsq = v1 v1 + v2 v2, reject rsq >= 1 or rsq == 0) are compiled with numba (about 25 ns per accepted pair).
   Without numba the same code runs in Python (about 1 microsecond per draw). The accepted pairs and their order are
   those of `Rng.gasdev`, and the generator state after a call equals the state of `Rng` after the same number of
   deviates (an unused second deviate of a pair is kept as `gset`, as in Fortran).
2. The scale factor sqrt(-2 log(rsq) / rsq) is evaluated with numpy float32 operations. The float32 logarithm is the
   only value that can differ from `Rng`: `GaussStream(exact_crt_log=False)` rounds a float64 logarithm to float32, which
   differs from the C-runtime logf by at most 1 ulp (6e-8 relative) in about 0.1 percent of the deviates.
   `exact_crt_log=True` calls the C runtime for the elements near a rounding midpoint (smsim.f32math.vlogf) and then
   equals `Rng` bit for bit, at about 0.3 microsecond per deviate.

Use one stream either for gasdev or for ran1 (`uniform`), not both.
"""

import numpy as np

try:  # numba is optional
    from numba import njit

    HAVE_NUMBA = True
except ImportError:  # pragma: no cover
    HAVE_NUMBA = False
    import warnings

    warnings.warn("numba is not installed: smsim.fast runs its random-number, oscillator-response and sum loops in Python, "
                  "20 to 100 times slower than with numba (pip install numba). The results are the same.", RuntimeWarning,
                  stacklevel=2)

    def njit(*a, **k):  # noqa: D401
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

F = np.float32
IA, IM, IQ, IR, NTAB = 16807, 2147483647, 127773, 2836, 32
NDIV = 1 + (IM - 1) // NTAB
AM = F(1.0) / F(IM)  # Fortran 1./IM: 2**-31 as REAL
RNMX = F(1.0) - F(1.2e-7)


@njit(cache=True)
def _ran1_next(iv, idum, iy):
    """One ran1 step on the state (idum, iy) and the shuffle table iv. Returns the new (idum, iy); iy is the output."""
    if idum <= 0 or iy == 0:
        idum = max(-idum, 1)
        for j in range(NTAB + 8, 0, -1):
            k = idum // IQ
            idum = IA * (idum - k * IQ) - IR * k
            if idum < 0:
                idum += IM
            if j <= NTAB:
                iv[j - 1] = idum
        iy = iv[0]
    k = idum // IQ
    idum = IA * (idum - k * IQ) - IR * k
    if idum < 0:
        idum += IM
    j = iy // NDIV
    iy = iv[j]
    iv[j] = idum
    return idum, iy


@njit(cache=True)
def _ran1_fill(iv, sc, out):
    """Fill out (int64) with successive iy values of ran1. sc = [idum, iy] is updated in place."""
    idum = sc[0]
    iy = sc[1]
    for n in range(out.shape[0]):
        idum, iy = _ran1_next(iv, idum, iy)
        out[n] = iy
    sc[0] = idum
    sc[1] = iy


@njit(cache=True)
def _pairs_fill(iv, sc, v1o, v2o, rsqo):
    """Draw uniform pairs until v1o.size pairs pass the gasdev test; store v1, v2 and rsq of the accepted pairs (float32).

    The statements and their float32 rounding are those of gasdev: v = 2 u - 1, rsq = v1 v1 + v2 v2, rejection of
    rsq >= 1 and rsq == 0. The generator ends in the state of Fortran after the last accepted pair.
    """
    f1 = np.float32(1.0)
    f2 = np.float32(2.0)
    am = np.float32(AM)
    rnmx = np.float32(RNMX)
    idum = sc[0]
    iy = sc[1]
    got = 0
    m = v1o.shape[0]
    while got < m:
        idum, iy = _ran1_next(iv, idum, iy)
        u1 = min(am * np.float32(iy), rnmx)
        idum, iy = _ran1_next(iv, idum, iy)
        u2 = min(am * np.float32(iy), rnmx)
        v1 = f2 * u1 - f1
        v2 = f2 * u2 - f1
        rsq = v1 * v1 + v2 * v2
        if rsq >= f1 or rsq == np.float32(0.0):
            continue
        v1o[got] = v1
        v2o[got] = v2
        rsqo[got] = rsq
        got += 1
    sc[0] = idum
    sc[1] = iy


class GaussStream:
    """Bulk ran1 and gasdev from a seed, with the numbers of `smsim.rng.Rng` (see the module docstring).

    iseed is the value `smsim.rng.iseed_from_seed(params.seed)` returns (a non-positive integer). After any call the
    generator is in the state that `Rng` has after drawing the same numbers (the unused second deviate of a pair is
    kept as `gset`, as Fortran does).
    """

    def __init__(self, iseed, exact_crt_log=False):
        iseed = int(iseed)
        if iseed == -2147483648:  # -idum wraps around in 32-bit arithmetic and max(., 1) then gives 1
            iseed = 0
        self.iv = np.zeros(NTAB, dtype=np.int64)
        self.sc = np.array([iseed, 0], dtype=np.int64)
        self.exact_crt_log = exact_crt_log
        self._gset = None  # the second deviate of the last pair, if it has not been returned yet

    # -- uniform deviates -----------------------------------------------------------------------------
    def uniform(self, n):
        """The next n ran1 values (float32, in (0, 1))."""
        iy = np.empty(n, dtype=np.int64)
        _ran1_fill(self.iv, self.sc, iy)
        return np.minimum(AM * iy.astype(F), RNMX).astype(F)

    # -- normal deviates ------------------------------------------------------------------------------
    def _log(self, x):
        if self.exact_crt_log:
            from ..f32math import vlogf

            return vlogf(x)
        with np.errstate(all="ignore"):
            return np.log(x.astype(np.float64)).astype(F)

    def gasdev(self, n):
        """The next n gasdev values (float32): zero mean, unit variance, in the order of `Rng.gasdev`."""
        out = np.empty(n, dtype=F)
        k = 0
        if self._gset is not None and n > 0:
            out[0] = self._gset
            self._gset = None
            k = 1
        npairs = (n - k + 1) // 2
        if npairs:
            v1 = np.empty(npairs, dtype=F)
            v2 = np.empty(npairs, dtype=F)
            rsq = np.empty(npairs, dtype=F)
            _pairs_fill(self.iv, self.sc, v1, v2, rsq)
            with np.errstate(all="ignore"):
                fac = np.sqrt(F(-2.0) * self._log(rsq) / rsq)
            first = v2 * fac
            second = v1 * fac
            m = n - k
            out[k:k + (m + 1) // 2 * 2:2] = first[:(m + 1) // 2]
            out[k + 1:k + 1 + m // 2 * 2:2] = second[:m // 2]
            if m % 2:
                self._gset = second[-1]
        return out
