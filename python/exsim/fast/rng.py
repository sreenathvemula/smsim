"""ran1 and gasdev of Numerical Recipes with the accept and reject sequence of the Fortran program, in bulk.

The generator is a Bays-Durham shuffle of a linear congruential generator, so every output depends on the previous
one and the loop stays sequential. The loop runs compiled when numba is installed (about 25 ns per normal deviate)
and in plain Python otherwise (about 3 microseconds per deviate, which makes the fast path slow but still correct).

The integer state and the float32 arithmetic of ran1 and of the gasdev rejection test (v = 2u - 1, rsq = v1 v1 + v2 v2,
reject rsq >= 1 or rsq == 0) are those of the Fortran code, so the same seed gives the same uniform numbers and the
same accepted pairs. The scale factor sqrt(-2 log(rsq)/rsq) takes the logarithm from float64 rounded to float32, which
differs from the C-runtime logf in the last bit for about 0.1 percent of the deviates (relative 6e-8). It can not shift
the sequence, because the logarithm is not part of the rejection test.

State layout: iv (32 shuffle values), sc = [idum, iy, iset] and gs = [gset], as the SAVE variables of Fortran.
"""

import numpy as np

try:  # numba is optional
    from numba import njit

    HAVE_NUMBA = True
except ImportError:  # pragma: no cover
    HAVE_NUMBA = False

    def njit(*a, **k):
        if a and callable(a[0]):
            return a[0]
        return lambda f: f

F32 = np.float32
IA, IM, IQ, IR, NTAB = 16807, 2147483647, 127773, 2836, 32
NDIV = 1 + (IM - 1) // NTAB
AM = F32(1.0) / F32(IM)
RNMX = F32(1.0) - F32(1.2e-7)
_ONE = F32(1.0)
_TWO = F32(2.0)
_M2 = F32(-2.0)
_ZERO = F32(0.0)


@njit(cache=True)
def _ran1(iv, sc):
    """One ran1 step. Returns the uniform deviate in (0, 1) as float32; sc = [idum, iy, iset] is updated."""
    idum = sc[0]
    iy = sc[1]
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
    sc[0] = idum
    sc[1] = iy
    r = AM * np.float32(iy)
    if r > RNMX:
        r = RNMX
    return r


@njit(cache=True)
def _gasdev(iv, sc, gs):
    """One gasdev step (Box-Muller with rejection). Returns a float32 normal deviate."""
    if sc[0] < 0:
        sc[2] = 0
    if sc[2] == 0:
        while True:
            v1 = _TWO * _ran1(iv, sc) - _ONE
            v2 = _TWO * _ran1(iv, sc) - _ONE
            rsq = v1 * v1 + v2 * v2
            if not (rsq >= _ONE or rsq == _ZERO):
                break
        fac = np.sqrt(_M2 * np.float32(np.log(np.float64(rsq))) / rsq)
        gs[0] = v1 * fac
        sc[2] = 1
        return v2 * fac
    sc[2] = 0
    return gs[0]


@njit(cache=True)
def _draw(iv, sc, gs, counts, nsims, noise, u):
    """For each simulation and each subfault in order: counts[k] normal deviates into noise, then one uniform into u[s, k]."""
    pos = 0
    for s in range(nsims):
        for k in range(counts.shape[0]):
            for _ in range(counts[k]):
                noise[pos] = _gasdev(iv, sc, gs)
                pos += 1
            u[s, k] = _ran1(iv, sc)


@njit(cache=True)
def _gasdev_fill(iv, sc, gs, out):
    for t in range(out.shape[0]):
        out[t] = _gasdev(iv, sc, gs)


@njit(cache=True)
def _ran1_fill(iv, sc, out):
    for t in range(out.shape[0]):
        out[t] = _ran1(iv, sc)


class FastRng:
    """Generator state of the run. Build it from the smsim.rng.Rng of the Params to continue its sequence."""

    def __init__(self, idum=0, iv=None, iy=0, iset=0, gset=0.0):
        idum = int(idum)
        if idum == -2147483648:  # -idum wraps around in 32-bit arithmetic and max(., 1) gives 1
            idum = 0
        self.iv = np.zeros(NTAB, dtype=np.int64) if iv is None else np.array(iv, dtype=np.int64)
        self.sc = np.array([idum, iy, iset], dtype=np.int64)
        self.gs = np.array([gset], dtype=F32)

    @classmethod
    def from_rng(cls, rng):
        """State of a smsim.rng.Rng (its idum, shuffle table, iy and gasdev pair state)."""
        return cls(rng.idum, rng.iv, rng.iy, rng.iset, float(rng.gset))

    @property
    def idum(self):
        return int(self.sc[0])

    def ran1(self):
        """Next uniform deviate (float32)."""
        return _ran1(self.iv, self.sc)

    def uniform(self, n):
        out = np.empty(n, dtype=F32)
        _ran1_fill(self.iv, self.sc, out)
        return out

    def gasdev(self, n):
        out = np.empty(n, dtype=F32)
        _gasdev_fill(self.iv, self.sc, self.gs, out)
        return out

    def draw(self, counts, nsims):
        """Draws of nsims simulations of the subfaults with the sample counts `counts`: (noise, u).

        noise is the float32 concatenation, simulation by simulation and subfault by subfault, of counts[k]
        normal deviates. u[s, k] is the uniform deviate that follows the noise of subfault k (the random delay).
        """
        counts = np.asarray(counts, dtype=np.int64)
        counts = np.maximum(counts, 0)
        noise = np.empty(int(counts.sum()) * nsims, dtype=F32)
        u = np.empty((nsims, counts.size), dtype=F32)
        _draw(self.iv, self.sc, self.gs, counts, nsims, noise, u)
        return noise, u
