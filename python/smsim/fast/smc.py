"""Fast series lines for the SMC file writer (`smsim.smcio.series_lines`).

The series of an SMC file is 8 values per line in ES10.4E1 (or 5 per line in ES14.7E1 for precision "HIGH"). The reference formats
every value with Python calls (about 1 microsecond each, 0.1 s for the 131072 values of a series of ENA at dt = 0.001). Here a numba
kernel writes the characters of all fields at once. The headers, the comments and the peak value are written by the reference
`smc_write`, which calls `series_lines`; `use_fast` replaces that function.

The kernel scales |x| by a power of ten to an integer of dec + 1 digits, rounds it half to even and writes the characters. The scaling
is exact for float32 values in the cases where a tie (a sixth digit 5 and nothing after it) can occur, so the digits are those of
Python's `%.4E`. `tests/test_fast_misc.py::test_smc_series_lines` compares 2 million random values and 2 million exactly
representable ties and near ties. A value whose exponent has two digits (a field overflow in the E1 form), NaN, Infinity and a run without numba use the
reference formatting.
"""

import math

import numpy as np

from .. import smcio as _smc
from .rng import HAVE_NUMBA, njit

_ref_series_lines = _smc.series_lines
_POW10 = np.array([10.0 ** k for k in range(0, 23)])


@njit(cache=True)
def _es_e1(vals, dec, width, out, pow10):
    """Write ES<width>.<dec>E1 fields of vals into out (n, width) uint8. Returns the number of values that need the reference."""
    bad = 0
    n = vals.shape[0]
    scale_m = pow10[dec]
    top = int(scale_m) * 10
    for i in range(n):
        x = vals[i]
        if x != x or x - x != 0.0:
            bad += 1
            continue
        neg = math.copysign(1.0, x) < 0.0
        v = abs(x)
        e = 0
        m = 0
        if v != 0.0:
            e = int(np.floor(np.log10(v)))
            # the scaled mantissa m = round(v 10^(dec - e)): a float32 value times 10^(dec - e) is exact in float64 up to
            # dec - e = 11, a quotient is exact when it is a tie, so the exact ties (a sixth digit 5 and nothing after it) round
            # half to even as printf does
            for _ in range(3):
                k = dec - e
                if k >= 0:
                    t = v * pow10[k] if k <= 22 else v * 10.0 ** k
                else:
                    t = v / pow10[-k] if -k <= 22 else v / 10.0 ** (-k)
                m = int(np.rint(t))
                if m >= top:
                    e += 1
                elif m < int(scale_m):
                    e -= 1
                else:
                    break
        if e > 9 or e < -9:
            bad += 1
            continue
        pos = width - 1
        out[i, pos] = 48 + abs(e)
        pos -= 1
        out[i, pos] = 45 if e < 0 else 43
        pos -= 1
        out[i, pos] = 69
        for _ in range(dec):
            pos -= 1
            out[i, pos] = 48 + m % 10
            m //= 10
        pos -= 1
        out[i, pos] = 46
        pos -= 1
        out[i, pos] = 48 + m
        if neg:
            pos -= 1
            out[i, pos] = 45
        while pos > 0:
            pos -= 1
            out[i, pos] = 32
    return bad


def series_lines_fast(y, width, dec, per_line):
    """Same list of lines as `smsim.smcio.series_lines` (see the module docstring)."""
    y = np.asarray(y)
    n = y.size
    if not HAVE_NUMBA or n == 0:
        return _ref_series_lines(y, width, dec, per_line)
    vals = np.ascontiguousarray(y, dtype=np.float64)
    out = np.empty((n, width), dtype=np.uint8)
    if _es_e1(vals, dec, width, out, _POW10) != 0:
        return _ref_series_lines(y, width, dec, per_line)
    nl = (n + per_line - 1) // per_line
    flat = out.reshape(-1)
    text = flat.tobytes().decode("ascii")
    step = per_line * width
    return [text[k:k + step] for k in range(0, n * width, step)]
