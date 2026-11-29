"""Faster body of the time-series files of exsim.output (writeacc and writehus): same text, formatted in bulk.

The header is written by the original routines (called with no samples). The body line is ' ' + F8.3 time + the
value in ES11.4 (with two blanks before it in the acceleration file and one in the Husid file). float32 values are
printed through Python's correctly rounded formatting, as the original does. A non-finite value takes the slow path.
"""

import numpy as np

from .. import output as out

F32 = np.float32


def _body(t, v, sep):
    if not np.all(np.isfinite(v)) or (t.size and float(t.max()) >= 9999.9995):  # NaN, Infinity or *** fields
        from smsim.fortran_io import es_, f_
        return "".join(" " + f_(8, 3, ti) + sep + es_(11, 4, x) + "\n" for ti, x in zip(t, v))
    fmt = " %8.3f" + sep + "%11.4E\n"
    return "".join([fmt % ab for ab in zip(t.tolist(), v.tolist())])


def writeacc(fh, total_wave, npts, peak_value, isim, isite, hypo_distance, fault_distance, fpar, dt):
    """Same file as exsim.output.writeacc."""
    out.writeacc(fh, np.zeros(0, dtype=F32), npts, peak_value, isim, isite, hypo_distance, fault_distance, fpar, dt)
    t = np.arange(npts, dtype=F32) * F32(dt)
    fh.write(_body(t, np.asarray(total_wave[:npts], dtype=F32), "  "))


def writehus(fh, husid, npts, arias, dur_75_05, isim, isite, hypo_distance, fault_distance, fpar, dt):
    """Same file as exsim.output.writehus."""
    out.writehus(fh, np.zeros(0, dtype=F32), npts, arias, dur_75_05, isim, isite, hypo_distance, fault_distance, fpar, dt)
    t = np.arange(npts, dtype=F32) * F32(dt)
    fh.write(_body(t, np.asarray(husid[:npts], dtype=F32), " "))
