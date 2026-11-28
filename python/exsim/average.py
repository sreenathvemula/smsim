"""Accumulation and averaging of ground-motion measures over simulations (ports of sum4AverageFA,
sum4AverageY and computeAverageY from exsim_dmb.for).

Public API
    sum4averagefa(accum_fas, fa, nfreq, nn, iflagfas_avg)   add one realisation of the FAS (in place)
    sum4averagey(accum_y, y, iflagpsa_avg)                  add one value -> new accumulated sum
    computeaveragey(accum_y, ny, iflagpsa_avg)              average over ny values -> float32
The averaging type is 1 arithmetic, 2 geometric, 3 rms. Arithmetic is float32 as in Fortran.
Error stops print the Fortran message through fstop.
"""

import numpy as np

from smsim.fortran_io import fstop, ld_line

from . import _f32

F32 = np.float32


def _bad_flag(name, flag):
    fstop(ld_line(f" ERROR, {name} not 1, 2, or 3; = ", int(flag)))


def sum4averagefa(accum_fas, fa, nfreq, nn, iflagfas_avg):
    """Add the nfreq values of fa to accum_fas and count them in nn, both float32/int arrays changed in place.

    Only fa > 0 counts (the sampled spectrum is -9.999 where undefined). Arithmetic: sum of FA.
    Geometric: sum of log10(FA). Rms: running mean of FA squared, (accum (n-1) + FA^2) / n.
    Ports sum4AverageFA. Returns accum_fas and nn.
    """
    for i in range(nfreq):
        if fa[i] > 0:
            nn[i] += 1
            if iflagfas_avg == 1:
                accum_fas[i] = F32(accum_fas[i] + fa[i])
            elif iflagfas_avg == 2:
                accum_fas[i] = F32(accum_fas[i] + _f32.log10(fa[i]))
            elif iflagfas_avg == 3:
                accum_fas[i] = F32(F32(F32(accum_fas[i] * F32(nn[i] - 1)) + _f32.power(fa[i], F32(2.0))) / F32(nn[i]))
            else:
                _bad_flag("iflagfas_avg", iflagfas_avg)
    return accum_fas, nn


def sum4averagey(accum_y, y, iflagpsa_avg):
    """accum_y plus y (arithmetic), log10(y) (geometric) or y squared (rms), as float32. Ports sum4AverageY."""
    accum_y, y = F32(accum_y), F32(y)
    if iflagpsa_avg == 1:
        return F32(accum_y + y)
    if iflagpsa_avg == 2:
        return F32(accum_y + _f32.log10(y))
    if iflagpsa_avg == 3:
        return F32(accum_y + _f32.power(y, F32(2.0)))
    _bad_flag("iflagpsa_avg", iflagpsa_avg)


def computeaveragey(accum_y, ny, iflagpsa_avg):
    """Average from an accumulated sum over ny values, float32. Ports computeAverageY.

    Geometric with a zero sum returns the flag value -9.99, as in Fortran.
    """
    accum_y = F32(accum_y)
    if iflagpsa_avg == 2 and accum_y == 0.0:
        return F32(-9.99)
    if iflagpsa_avg == 1:
        return F32(accum_y / F32(ny))
    if iflagpsa_avg == 2:
        return _f32.power(F32(10.0), F32(accum_y / F32(ny)))
    if iflagpsa_avg == 3:
        return _f32.sqrt(F32(accum_y / F32(ny)))
    _bad_flag("iflagpsa_avg", iflagpsa_avg)
