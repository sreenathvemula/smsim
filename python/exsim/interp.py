"""Straight-line interpolation of EXSIM_DMB with the Fortran comparisons.

Public API (Fortran name in lower case)
    yintrf(x, xin, yin)    straight-line interpolation, constant outside xin                                   yintrf

locate of EXSIM_DMB is smsim.util.locate (the same bisection of Numerical Recipes, equal on every table and point tried,
including NaN, Infinity, equal knots, two-point and unsorted tables, scalar and array x; it is 0-based where Fortran is 1-based).
yintrf is not smsim.reff.yintrf. The EXSIM main program passes tables of 500 values of which n are used, so a read of
yin(n+1) or xin(n+1) gives the zeros beyond n (the port also uses 0 for a read of yin(0), which Fortran leaves undefined). The smsim version has tables of exactly n values and raises
IndexError for j + 1 = n (NaN table or point) and reads the last element for j = -1. This version pads with zeros and counts a NaN table as increasing
(Fortran sets incrs = .true. and changes it only if xin(n) < xin(1)).
"""

import numpy as np

from smsim.util import locate

F = np.float32


def yintrf(x, xin, yin):
    """Value at x of the straight-line interpolation of (xin, yin) in float32. Ports yintrf.

    Fortran sets incrs = .true. and changes it to .false. only if xin(n) < xin(1), so a NaN table counts as increasing.
    """
    xin = np.asarray(xin, dtype=F)
    yin = np.asarray(yin, dtype=F)
    x = F(x)
    n = len(xin)
    incrs = not (xin[n - 1] < xin[0])
    if incrs:
        if x <= xin[0]:
            return yin[0]
        if x >= xin[n - 1]:
            return yin[n - 1]
    else:
        if x >= xin[0]:
            return yin[0]
        if x <= xin[n - 1]:
            return yin[n - 1]
    j = locate(xin, x)  # 0-based, as locate(xin, x) - 1 of the Fortran 1-based result

    def at(a, i):  # the tables are 500 long in the main program, and the part beyond n is still zero
        return a[i] if 0 <= i < n else F(0.0)

    with np.errstate(all="ignore"):
        return F(at(yin, j) + (x - at(xin, j)) * (at(yin, j + 1) - at(yin, j)) / (at(xin, j + 1) - at(xin, j)))
