"""Path terms of EXSIM_DMB: quality factor, geometrical spreading and the duration of a subfault record.

Public API (REAL values are float32; f in Hz, distances in km; scalars or arrays where noted)
    q_func(f, qr1, fr1, s1q, qt1, ft1, stq, ft2, qr2, fr2, s2q)   Q(f), 9999 at f = 0                  q_func
    q_func_params(f, p)                                            q_func with the values of a Params
    dur_path_cmp(subfault_distance, rpathdur, pathdur, durslope, ndur_hinges=None)
                                                                   path duration (s), scalar or array   dur_path_cmp
    gsprd_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag)   callable gsprd(r)                    gsprd_f
    gsprd_f_params(p)                                              gsprd_f_setup with a Params' values

q_func: Q = qr1 (f/fr1)**s1q for f <= ft1, qr2 (f/fr2)**s2q for f >= ft2, and qt1 (f/ft1)**stq between,
where qt1 and stq (set by read_params) make Q continuous across the transition.

dur_path_cmp: the path duration is pathdur[0] for a distance at or below rpathdur[0], follows the straight line
between hinges (rpathdur, pathdur) in between, and continues beyond the last hinge with slope durslope.

gsprd_f is smsim.reff.gsprd_f_setup (same code in exsim_dmb_included_subprograms.for, reff_included_subprograms.for and
ff_subprograms.for). Fortran keeps the table in SAVE variables set by the entry gsprd_f_setup; here the setup
returns the callable and nothing is global. Its deallocate method (entry gsprd_f_deallocate) does nothing.
"""

import numpy as np

from smsim import reff
from . import _f32 as fm
from smsim.util import locate

F = np.float32

gsprd_f_setup = reff.gsprd_f_setup


def gsprd_f_params(p):
    """gsprd_f_setup with the spreading table, reference distance and magnitude of the Params p."""
    return gsprd_f_setup(p.r_ref, p.nsprd_segs, p.rlow, p.a_s, p.b_s, p.m_s, p.amag)


def q_func(f, qr1, fr1, s1q, qt1, ft1, stq, ft2, qr2, fr2, s2q):
    """Quality factor Q at frequency f (scalar or array); 9999 where f = 0. Ports q_func."""
    f = np.asarray(f, dtype=F)
    qr1, fr1, s1q, qt1, ft1, stq, ft2, qr2, fr2, s2q = (F(v) for v in (qr1, fr1, s1q, qt1, ft1, stq, ft2, qr2, fr2, s2q))
    with np.errstate(all="ignore"):
        low = qr1 * fm.power(f / fr1, s1q)
        high = qr2 * fm.power(f / fr2, s2q)
        mid = qt1 * fm.power(f / ft1, stq)
    q = np.where(f <= ft1, low, np.where(f >= ft2, high, mid)).astype(F)
    q = np.where(f == 0.0, F(9999.0), q).astype(F)
    return F(q) if q.ndim == 0 else q


def q_func_params(f, p):
    """q_func with the Q parameters of the Params p (as sourceSpectra passes them from COMMON)."""
    return q_func(f, p.qr1, p.fr1, p.s1q, p.qt1, p.ft1, p.stq, p.ft2, p.qr2, p.fr2, p.s2q)


def dur_path_cmp(subfault_distance, rpathdur, pathdur, durslope, ndur_hinges=None):
    """Duration (s) due to the path of a subfault record at distance subfault_distance (km, scalar or array).

    rpathdur, pathdur: hinge distances (ascending) and durations; ndur_hinges defaults to their length.
    Ports dur_path_cmp (the same rule as durpath in SMSIM).
    """
    r = np.asarray(rpathdur, dtype=F)
    d = np.asarray(pathdur, dtype=F)
    n = len(r) if ndur_hinges is None else int(ndur_hinges)
    slope = F(durslope)
    x = np.asarray(subfault_distance, dtype=F)
    below = d[0]
    beyond = d[n - 1] + (x - r[n - 1]) * slope
    if n > 1:
        j = np.clip(np.asarray(locate(r[:n], x)), 0, n - 2)  # smsim.util.locate is 0-based: the lower hinge; used only where r[0] < x < r[n-1]
        mid = d[j] + (x - r[j]) * (d[j + 1] - d[j]) / (r[j + 1] - r[j])
    else:
        mid = beyond
    out = np.where(x <= r[0], below, np.where(x >= r[n - 1], beyond, mid)).astype(F)
    return F(out) if out.ndim == 0 else out
