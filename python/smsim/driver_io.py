"""Helpers shared by the program drivers (the fas, td, rv and loop programs of SMSIM).

Public API
    STANDARD_PERIODS                  the 91 periods of the DATA PER statement (float32 values)
    logspace(start, stop, n)          start*10**(real(i-1)*dlog) in REAL arithmetic, as the loop programs compute it
    linspace_m(m_start, dm, m_stop)   (nmag, amag list) of the magnitude loops
    Sum(path)                         a text output file with write(), blank(), ld() and fmt()
    tag_out_of(tag), is_blank4(s), upper1(s)           the test f(1:4) .eq. '    ' and the first character in upper case
    place(buf, a, b, text)            buf(a:b) = text, 1-based inclusive, for a list of characters
    index_last_dot(s, default), stem_head(prefix, f_col, width), mag_dist_name(...)   file-name and column-head text
    date_lines(date, time_start), stop_line(time_stop)    the ' Date:', ' Time Start:' and ' Time Stop:' lines

All REAL values the drivers read are rounded to float32 when read, as in Fortran, so the echo of an input
in a summary file shows the same digits (0.01 prints as 9.99999978E-03).
"""

import numpy as np

from .fortran_io import f_, f32, ffmt, ld_line
from .util import trim_text

F32 = np.float32

STANDARD_PERIODS = [f32(x) for x in [
    0.040, 0.042, 0.044, 0.046, 0.048, 0.050, 0.055, 0.060, 0.065, 0.070,
    0.075, 0.080, 0.085, 0.090, 0.095, 0.10, 0.11, 0.12, 0.13, 0.14,
    0.15, 0.16, 0.17, 0.18, 0.19, 0.20, 0.22, 0.24, 0.26, 0.28,
    0.30, 0.32, 0.34, 0.36, 0.38, 0.40, 0.42, 0.44, 0.46, 0.48,
    0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95,
    1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9,
    2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8,
    4.0, 4.2, 4.4, 4.6, 4.8, 5.0, 5.5, 6.0, 6.5, 7.0,
    7.5, 8.0, 8.5, 9.0, 9.5, 10.0, 11.0, 12.0, 13.0, 14.0,
    15.0]]


# ---------------------------------------------------------------------------------- numbers
def logspace(start, stop, n):
    """start*10**(real(i-1)*dlog) for i = 1..n, with dlog = alog10(stop/start)/real(n-1) (0 if n = 1).

    This is the loop the drivers use for periods, k0, distances and stresses, in REAL arithmetic.
    Returns a list of Python floats (values of float32).
    """
    start, stop = F32(start), F32(stop)
    if n == 1:
        dlog = F32(0.0)
    else:
        dlog = F32(np.log10(F32(stop / start))) / F32(n - 1)
    ten = F32(10.0)
    return [float(F32(start * np.power(ten, F32(F32(i) * dlog)))) for i in range(n)]


def linspace_m(m_start, dm, m_stop):
    """nmag = nint((m_stop - m_start)/dm) + 1 and amag(i) = m_start + real(i-1)*dm (REAL arithmetic)."""
    m_start, dm, m_stop = F32(m_start), F32(dm), F32(m_stop)
    q = float(F32(F32(m_stop - m_start) / dm))
    nmag = int(np.floor(abs(q) + 0.5)) * (1 if q >= 0 else -1) + 1  # Fortran NINT rounds halves away
    return nmag, [float(F32(m_start + F32(F32(i) * dm))) for i in range(nmag)]


# ---------------------------------------------------------------------------------- output file
class Sum:
    """A text output file (summary or column file) with write(text), blank(), ld(*items) and fmt(spec, *values)."""

    def __init__(self, path):
        self.fh = open(path, "w")

    def write(self, text=""):
        self.fh.write(text + "\n")

    def blank(self):
        self.fh.write("\n")

    def ld(self, *items):
        self.fh.write(ld_line(*items) + "\n")

    def fmt(self, spec, *values):
        self.fh.write(ffmt(spec, *values) + "\n")

    def close(self):
        if not self.fh.closed:
            self.fh.close()


def tag_out_of(tag4clabel):
    """The last four characters of the column tag, padded on the left with underscores."""
    nc = len(tag4clabel)
    nc_stop = min(nc, 4)
    return ("____" + tag4clabel[:nc_stop])[-4:] if nc_stop else "____"


# ---------------------------------------------------------------------------------- text helpers
def is_blank4(s):
    """The test f(1:4) .eq. '    ' on a blank-padded character variable."""
    return s[:4].ljust(4) == "    "


def upper1(s):
    """First character of the line, upper case (character*1 variable followed by upstr)."""
    return s[:1].upper() if s else " "


def place(buf, a, b, text):
    """buf(a:b) = text for a list of characters buf (1-based inclusive), padding or truncating to b-a+1."""
    n = b - a + 1
    text = text[:n].ljust(n)
    buf[a - 1:b] = list(text)


def date_lines(date, time_start):
    """The ' Date:' and ' Time Start:' lines the drivers write."""
    return [" Date: " + date[0:4] + "/" + date[4:6] + "/" + date[6:8],
            " Time Start: " + time_start[0:2] + ":" + time_start[2:4] + ":" + time_start[4:10]]


def stop_line(time_stop):
    """The ' Time Stop:' line the drivers write."""
    return " Time Stop: " + time_stop[0:2] + ":" + time_stop[2:4] + ":" + time_stop[4:10]


def index_last_dot(s, default):
    """Position (1-based) of the last '.' in s, or default (the loops 'do i = nc, 1, -1')."""
    k = s.rfind(".")
    return k + 1 if k >= 0 else default


def stem_head(prefix, f_col, width, last_dot=False):
    """Column head: character*width = prefix // f_col(1:nstem) // '________', nstem = min0(8, index(f_col,'.') - 1).

    With last_dot the dot is the last one in f_col and 1 if there is none (fas_td_drvr finds it by a loop
    from the end), otherwise the first one and 0 if there is none (index)."""
    if last_dot:
        dot = index_last_dot(f_col, 1)
    else:
        dot = f_col.find(".") + 1  # Fortran index: 0 if absent
    nstem = min(8, dot - 1)
    stem = f_col[:nstem] if nstem > 0 else ""
    return (prefix + stem + "________")[:width].ljust(width)


def mag_dist_name(f_params, indexp, template, amag, rval, r_slots):
    """File-name suggestion of the drivers.

    template is the text that follows f_params(1:indexp-1), for example '.mxxxxrps000000_fs.col'. The
    magnitude goes in positions indexp+2 .. indexp+5 as F4.2. r_slots is a list of
    (upper_limit, start_offset, end_offset, width, decimals): the first entry with rval < upper_limit
    writes rval with Fwidth.decimals into positions indexp+start_offset .. indexp+end_offset. The last
    entry may have an upper limit of None (else branch).
    """
    s = list(f_params[:indexp - 1] + template)
    place(s, indexp + 2, indexp + 5, f_(4, 2, amag))
    for lim, a, b, w, d in r_slots:
        if lim is None or rval < lim:
            place(s, indexp + a, indexp + b, f_(w, d, rval))
            break
    return trim_text("".join(s))


def write_avd_series(fh, acc, vel, dis, npw2, dt):
    """The time-series file of gm_td_drvr and fas_td_drvr: a heading, then t, acc, vel, dis for npw2 samples.

    smsim.fast replaces this by a version that formats whole columns (smsim.fast.drivers.use_fast).
    """
    from .fortran_io import at_col, es_
    dt = np.float32(dt)
    fh.write(at_col(at_col(at_col(at_col("", 12, "T"), 24, "A"), 36, "V"), 48, "D") + "\n")
    for i in range(npw2):
        fh.write(" " + f_(11, 6, np.float32(i) * dt) + " " + es_(11, 4, acc[i]) + " " + es_(11, 4, vel[i]) + " "
                 + es_(11, 4, dis[i]) + "\n")
