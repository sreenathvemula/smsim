"""General utilities: the routines of smsim_util_subs.for and DATETIME.FOR, a table lookup and series statistics.

Public API (arrays 0-based, scalars REAL = float32 unless stated)
    rcc(kparm, cstr_in, ncstr_in, c='', nc=0, ibgn=0, iend=0)   -> (c, nc, ibgn, iend)
    rcf(kparm, cstr_in, ncstr_in, f=0.0, ibgn=0, iend=0, istat=0) -> (f, ibgn, iend, istat)
    rci(kparm, cstr_in, ncstr_in, i=0, ibgn=0, iend=0, istat=0)   -> (i, ibgn, iend, istat)
    tabs_rmv(string, nchar)           -> string with tabs in the first nchar characters made blanks
    trim_c(cstr)                      -> (cstr trimmed and blank padded to the old length, nchar)
    trim_text(text)                   -> text without leading and trailing blanks and tabs
    upstr(text)                       -> text in upper case (a-z only)
    skip(records, nlines), skipcmnt(records)   skip records of a fortran_io.Records (skipcmnt returns the comments)
    get_lun(open_units)               -> highest free unit number from 99 down to 10, or -1
    locate(xx, x)                     -> 0-based index of the lower knot of the interval of xx that holds x
    sort(arr), sort2(arr, brr)        -> arrays sorted ascending by the Fortran quicksort (equal keys in Fortran order)
    mnmax(a), mnmaxidx(a)             -> minimum and maximum (and the 0-based indices of their first occurrence)
    avg_std(data, itype)              -> arithmetic or geometric mean and spread, summed in float32
    mean(work, nstart, nstop), get_avg(a, n_start, n_stop, npts, sps, icorr_cumavg)
    distaz(wlongsign, alat, along, blat, blong) -> (rdeg, rkm, az, baz)
    time_diff(time_start, time_stop)  -> elapsed seconds between two 'hhmmss.sss' strings
    date_and_time(now=None)           -> ('CCYYMMDD', 'hhmmss.sss'), the intrinsic of Fortran 90
    get_date(width=10, now=None, style='microsoft'), get_time(width=11, now=None, style='microsoft')

Fortran behaviour that is undefined and raises ValueError here: an all-blank string given to rcc,
rcf or rci (the Fortran loop reads CSTR(0:0)), and a string of only tabs given to trim_c (nchar1 and
nchar2 stay unset). The work arrays of Fortran (1000 and 500 characters) have no limit here: the buffer follows ncstr_in.

DATETIME.FOR calls the Lahey routines DATE and TIME, which gfortran does not have, so the file
cannot be compiled here. Nothing in SMSIM calls get_date or get_time. The style 'microsoft'
reproduces the layout written by the commented-out Microsoft version in the same file
(mm/dd/yyyy and hh:mm:ss.cc), which a Fortran driver tests. The style 'lahey' is an assumption
(mm/dd/yy and hh:mm:ss) and has no Fortran test.
"""

import datetime

import numpy as np

from . import f32math as fm
from .fortran_io import FortranRuntimeError, fpause, fstop, read_f, read_i

F32 = np.float32


# ----------------------------------------------------------------------------- strings


def tabs_rmv(string, nchar):
    """Replace tabs among the first nchar characters by blanks. Ports tabs_rmv."""
    head = string[:nchar].replace("\t", " ")
    return head + string[nchar:]


def trim_text(text):
    """text without leading and trailing blanks, tabs counted as blanks (the string trim_c leaves in cstr(1:nchar))."""
    return text.replace("\t", " ").strip(" ")


def upstr(text):
    """Convert a-z to A-Z. Ports upstr (characters outside a-z are unchanged)."""
    return "".join(chr(ord(c) - 32) if "a" <= c <= "z" else c for c in text)


def trim_c(cstr):
    """Strip leading and trailing blanks and tabs. Ports trim_c.

    Returns (new cstr, nchar). The text moves to the start, the rest of cstr is blank, and the
    length is unchanged. nchar is 0 for an all-blank cstr (returned unchanged). The copy in
    reff_included_subprograms.for differs in code but gives the same result for every defined input.
    """
    nend = len(cstr.rstrip(" "))
    if nend == 0:
        return cstr, 0
    work = cstr[:nend].replace("\t", " ")
    if work.strip(" ") == "":
        raise ValueError("trim_c: string holds only tabs and blanks (nchar is unset in Fortran)")
    nchar2 = len(work.rstrip(" "))
    nchar1 = len(work) - len(work.lstrip(" ")) + 1
    nchar = nchar2 - nchar1 + 1
    out = work[nchar1 - 1:nchar2]
    return out + " " * (len(cstr) - nchar), nchar


def _field(kparm, cstr_in, ncstr_in, bufsize):
    """Locate the kparm-th field. Returns (status, cstr, i1, i2) with 1-based i1, i2.

    status: 0 found, 1 fewer fields than kparm (label 801), 2 empty field (label 802).
    This is the loop shared by rcc, rcf and rci.
    """
    cstr = (cstr_in[:ncstr_in].ljust(ncstr_in)).replace("\t", " ").ljust(bufsize)

    def ch(i):
        if i < 1 or i > bufsize:
            raise ValueError("field search left the work array (undefined in Fortran)")
        return cstr[i - 1]

    n = ncstr_in + 1
    while True:
        n -= 1
        if ch(n) not in (" ", ","):
            break
    i2 = 0
    term = " "
    i1 = 0
    for k in range(1, kparm + 1):
        i1 = i2
        while True:  # labels 2 and 3
            i2 = i1
            while True:
                i1 += 1
                if ch(i1) != " ":
                    break
            if term == " " and ch(i1) == ",":
                term = ","
                continue
            break
        sub = cstr[i1 - 1:n]
        iblank = sub.find(" ") + 1
        icomma = sub.find(",") + 1
        if iblank == 0 and icomma == 0 and k < kparm:
            return 1, cstr, i1, i2
        if iblank == 0:
            iblank = n - i1 + 2
        if icomma == 0:
            icomma = n - i1 + 2
        i2 = i1 + min(iblank, icomma) - 1
        term = "." if i2 > n else ch(i2)
    if i2 == i1:
        return 2, cstr, i1, i2
    # optional '>' in front of the value
    i1 = i1 + (cstr[i1 - 1:i2].find(">") + 1)
    return 0, cstr, i1, i2


def rcc(kparm, cstr_in, ncstr_in, c="", nc=0, ibgn=0, iend=0):
    """Read the kparm-th blank or comma separated field of cstr_in as a character string. Ports RCC.

    Returns (c, nc, ibgn, iend). A missing or empty field gives nc = 0 and the other values unchanged.
    ibgn and iend are the 1-based first and last character of the field. A leading '>' is skipped.
    """
    status, cstr, i1, i2 = _field(kparm, cstr_in, ncstr_in, max(1000, ncstr_in + 1))
    if status != 0:
        return c, 0, ibgn, iend
    return cstr[i1 - 1:i2 - 1], i2 - i1, i1, i2 - 1


def rcf(kparm, cstr_in, ncstr_in, f=0.0, ibgn=0, iend=0, istat=0):
    """Read the kparm-th field as a REAL with format F15.0. Ports RCF.

    Returns (f, ibgn, iend, istat). istat 0 success, 1 fewer than kparm fields, 2 empty field,
    3 unreadable field. For istat > 0 the value f is unchanged.
    """
    status, cstr, i1, i2 = _field(kparm, cstr_in, ncstr_in, max(500, ncstr_in + 1))
    if status != 0:
        return f, ibgn, iend, status
    try:
        val = read_f(cstr[i1 - 1:i2 - 1], 15)
    except ValueError:
        return f, ibgn, iend, 3
    return float(val), i1, i2 - 1, 0


def rci(kparm, cstr_in, ncstr_in, i=0, ibgn=0, iend=0, istat=0):
    """Read the kparm-th field as an INTEGER with format I12. Ports RCI.

    Returns (i, ibgn, iend, istat), with the same istat values as rcf.
    """
    status, cstr, i1, i2 = _field(kparm, cstr_in, ncstr_in, max(500, ncstr_in + 1))
    if status != 0:
        return i, ibgn, iend, status
    try:
        val = read_i(cstr[i1 - 1:i2 - 1], 12)
    except ValueError:
        return i, ibgn, iend, 3
    return val, i1, i2 - 1, 0


def skip(records, nlines):
    """Skip nlines records (list-directed read with no items). Ports SKIP."""
    if nlines < 1:
        return
    records.skip(nlines)


def skipcmnt(records):
    """Skip a comment block. Ports skipcmnt; returns the list of comment lines (ncomments = len)."""
    return records.skipcmnt()


def get_lun(open_units):
    """Highest unit number from 99 down to 10 that is not in open_units, else -1. Ports get_lun.

    Fortran asks the run time system (inquire) which units are open. Python has no unit numbers,
    so the caller passes the set it treats as open.
    """
    taken = set(open_units)
    for i in range(99, 9, -1):
        if i not in taken:
            return i
    return -1


# ----------------------------------------------------------------------------- sorting


def sort2(arr, brr, _is_sort=False):
    """Sort arr ascending and apply the same order to brr (float32 copies). Ports sort2.

    The Numerical Recipes quicksort, statement for statement: insertion sort for partitions shorter
    than M = 7, median of three, an explicit stack of NSTACK = 50 pairs (Fortran pauses when it
    overflows, here fpause raises RuntimeError). It is not stable, so equal values of arr give the same order of
    brr as in Fortran.
    """
    n = len(arr)
    M, NSTACK = 7, 50
    a_ = np.concatenate(([F32(0)], np.asarray(arr, dtype=F32)))
    b_ = np.concatenate(([F32(0)], np.asarray(brr, dtype=F32)))
    istack = [0] * (NSTACK + 1)
    jstack = 0
    l = 1
    ir = n

    def swap(i, j):
        a_[i], a_[j] = a_[j], a_[i]
        b_[i], b_[j] = b_[j], b_[i]

    while True:
        if ir - l < M:  # insertion sort of the small sub-array
            for j in range(l + 1, ir + 1):
                a = a_[j]
                b = b_[j]
                i = j - 1
                while i >= l:
                    if a_[i] <= a:
                        break
                    a_[i + 1] = a_[i]
                    b_[i + 1] = b_[i]
                    i -= 1
                a_[i + 1] = a
                b_[i + 1] = b
            if jstack == 0:
                break
            ir = istack[jstack]
            l = istack[jstack - 1]
            jstack -= 2
        else:
            k = (l + ir) // 2
            swap(k, l + 1)
            if a_[l] > a_[ir]:
                swap(l, ir)
            if a_[l + 1] > a_[ir]:
                swap(l + 1, ir)
            if a_[l] > a_[l + 1]:
                swap(l, l + 1)
            i = l + 1
            j = ir
            a = a_[l + 1]
            b = b_[l + 1]
            while True:
                i += 1
                while a_[i] < a:
                    i += 1
                j -= 1
                while a_[j] > a:
                    j -= 1
                if j < i:
                    break
                swap(i, j)
            a_[l + 1] = a_[j]
            a_[j] = a
            b_[l + 1] = b_[j]
            b_[j] = b
            jstack += 2
            if jstack > NSTACK:
                if _is_sort:  # the one-array sort of the RV and TD copies stops with a message instead of pausing
                    fstop(" NSTACK too small in sort; QUIT!!!", kind=FortranRuntimeError)
                fpause("NSTACK too small in sort2")
            if ir - i + 1 >= j - l:
                istack[jstack] = ir
                istack[jstack - 1] = i
                ir = j - 1
            else:
                istack[jstack] = j - 1
                istack[jstack - 1] = l
                l = i
    return a_[1:], b_[1:]


def sort(arr):
    """Sort arr ascending (float32 copy). Ports sort, the one-array form of the same quicksort."""
    return sort2(arr, arr, _is_sort=True)[0]


# ----------------------------------------------------------------------------- series statistics


def fmax(a, b):
    """Fortran MAX(a, b) of two REAL values as gfortran compiles it: a if a > b else b (so NaN in a gives b, NaN in b gives NaN)."""
    return a if a > b else b


def fmin(a, b):
    """Fortran MIN(a, b) of two REAL values as gfortran compiles it: a if a < b else b."""
    return a if a < b else b


def mnmax(a, nstrt=1, nstop=None, ninc=1):
    """Minimum and maximum of a(nstrt:nstop:ninc), indices 1-based as in Fortran. Ports mnmax.

    Starts from a(nstrt) and updates on strict comparisons, so NaN values are skipped, and a NaN
    in a(nstrt) is returned for both (every comparison with it is false).
    """
    a = np.asarray(a)
    nstop = a.size if nstop is None else nstop
    seg = a[nstrt - 1:nstop:ninc]
    if seg.size == 0:
        return (a[nstrt - 1], a[nstrt - 1]) if 0 < nstrt <= a.size else (np.nan, np.nan)
    if np.isnan(seg[0]):
        return seg[0], seg[0]
    return np.nanmin(seg), np.nanmax(seg)


def mnmaxidx(a, nstrt=1, nstop=None, ninc=1):
    """Minimum, maximum and the 0-based index (into a) of the first sample that holds each.

    nstrt, nstop, ninc are 1-based as in Fortran. Ports mnmaxidx.
    """
    a = np.asarray(a)
    nstop = a.size if nstop is None else nstop
    idx = np.arange(nstrt - 1, nstop, ninc)
    seg = a[idx]
    if seg.size == 0 or np.isnan(seg[0]):  # nothing is ever greater or smaller than a NaN start value
        k0 = nstrt - 1
        return (a[k0] if a.size else np.nan), (a[k0] if a.size else np.nan), k0, k0
    kmin, kmax = int(np.nanargmin(seg)), int(np.nanargmax(seg))
    return seg[kmin], seg[kmax], int(idx[kmin]), int(idx[kmax])


def avg_std(data, itype, n=None):
    """Mean and spread of data, in float32. Ports avg_std (after the Numerical Recipes routine avevar).

    itype 1: arithmetic mean and standard deviation. itype 2: geometric mean 10**mean(log10 x) and
    the factor 10**std(log10 x), by which the mean is multiplied and divided for plus and minus one
    standard deviation. The variance uses the corrected two-pass formula (Press et al. 14.1.8).
    """
    d = np.asarray(data, dtype=F32)
    n = d.size if n is None else n  # n <= 0: the sums are empty and the divisions are by 0 or a negative count
    if n <= 0:
        with np.errstate(all="ignore"):
            avg = F32(0.0) / F32(n)
            var = F32((F32(0.0) - F32(0.0) / F32(n)) / F32(n - 1)) if n != 1 else F32(0.0)
            if itype == 1:
                return float(avg), float(np.sqrt(var))
            return float(np.power(F32(10.0), avg)), float(np.power(F32(10.0), np.sqrt(var)))
    with np.errstate(all="ignore"):
        x = d if itype == 1 else np.log10(d)
    avg = F32(np.cumsum(x, dtype=F32)[-1] / F32(n))
    s = x - avg
    ep = np.cumsum(s, dtype=F32)[-1]
    var = np.cumsum(s * s, dtype=F32)[-1]
    if n == 1:
        var = F32(0.0)
    else:
        var = F32((var - ep * ep / F32(n)) / F32(n - 1))
    if itype == 1:
        return float(avg), float(np.sqrt(var))
    return float(np.power(F32(10.0), avg)), float(np.power(F32(10.0), np.sqrt(var)))


def mean(work, nstart, nstop):
    """Mean of work(nstart:nstop) with the sum in float32 in index order (1-based indices). Ports mean."""
    total = F32(0.0)
    for v in np.asarray(work, dtype=F32)[nstart - 1:nstop]:
        total = F32(total + v)
    return float(total / F32(nstop - nstart + 1))


def get_avg(a, n_start, n_stop, npts, sps, icorr_cumavg):
    """Mean of a(n_start..n_stop), summed in double precision. Ports Get_Avg.

    Indices are 1-based and inclusive, as in Fortran. n_start < 0 is reset to 1 and n_stop > npts
    to npts (n_start = 0 is not reset and reads a(0), undefined in Fortran, so it raises
    IndexError). sps and icorr_cumavg do not change the result (both branches are the same).
    Returns (avg, n_start, n_stop) with the possibly reset indices.
    """
    a = np.asarray(a, dtype=F32)
    if n_start < 0:
        n_start = 1
    if n_stop > npts:
        n_stop = npts
    if n_start < 1:
        raise IndexError("n_start = 0 reads a(0)")
    n4 = n_stop - n_start + 1
    cum = 0.0
    for v in a[n_start - 1:n_stop]:
        cum += float(v)
    return F32(cum / float(F32(n4))), n_start, n_stop


# ----------------------------------------------------------------------------- table lookup


def locate(xx, x):
    """Index j (0-based) of the lower knot of the interval of xx (ascending or descending) that holds x.

    Ports the Numerical Recipes routine locate (bisection, the same comparisons as Fortran, so NaN and unsorted
    tables give what Fortran gives), which returns a 1-based j. For xx[0] < x < xx[-1] in an ascending
    table the result is the number of knots <= x, minus one. x == xx[0] gives 0 and x == xx[-1] gives
    len(xx) - 2, as in Fortran. Values outside the table give -1 or len(xx) - 1 (Fortran returns 0 or n),
    so locate(xx, x) + 1 is the Fortran result. x may be an array.
    """
    xx = np.asarray(xx, dtype=float)
    n = len(xx)
    xa = np.asarray(x, dtype=float)
    ascnd = bool(xx[-1] >= xx[0])
    jl = np.zeros(xa.shape, dtype=np.int64)
    ju = np.full(xa.shape, n + 1, dtype=np.int64)
    with np.errstate(all="ignore"):
        while True:
            active = (ju - jl) > 1
            if not active.any():
                break
            jm = (ju + jl) // 2
            ge = xa >= xx[np.clip(jm, 1, n) - 1]
            up = active & (ge == ascnd)
            jl = np.where(up, jm, jl)
            ju = np.where(active & ~up, jm, ju)
        j = np.where(xa == xx[0], 1, np.where(xa == xx[-1], n - 1, jl)) - 1
    return j if np.ndim(x) else int(j)


# ----------------------------------------------------------------------------- geometry, time


def distaz(wlongsign, alat, along, blat, blong):
    """Distance and azimuths between two points (formulas of Bruce Julian). Ports distaz.

    Angles in degrees, west longitude positive when wlongsign = +1 (use -1 for east positive).
    Returns (rdeg, rkm, az, baz): arc distance in degrees and km (111.19 km per degree), azimuth
    from a to b and back azimuth, both in [0, 360). Colocated points give zeros. Computed in float32.
    """
    alat, along, blat, blong = F32(alat), F32(along), F32(blat), F32(blong)
    wlongsign = F32(wlongsign)
    if alat == blat and along == blong:
        return F32(0.0), F32(0.0), F32(0.0), F32(0.0)
    pi = fm.pi()
    dtor = pi / F32(180.0)
    alatr = dtor * alat
    alongr = -(dtor * along * wlongsign)
    blatr = dtor * blat
    blongr = -(dtor * blong * wlongsign)
    alatr = fm.atan(F32(0.993305) * fm.tan(alatr))
    blatr = fm.atan(F32(0.993305) * fm.tan(blatr))
    ca, cb = fm.cos(alatr), fm.cos(blatr)
    sa, sb = fm.sin(alatr), fm.sin(blatr)
    a = cb * fm.sin(blongr - alongr)
    b = ca * sb - sa * cb * fm.cos(blongr - alongr)
    cd = ca * cb * fm.cos(blongr - alongr) + sa * sb
    sd = fm.sqrt(a * a + b * b)
    rdeg = fm.atan2(sd, cd) / dtor
    rkm = F32(111.19) * rdeg
    az = fm.atan2(a, b) / dtor
    if az < 0.0:
        az = az + F32(360.0)
    a = ca * fm.sin(alongr - blongr)
    b = cb * sa - sb * ca * fm.cos(alongr - blongr)
    baz = fm.atan2(a, b) / dtor
    if baz < 0.0:
        baz = baz + F32(360.0)
    return rdeg, rkm, az, baz


def time_diff(time_start, time_stop):
    """Seconds from time_start to time_stop, strings 'hhmmss.sss' (DATE_AND_TIME). Ports time_diff.

    Only the first 10 characters are read, with format (i2,i2,f6.3). Result in float32 with the
    Fortran order of operations. A change of day is not handled (as in Fortran).
    """
    def parse(s):
        s = s[:10].ljust(10)
        return read_i(s[0:2], 2), read_i(s[2:4], 2), read_f(s[4:10], 6, 3)

    ihb, imb, secb = parse(time_start)
    ihe, ime, sece = parse(time_stop)
    return F32(F32(3600.0) * F32(ihe - ihb) + F32(60.0) * F32(ime - imb) + sece - secb)


def date_and_time(now=None):
    """The two strings of the Fortran 90 intrinsic DATE_AND_TIME: 'CCYYMMDD' and 'hhmmss.sss'."""
    now = now or datetime.datetime.now()
    return (now.strftime("%Y%m%d"),
            now.strftime("%H%M%S") + f".{now.microsecond // 1000:03d}")


def get_date(width=10, now=None, style="microsoft"):
    """Current date text, padded with blanks to width. Ports get_date (see the module note)."""
    now = now or datetime.datetime.now()
    if style == "microsoft":
        s = now.strftime("%m/%d/%Y")
    elif style == "lahey":
        s = now.strftime("%m/%d/%y")
    else:
        raise ValueError(style)
    return s[:width].ljust(width)


def get_time(width=11, now=None, style="microsoft"):
    """Current time text, padded with blanks to width. Ports get_time (see the module note)."""
    now = now or datetime.datetime.now()
    if style == "microsoft":
        s = now.strftime("%H:%M:%S") + f".{now.microsecond // 10000:02d}"
    elif style == "lahey":
        s = now.strftime("%H:%M:%S")
    else:
        raise ValueError(style)
    return s[:width].ljust(width)
