"""Time-domain filters, padding and instrument response of td_subs_from_make_file.for and smsim_util_subs.for.

Public API (series are float32 numpy arrays, edited in place where Fortran edits its argument)
    filter(a, npts, dt, flc, nroll_lc, icaus_lc, fhc, nroll_hc, icaus_hc, icaus_bn, d4notch, filter_type)
    locut(s, nd, fcut, delt, nroll, icaus)       Butterworth low-cut (high-pass), order 2*nroll
    hicut(s, nd, fcut, delt, n, icaus)           Butterworth high-cut (low-pass), order 2*n
    band(s, nd, f1, f2, delt, nroll, icaus)      Butterworth band-pass, order 2*nroll
    notch(s, nd, fr, delt, d, icaus)             notch filter of width parameter d (single precision)
    smcpadf(y, npts_in, sps, nlz, ntz, replace_zeros, taper_beginning, taper_end, remove_mean_before,
            remove_mean_after, zcross_l, use_first, zcross_t, use_last)
                                                 -> (npts_out, izcl, izct, comments)
    get_npw2(npts, signnpw2)                     power of two at or above (signnpw2 > 0) or below npts
    acc2seismo_response(acc, nacc, dt, instr_type, taper_beginning, taper_end, strip_pads, yout) -> nout

Conventions. The arrays a, s and y must be long enough for the pads, as in Fortran: locut, hicut, band and
notch append npad zeros after sample nd when icaus /= 1 (acausal, forward and backward passes) and filter nd + npad
samples. icaus = 1 is causal. The Butterworth sections run in double precision with the input and output
series stored as float32 after each section, as the Fortran real*8 sections do. Because a recursive
filter is linear, scipy.signal.lfilter (double precision) reproduces each section. notch runs in float32.
"""

import math

import numpy as np
from scipy.signal import lfilter

from .fft import fork
from .response import poles_zeros_response, poles_zeros_values
from .smcio import fortran_es
from .util import get_avg, mnmaxidx

_f32 = np.float32
_PI32 = _f32(4.0) * np.arctan(_f32(1.0))  # pi = 4.0*atan(1.0) local to the single-precision routines


def _check(s, np2):
    if s.size < np2:
        raise ValueError(f"series of length {s.size} is too short for nd + npad = {np2}")


def _sections(s, np2, num, den):
    """Forward recursion of one section over s[:np2] in double precision; the result is stored as float32."""
    y = lfilter(num, den, s[:np2].astype(np.float64))
    s[:np2] = y.astype(_f32)


def _run(s, np2, secs, icaus):
    """Apply every section forward, then (acausal) backward. secs is a list of (num, den)."""
    for num, den in secs:
        _sections(s, np2, num, den)
    if icaus != 1:
        for num, den in secs:
            rev = s[:np2][::-1].copy()
            _sections(rev, np2, num, den)
            s[:np2] = rev[::-1]


def locut(s, nd, fcut, delt, nroll, icaus):
    """Butterworth low-cut filter of order 2*nroll applied to s[:nd]. Ports locut."""
    if fcut <= 0.0:
        return
    fcut, delt = float(_f32(fcut)), float(_f32(delt))
    pi = 4.0 * math.atan(1.0)
    w1 = 2.0 * pi * fcut
    w1 = 2.0 * math.tan(w1 * delt / 2.0) / delt
    secs = []
    for k in range(1, nroll + 1):
        sn = math.sin(pi * (2 * k - 1) / (4 * nroll))
        fact = 1.0 / (1.0 + sn * w1 * delt + (w1 * delt / 2.0) ** 2)
        b1 = ((w1 * delt) ** 2 / 2.0 - 2.0) * fact
        b2 = (1.0 - sn * w1 * delt + (w1 * delt / 2.0) ** 2) * fact
        secs.append(([fact, -2.0 * fact, fact], [1.0, b1, b2]))
    np2 = nd
    if icaus != 1:
        npad = int(_f32(3.0) * _f32(nroll) / (_f32(fcut) * _f32(delt)))
        np2 = nd + npad
        _check(s, np2)
        s[nd:np2] = 0.0
    _run(s, np2, secs, icaus)


def hicut(s, nd, fcut, delt, n, icaus):
    """Butterworth high-cut filter of order 2*n applied to s[:nd]. Ports hicut."""
    if fcut <= 0.0:
        return
    fcut, delt = float(_f32(fcut)), float(_f32(delt))
    pi = 4.0 * math.atan(1.0)
    w1 = 2.0 * pi * fcut
    w1 = 2.0 * math.tan(w1 * delt / 2.0) / delt
    secs = []
    for k in range(1, n + 1):
        sn = math.sin(pi * (2 * k - 1) / (4 * n))
        fact = 1.0 / ((2.0 / (w1 * delt)) ** 2 + 4.0 * sn / (w1 * delt) + 1.0)
        b1 = 2.0 * (1.0 - (2.0 / (w1 * delt)) ** 2) * fact
        b2 = ((2.0 / (w1 * delt)) ** 2 - 4.0 * sn / (w1 * delt) + 1.0) * fact
        secs.append(([fact, 2.0 * fact, fact], [1.0, b1, b2]))
    np2 = nd
    if icaus != 1:
        npad = int(3.0 * n / float(_f32(fcut) * _f32(delt)))
        np2 = nd + npad
        _check(s, np2)
        s[nd:np2] = 0.0
    _run(s, np2, secs, icaus)


def band(s, nd, f1, f2, delt, nroll, icaus):
    """Butterworth band-pass filter of order 2*nroll between f1 and f2 (Hz). Ports band (W. B. Joyner).

    Returns without filtering if f1 = 0 or f1 >= f2.
    """
    if f1 == 0.0 or f1 >= f2:
        return
    f1, f2, delt32 = float(_f32(f1)), float(_f32(f2)), _f32(delt)
    delt = float(delt32)
    pi = 4.0 * math.atan(1.0)
    w1 = 2.0 * pi * f1
    w1 = 2.0 * math.tan(w1 * delt / 2.0) / delt
    w2 = 2.0 * pi * f2
    w2 = 2.0 * math.tan(w2 * delt / 2.0) / delt
    fact, b1, b2 = [0.0] * (2 * nroll), [0.0] * (2 * nroll), [0.0] * (2 * nroll)
    for k in range(1, nroll + 1):
        pre = -math.sin(pi * (2 * k - 1) / (4 * nroll))
        pim = math.cos(pi * (2 * k - 1) / (4 * nroll))
        argre = (pre ** 2 - pim ** 2) * (w2 - w1) ** 2 / 4.0 - w1 * w2
        argim = 2.0 * pre * pim * (w2 - w1) ** 2 / 4.0
        rho = (argre ** 2 + argim ** 2) ** (1.0 / 4.0)
        theta = pi + math.atan2(argim, argre) / 2.0
        for i in (1, 2):
            sjre = pre * (w2 - w1) / 2.0 + (-1) ** i * rho * (-math.sin(theta - pi / 2.0))
            sjim = pim * (w2 - w1) / 2.0 + (-1) ** i * rho * math.cos(theta - pi / 2.0)
            bj = -2.0 * sjre
            cj = sjre ** 2 + sjim ** 2
            con = 1.0 / (2.0 / delt + bj + cj * delt / 2.0)
            idx = 2 * k + i - 2 - 1
            fact[idx] = (w2 - w1) * con
            b1[idx] = (cj * delt - 4.0 / delt) * con
            b2[idx] = (2.0 / delt - bj + cj * delt / 2.0) * con
    secs = [([fact[k], 0.0, -fact[k]], [1.0, b1[k], b2[k]]) for k in range(2 * nroll)]
    np2 = nd
    if icaus != 1:
        npad_r = _f32(3.0) * _f32(nroll) / (_f32(f1) * delt32)
        alt = _f32(6.0) * _f32(nroll) / ((_f32(f2) - _f32(f1)) * delt32)
        if npad_r < alt:  # integer npad is compared as REAL
            npad_r = alt
        npad = int(npad_r)  # Fortran truncates npad to an integer, then compares it with the second REAL
        np2 = nd + npad
        _check(s, np2)
        s[nd:np2] = 0.0
    _run(s, np2, secs, icaus)


def notch(s, nd, fr, delt, d, icaus):
    """Notch filter at fr (Hz) with width parameter d, in single precision. Ports notch (W. B. Joyner)."""
    pi = _PI32
    f32 = _f32
    if fr < 0.0:
        return
    fr, delt, d = f32(fr), f32(delt), f32(d)
    r = f32(1.0) + d
    w = pi * fr * delt * f32(2.0)
    cosw = np.cos(w).astype(f32)
    fact = (f32(1.0) + f32(2.0) * cosw / r + f32(1.0) / (r * r)) / (f32(2.0) * (f32(1.0) + cosw))
    fact = f32(fact)
    a1 = f32(-2.0) * cosw
    b1 = f32(-2.0) * cosw / r
    b2 = f32(1.0) / (r * r)
    np2 = nd
    if icaus != 1:
        npad = int(f32(3.0) * pi / d)
        np2 = nd + npad
        _check(s, np2)
        s[nd:np2] = 0.0
    for backward in ((False, True) if icaus != 1 else (False,)):
        x1 = x2 = y1 = y2 = f32(0.0)
        for j in range(np2):
            idx = np2 - 1 - j if backward else j
            xp = s[idx]
            yp = f32(fact * (xp + a1 * x1 + x2)) - b1 * y1 - b2 * y2
            s[idx] = yp
            y2, y1 = y1, yp
            x2, x1 = x1, xp


def filter(a, npts, dt, flc, nroll_lc, icaus_lc, fhc, nroll_hc, icaus_hc, icaus_bn, d4notch, filter_type):
    """Filter a[:npts] in place. filter_type is NF, LC, HC, LCHC, BAND or NOTCH. Ports filter (2017 form).

    Low-cut and high-cut sections may be causal or acausal independently (icaus_lc, icaus_hc). A band or
    notch filter uses icaus_bn. The band-pass order is max(nroll_lc, nroll_hc).
    """
    if filter_type == "NF":
        return
    if filter_type == "LC":
        locut(a, npts, flc, dt, nroll_lc, icaus_lc)
    elif filter_type == "HC":
        hicut(a, npts, fhc, dt, nroll_hc, icaus_hc)
    elif filter_type == "LCHC":
        locut(a, npts, flc, dt, nroll_lc, icaus_lc)
        hicut(a, npts, fhc, dt, nroll_hc, icaus_hc)
    elif filter_type == "BAND":
        band(a, npts, flc, fhc, dt, max(nroll_lc, nroll_hc), icaus_bn)
    elif filter_type == "NOTCH":
        notch(a, npts, flc, dt, d4notch, icaus_bn)
    else:
        raise ValueError("In filter, unknown filter type " + filter_type)


def get_npw2(npts, signnpw2):
    """Power of two: the one at or above npts if signnpw2 >= 0, the one below (or equal) if negative. Ports get_npw2.

    The exponent comes from a REAL logarithm, int(alog(float(npts))/alog(2.0)), as in Fortran.
    """
    from .f32math import ifix, wrap32
    with np.errstate(all="ignore"):  # npts <= 0: log is -inf or NaN, INT of it is -2147483648, and 2.0**that is 0
        npw2_exp = ifix(_f32(np.log(np.float64(float(_f32(npts))))) / _f32(math.log(2.0)))
        if signnpw2 < 0.0:
            return ifix(np.power(_f32(2.0), _f32(npw2_exp)))
        temp = ifix(np.power(_f32(2.0), _f32(npw2_exp)))
        if temp == npts:
            return npts
        return ifix(np.power(_f32(2.0), _f32(wrap32(npw2_exp + 1))))


def smcpadf(y, npts_in, sps, nlz, ntz, replace_discarded_data_with_zeros, taper_beginning, taper_end,
            remove_mean_before, remove_mean_after, zcross_l, use_first, zcross_t, use_last, ncomments_in=0):
    """Taper and pad the series y[:npts_in] in place (y needs room for npts_out). Ports smcpadf.

    Returns (npts_out, izcl, izct, comments). izcl and izct are 1-based indices of the first and last
    sample kept (zero crossings if zcross_l and zcross_t). Pads of nlz and ntz values are added at the
    start and the end, filled with 0, or with the first or last kept value if the end is not zero
    crossed and use_first or use_last. Tapers are cosine halves of taper_beginning and taper_end seconds.
    comments holds the text lines Fortran appends to its comment array.
    """
    f32 = _f32
    small = f32(1.0e-10)
    pi = _PI32
    comments = []
    avg_before = avg_after = 0.0
    if remove_mean_before:
        n_start, n_stop = 1, npts_in
        avg_before = get_avg(y, n_start, n_stop, npts_in, sps, 0)[0]
        y[n_start - 1:n_stop] = y[n_start - 1:n_stop] - f32(avg_before)
        n_start_before, n_stop_before = n_start, n_stop
    ymin, ymax, _, _ = mnmaxidx(y[:npts_in])
    peak_mtn = ymax
    if abs(ymin) > abs(ymax):
        peak_mtn = ymin
    smidge = small * abs(peak_mtn)

    if zcross_l:
        izcl = -1
        if abs(y[0]) < smidge:
            izcl = 1
        else:
            for i in range(2, npts_in + 1):
                if y[i - 1] * y[0] < 0.0:
                    if abs(y[i - 1]) < abs(y[i - 2]):
                        izcl = i
                    else:
                        izcl = i - 1
                        if use_first and abs(y[i - 2]) > abs(y[0]):
                            izcl = 1
                    break
    else:
        izcl = 1
    if zcross_t:
        izct = -1
        if abs(y[npts_in - 1]) < smidge:
            izct = npts_in
        else:
            for i in range(npts_in - 1, 0, -1):
                if y[i - 1] * y[npts_in - 1] < 0.0:
                    if abs(y[i - 1]) < abs(y[i]):
                        izct = i
                    else:
                        izct = i + 1
                        if use_last and abs(y[i]) > abs(y[npts_in - 1]):
                            izct = npts_in
                    break
    else:
        izct = npts_in

    if replace_discarded_data_with_zeros:
        nlznew = nlz + izcl - 1
        ntznew = ntz + npts_in - izct
    else:
        nlznew, ntznew = nlz, ntz
    npts_snip = izct - izcl + 1
    work = y[izcl - 1:izcl - 1 + npts_snip].copy()
    npts_out = npts_snip + nlznew + ntznew
    n_start, n_stop = nlznew + 1, npts_snip + nlznew
    if remove_mean_after:
        avg_after = get_avg(work, 1, npts_snip, npts_snip, sps, 1)[0]
        work = work - f32(avg_after)
        n_start_after, n_stop_after = n_start, n_stop

    ntaper_beginning = int(f32(taper_beginning) * f32(sps))
    if ntaper_beginning > 0:
        i = np.arange(1, ntaper_beginning + 2)
        ishift = i - (1 - ntaper_beginning)
        arg = pi * ishift.astype(f32) / f32(ntaper_beginning)
        taper = f32(0.5) * (f32(1.0) + np.cos(arg).astype(f32))
        work[:i.size] = taper * work[:i.size]
    ntaper_end = int(f32(taper_end) * f32(sps))
    if ntaper_end > 0:
        i = np.arange(npts_snip - ntaper_end, npts_snip + 1)
        ishift = i - (npts_snip - ntaper_end)
        arg = pi * ishift.astype(f32) / f32(ntaper_end)
        taper = f32(0.5) * (f32(1.0) + np.cos(arg).astype(f32))
        work[i - 1] = taper * work[i - 1]

    y[nlznew:nlznew + npts_snip] = work
    pad_value_l = f32(0.0)
    if nlznew > 0:
        pad_value_l = work[0] if (not zcross_l) and use_first else f32(0.0)
        y[:nlznew] = pad_value_l
    pad_value_t = f32(0.0)
    if ntznew > 0:
        pad_value_t = work[npts_snip - 1] if (not zcross_t) and use_last else f32(0.0)
        y[npts_snip + nlznew:npts_snip + nlznew + ntznew] = pad_value_t

    def es(x):
        return fortran_es(x, 11, 4)

    comments.append("| Added pads:")
    if remove_mean_before:
        comments.append(f"| Using icorr_cumavg = 0, determined and removed the mean {es(avg_before)}")
        comments.append(f"| between indices {n_start_before:5d} and {n_stop_before:5d} before padding with pad_value")
    else:
        comments.append("| No mean removed before adding pad")
    if remove_mean_after:
        comments.append(f"| Using icorr_cumavg = 1, determined and removed the mean {es(avg_after)}")
        comments.append(f"| between indices {n_start_after:5d} and {n_stop_after:5d} after padding with pad_value")
    else:
        comments.append("| No mean removed after adding pads")
    if ntaper_beginning > 0:
        comments.append(f"| Taper beginning {ntaper_beginning:7d} points before adding leading pad")
    if ntaper_end > 0:
        comments.append(f"| Taper last {ntaper_end:7d} points before adding trailing pad")
    if replace_discarded_data_with_zeros:
        comments.append(f"| The program replaced {izcl - 1:7d} points from start of record with pad value")
    else:
        comments.append(f"| The program discarded {izcl - 1:7d} points from the start of the record")
    comments.append(f"|   and added {nlz:7d} leading values ( {float(f32(nlz) / f32(sps)):7.3f} s), using")
    comments.append(f"|   zcross_l = {'T' if zcross_l else 'F'} and use_first = {'T' if use_first else 'F'}")
    comments.append(f"|   and pad_value = {fortran_es(pad_value_l, 10, 3)}")
    if replace_discarded_data_with_zeros:
        comments.append(f"| The program replaced {npts_in - izct:7d} points from end of record with pad_value")
    else:
        comments.append(f"| The program discarded {npts_in - izct:7d} points from the end of the record")
    comments.append(f"|   and added {ntz:7d} trailing values, using")
    comments.append(f"|   zcross_t = {'T' if zcross_t else 'F'} and use_last = {'T' if use_last else 'F'}")
    comments.append(f"|   and pad_value = {fortran_es(pad_value_t, 10, 3)}")
    comments.append(f"| The total number of points in the input time series = {npts_in:7d}")
    comments.append(f"| The total number of points in the pad-stripped series = {npts_out - nlz - ntz:7d}")
    return npts_out, izcl, izct, comments


def acc2seismo_response(acc, nacc, dt, instr_type, taper_beginning, taper_end, strip_pads, yout):
    """Seismometer response to the acceleration acc[:nacc], written into yout; returns nout. Ports acc2seismo_response.

    The response is applied in the frequency domain (poles and zeros, gain normalised at fgain), after
    zero padding to a power of two npw2 (with tapers). strip_pads 'Y' returns the nacc samples of the
    unpadded span (nout = nacc), 'N' the whole npw2 samples. yout needs room for npw2 samples. The
    input is acceleration (idva = 2 in poles_zeros_response) and the gain is normalised at fgain.
    PIDC-SP has its phase set to zero.
    """
    f32 = _f32
    instr_type = instr_type.strip().upper()
    gain, fgain, nz, npole, sp = poles_zeros_values(instr_type)
    ampnorm, _ = poles_zeros_response(float(fgain), 1.0, nz, sp, 2)
    gainfactor = f32(gain) / f32(ampnorm)
    yout[:nacc] = acc[:nacc]
    npw2 = get_npw2(nacc, +1.0)
    sps = f32(1.0) / f32(dt)
    df_fft = sps / f32(npw2)
    npw2d2 = npw2 // 2
    nzpad = npw2 - nacc
    nlz = nzpad // 2
    ntz = nzpad - nlz
    nout, _, _, _ = smcpadf(yout, nacc, sps, nlz, ntz, True, taper_beginning, taper_end,
                            False, False, False, False, False, False)
    if nout != npw2:
        raise RuntimeError(f"nout = {nout} /= npw2 = {npw2}")
    cx = yout[:npw2].astype(np.complex64)
    cx = fork(cx, -1.0)
    j = np.arange(npw2d2)
    f = (j.astype(f32) * df_fft).astype(f32)
    amp, phase = poles_zeros_response(f.astype(float), float(gainfactor), nz, sp, 2)
    amp, phase = amp.astype(f32), phase.astype(f32)
    if instr_type == "PIDC-SP":
        phase = np.zeros_like(phase)
    resp = (amp * np.cos(phase).astype(f32) + 1j * (amp * np.sin(phase).astype(f32))).astype(np.complex64)
    cx[:npw2d2] = resp * cx[:npw2d2]
    cx[npw2d2] = 0.0
    for jj in range(1, npw2d2):  # cx(npw2-j+2) = conjg(cx(j)), j = 2 ... npw2d2 (1-based)
        cx[npw2 - jj] = np.conj(cx[jj])
    cx = fork(cx, +1.0)
    if strip_pads == "Y":
        nstartm1, nout = nlz, nacc
    elif strip_pads == "N":
        nstartm1, nout = 0, npw2
    else:
        raise ValueError("strip_pads must be Y or N")
    yout[:nout] = cx[nstartm1:nstartm1 + nout].real
    return nout
