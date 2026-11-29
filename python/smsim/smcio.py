"""Writer and reader for the strong-motion SMC format (ports of SMCWrite and SMCRead in
td_subs_from_make_file.for).

Public API
    default_heads()                                  -> char_head, int_head, real_head (all null values)
    smc_write(path, y, char_head, itype, int_head, real_head, comments, precision="standard", nu_out=99)
        -> (char_head, int_head, real_head) as SMCWrite leaves them in the caller's arrays
    smc_read(path, tskip, tlength) -> (y, char_head, int_head, real_head, comments)
    fortran_es(x, width, decimals, exp_digits=2)     Fortran ESw.dEe formatting of one number

Layout of an SMC file: one title line chosen by itype, ten text header lines of 80 characters
(the seventh carries the peak value), 48 integer header values (8 per line, width 10), 50 real
header values (5 per line), the comment lines, then the series, 8 values per line in ES10.4E1
("standard", 5 digits) or 5 per line in ES14.7E1 ("HIGH").

The header arrays use Fortran positions: int_head[0] is int_head(1). Set int_head(16) = number of
comments (index 15) and int_head(17) = number of points (index 16), real_head(2) = samples per
second (index 1). Null values are -32768 and 1.7e38. The file gets the platform line ending, as
Fortran does (CRLF on Windows).
"""

import numpy as np

from .fortran_io import _nonfinite, ld_int, ld_str

_f32 = np.float32
CHEAD1 = ["0 UNKNOWN", "1 UNCORRECTED ACCELEROGRAM", "2 CORRECTED ACCELEROGRAM", "3 VELOCITY",
          "4 DISPLACEMENT", "5 RESPONSE SPECTRA"]
INT_NULL, REAL_NULL = -32768, _f32(1.7e38)


def fortran_es(x, width, decimals, exp_digits=2):
    """Format x as Fortran ES<width>.<decimals>E<exp_digits>: d.ddd...E+ee, right-justified.

    With exp_digits = 1 the exponent has one digit ("E-7"); a larger exponent gives asterisks, as in
    Fortran. Also used for 1PE<width>.<decimals>E1, which prints the same characters.
    """
    nf = _nonfinite(width, float(x))
    if nf is not None:
        return nf
    mant, ex = f"{float(x):.{decimals}E}".split("E")
    digits = ex[1:].lstrip("0") or "0"
    if exp_digits == 1:
        if len(digits) > 1:
            return "*" * width
        text = f"{mant}E{ex[0]}{digits}"
    else:
        text = f"{mant}E{ex[0]}{digits.zfill(exp_digits)}"
    return text.rjust(width) if len(text) <= width else "*" * width


def default_heads():
    """char_head ('*' in each of 11 lines), int_head (48 x -32768) and real_head (50 x 1.7e38)."""
    return ["*"] * 11, [INT_NULL] * 48, np.full(50, REAL_NULL, dtype=_f32)


def series_lines(y, width, dec, per_line):
    """The lines of the series: per_line values of ES<width>.<dec>E1 each. smsim.fast replaces this by a compiled formatter."""
    return ["".join(fortran_es(v, width, dec, 1) for v in y[k:k + per_line]) for k in range(0, len(y), per_line)]


def smc_write(path, y, char_head, itype, int_head, real_head, comments, precision="standard", nu_out=99):
    """Write series y to an SMC file. Ports SMCWrite.

    char_head: 11 strings, int_head: 48 ints, real_head: 50 floats (all are copied, not changed).
    itype: 0 unknown, 1 uncorrected accelerogram, 2 corrected, 3 velocity, 4 displacement, 5 response
    spectra, or negative to print char_head[0] as the title. comments: list of strings, the first
    int_head(16) of them are written. Values of y smaller than 1e-9 in magnitude are written as 0.
    Header entries set here: the peak value (text header 7), int_head(47), real_head(29 to 32). If the
    earthquake coordinates (real_head 3, 4) and the station coordinates (real_head 11, 12) are set,
    real_head(17) becomes the epicentral distance in km from distaz (Fortran tests real_head(3) twice,
    as here). Prints the line ' nu_out, Output file name = ' that Fortran prints, with the unit number
    nu_out (get_lun gives 99 unless units are open). Returns the headers as the Fortran arguments are left.
    """
    npts = int(int_head[16])
    y = np.asarray(y, dtype=_f32)[:npts]
    ih = list(int_head)
    rh = np.array(real_head, dtype=_f32)
    print(ld_str(" nu_out, Output file name = ") + ld_int(nu_out) + ld_str(", ") + str(path))
    if rh[2] != rh[0] and rh[10] != rh[0] and rh[11] != rh[0]:
        from .util import distaz
        rh[16] = distaz(-1.0, rh[2], rh[3], rh[10], rh[11])[1]
    ch = [s.ljust(80)[:80] for s in char_head]
    from .util import mnmaxidx
    ymin, ymax, imin, imax = mnmaxidx(y, 1, npts)  # strict comparisons: NaN values are skipped
    peak = ymin if abs(ymin) > abs(ymax) else ymax
    line7 = ch[6]
    line7 = line7[:33] + "pk mtn =" + " " * 19 + line7[60:]
    line7 = line7[:41] + fortran_es(peak, 9, 3, 1) + line7[50:]
    ch[6] = line7
    high = precision[:4] == "HIGH"
    ih[46] = 8 if high else ih[0]
    dt = _f32(1.0) / rh[1]
    rh[28] = _f32(imax) * dt
    rh[29] = ymax
    rh[30] = _f32(imin) * dt
    rh[31] = ymin
    out = [CHEAD1[itype].ljust(26) if itype >= 0 else ch[0]]
    out += ch[1:11]
    for k in range(0, 48, 8):
        out.append("".join(f"{v:10d}" for v in ih[k:k + 8]))
    out.append(fortran_es(rh[0], 15, 6) + fortran_es(rh[1], 15, 5) + "".join(fortran_es(v, 15, 6) for v in rh[2:5]))
    for k in range(5, 50, 5):
        out.append("".join(fortran_es(v, 15, 6) for v in rh[k:k + 5]))
    for c in comments[:ih[15]]:
        out.append(c.ljust(80)[:80])
    y = np.where(np.abs(y) < _f32(1.0e-9), _f32(0.0), y)
    width, dec, per_line = (14, 7, 5) if high else (10, 4, 8)
    out += series_lines(y, width, dec, per_line)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")
    return ch, ih, rh


def _nint(x):
    """Fortran NINT of a REAL: nearest integer, halves away from zero."""
    x = float(_f32(x))
    return int(np.floor(abs(x) + 0.5)) * (1 if x >= 0 else -1)


def smc_read(path, tskip, tlength):
    """Read an SMC file. Ports SMCRead.

    Returns (y, char_head, int_head, real_head, comments) with the Fortran layout of the headers (lists
    of 11 strings and 48 ints, 50 float32, comment strings). The series y starts tskip seconds into the
    record and has tlength seconds; tlength < 0 or beyond the end gives the rest of the record, and
    int_head(17) becomes the number of points returned. tlength = 0 reads only the headers (y is empty).
    Unevenly sampled data (real_head(2) == real_head(1)) give int_head(17) = 2 and y = 0.
    """
    lines = open(path).read().split(chr(10))
    pos = 0
    char_head = [ln.ljust(80)[:80] for ln in lines[:11]]
    pos = 11
    int_head = [int(lines[pos + k // 8][10 * (k % 8):10 * (k % 8) + 10]) for k in range(48)]
    pos += 6
    real_head = np.array([float(lines[pos + k // 5][15 * (k % 5):15 * (k % 5) + 15]) for k in range(50)],
                         dtype=_f32)
    pos += 10
    comments = [ln.ljust(80)[:80] for ln in lines[pos:pos + int_head[15]]]
    pos += int_head[15]
    sps = real_head[1]
    if real_head[1] == real_head[0]:
        int_head[16] = 2
        return np.zeros(2, dtype=_f32), char_head, int_head, real_head, comments
    nskip = _nint(_f32(tskip) * sps)
    npts_in = int_head[16]
    npts2read = _nint(_f32(tlength) * sps)
    if tlength < 0.0:
        npts_out = npts_in - nskip
    elif nskip + npts2read <= npts_in:
        npts_out = npts2read
    else:
        npts_out = npts_in - nskip
    int_head[16] = npts_out
    if tlength == 0.0:
        return np.zeros(0, dtype=_f32), char_head, int_head, real_head, comments
    width, per_line = (14, 5) if int_head[46] == 8 else (10, 8)
    vals = []
    for ln in lines[pos:]:
        for k in range(0, per_line * width, width):
            if len(vals) < npts_out + nskip and ln[k:k + width].strip():
                vals.append(float(ln[k:k + width]))
        if len(vals) >= npts_out + nskip:
            break
    y = np.array(vals, dtype=_f32)[nskip:nskip + npts_out]
    return y, char_head, int_head, real_head, comments
