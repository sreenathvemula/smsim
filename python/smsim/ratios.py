"""ratios_of_loop_program_output: ratios of the ground-motion intensity measures in two column files written by
tmrsk_loop_rv_drvr, tmrsk_loop_td_drvr or fmrsk_loop_fas_drvr (ratios_of_loop_program_output.for).

Public API
    ListReader(path)        a formatted file read with list-directed READ(unit,*), as the Fortran program reads the
                            two column files (blank, comma and tab separators, null values, r*c repeats, "/" ends
                            the read, a short record continues on the next one, the rest of a record is dropped)
        skip(n)             SKIP(lunit, n) of smsim_util_subs.for (EOFError past the last record)
        read_reals(n)       READ(unit,*,iostat=status) (dum(i), i=1,n): (values as float32, ok); ok is False where
                            Fortran gives a nonzero status (end of file or a bad token)
    ratio_row(...)          f1/f2, f2/f1 and their squares for one pair of records
    run(ctl_name, workdir)  the whole program: reads the control file, writes the summary and output files
    FortranRuntimeError     a Fortran run-time error (here: end of file in SKIP or in a control-file read)

Where the Fortran program has undefined behaviour (ncol4gmim below 1 or above the length of dum, a control file that
ends early) Python raises ValueError or FortranRuntimeError. dum holds max(60, ncols2read) values, not the 60 of Fortran. The file names of the two
input files are opened with status='unknown', so a missing file is created empty and the first SKIP then fails
with end of file (Fortran run-time error). The summary and output files are opened in the same way; naming them
alike makes gfortran write both units into one file at overlapping positions and is not reproduced.
"""

from pathlib import Path

import numpy as np

from .driver_io import Sum
from .fortran_io import FortranRuntimeError, FortranStop, Records, f32, ffmt, ld_line
from .util import trim_text

F32 = np.float32
DATE_CTL_CORRECT = "03/03/16"
DEFAULT_CTL = "ratios_of_loop_program_output.ctl"
INT_MIN = -2147483648

HEADER = ("(2x,a, 10x,a, 9x,a, 4x,a, 2x,a, 2x,a, 4x,a, 4x,a, 1x,a, 1x,a, 2x,a, 2x,a, 2x,a, 2x,a, 1x,a, 1x,a, "
          "1x,a, 1x,a, 2x,a, 2x,a, 9x,a, 9x,a, 6x,a, 6x,a, 2x,a, 2x,a)")
HEAD_NAMES = ("damp", "per", "freq", "m", "Rjb_f1", "Rjb_f2", "h_f1", "h_f2", "Rrup_f1", "Rrup_f2", "FFF_f1",
              "FFF_f2", "Rps_f1", "Rps_f2", "k0_f1", "k0_f2", "numsrc_f1", "numsrc_f2", "stress_f1", "stress_f2",
              "y_f1", "y_f2", "f1/f2", "f2/f1", "(f1/f2)^2", "(f2/f1)^2")
ROW = ("(1x,f5.3, 1x,es12.5, 1x,es12.5, 1x,f4.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, "
       "1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f5.3, 1x,f5.3, 8x,i2, 8x,i2, 4x,f7.2, 4x,f7.2, 1x,es12.5, 1x,es12.5, "
       "2x,f9.4, 2x,f9.4, 2x,f9.4, 2x,f9.4)")


def _to_int(x):
    """INT(real): truncation toward zero; gfortran on x86 gives -2**31 for NaN, Infinity and values out of range."""
    if x != x or abs(x) >= 2147483648.0:
        return INT_MIN
    return int(x)


def _record(dum, which_program, ncol4gmim):
    """Unpack one record (dum is 1-based through dum[i-1]) into the quantities the program uses."""
    d = lambda i: dum[i - 1]  # noqa: E731
    if which_program in (1, 2):
        r = dict(damp=d(1), per=d(2), freq=d(3), m=d(4), rjb=d(5), h=d(6), rrup=d(7), fff=d(8), rps=d(9), k0=d(10),
                 numsrc=_to_int(d(11)), stress=d(12))
    else:  # fmrsk_loop_fas_drvr: no damping column
        r = dict(damp=f32(9.999), freq=d(1), per=d(2), m=d(3), rjb=d(4), h=d(5), rrup=d(6), fff=d(7), rps=d(8),
                 k0=d(9), numsrc=_to_int(d(10)), stress=d(11))
    r["y"] = d(ncol4gmim)
    return r


def ratio_row(a, b):
    """f1/f2, f2/f1 and their squares in REAL arithmetic (-999 for all four when y_f1 < 0)."""
    if a["y"] < 0:
        return (-999.0,) * 4
    y1, y2 = F32(a["y"]), F32(b["y"])
    with np.errstate(all="ignore"):
        q12, q21 = y1 / y2, y2 / y1
        return float(q12), float(q21), float(q12 * q12), float(q21 * q21)


# ----------------------------------------------------------------------------------- the program
def run(ctl_name, workdir=".", out=print):
    """Run the program on control file ctl_name (in workdir); `out` receives the screen output lines.
    Raises FortranStop where Fortran STOPs and FortranRuntimeError where it fails with a run-time error."""
    wd = Path(workdir)
    f_ctl = trim_text(str(ctl_name)) or DEFAULT_CTL
    ctl_path = Path(f_ctl) if Path(f_ctl).is_absolute() else wd / f_ctl
    if not ctl_path.exists():
        raise FortranStop(" ******* FILE DOES NOT EXIST ******* ")
    handles = []
    try:
        _run(Records.from_file(ctl_path), wd, f_ctl, handles, out)
    except EOFError as e:
        raise FortranRuntimeError(str(e)) from e
    finally:
        for h in handles:
            h.close()


def _open_input(wd, name):
    p = wd / name
    if not p.exists():
        p.touch()  # OPEN(status='unknown') creates a missing file
    return Records.from_file(p)


def _run(ctl, wd, f_ctl, handles, out):
    ctl.skipcmnt()
    date_in = trim_text(ctl.read_a(30))
    if date_in != DATE_CTL_CORRECT:
        raise FortranStop(" The control file has the wrong date; update your control file and rerun the program!")

    ctl.skipcmnt()
    f_sum = trim_text(ctl.read_a(200))
    nu_sum = Sum(wd / f_sum)
    handles.append(nu_sum)
    nu_sum.write(" Output of program ratios_from_rv_td_loop_drvr:")
    nu_sum.write("   Control file = " + f_ctl)

    ctl.skipcmnt()
    f_out = trim_text(ctl.read_a(200))
    nu_out = Sum(wd / f_out)
    handles.append(nu_out)
    nu_sum.write("   Output file = " + f_out)

    ctl.skipcmnt()
    per_epsilon = F32(ctl.read_list("f")[0])
    nu_sum.write(ffmt("(a, 1x,es10.3)", " Relative accuracy of periods for equality = ", float(per_epsilon)))

    ctl.skipcmnt()
    which_program = ctl.read_list("i")[0]
    ctl.skipcmnt()
    nskip_f1, nskip_f2 = ctl.read_list("ii")
    ctl.skipcmnt()
    ncols_f1, ncol4_f1, ncols_f2, ncol4_f2 = ctl.read_list("iiii")
    ctl.skipcmnt()

    f_f1 = trim_text(ctl.read_a(200))
    f1 = _open_input(wd, f_f1)
    nu_sum.write("   Input file 1 = " + f_f1)
    nu_out.write("   Input file 1 = " + f_f1)
    f_f2 = trim_text(ctl.read_a(200))
    f2 = _open_input(wd, f_f2)
    nu_sum.write("   Input file 2 = " + f_f2)
    nu_out.write("   Input file 2 = " + f_f2)

    if which_program in (1, 2, 3):
        nu_out.write(ffmt(HEADER, *HEAD_NAMES))
    else:
        raise FortranStop(ffmt("(a, 1x,i3)", " Incorrect value of which_program; QUITTING; which_program = ",
                          which_program))
    for n, ncols in ((ncol4_f1, ncols_f1), (ncol4_f2, ncols_f2)):
        if not 1 <= n <= max(60, ncols):
            raise ValueError("ncol4gmim indexes dum out of bounds")

    f1.skip(nskip_f1)
    f2.skip(nskip_f2)

    n_tmrs = 0
    while True:
        dum, ok = f1.read_reals(ncols_f1)
        if not ok:
            break
        a = _record(dum, which_program, ncol4_f1)
        dum, ok = f2.read_reals(ncols_f2)
        if not ok:
            break
        b = _record(dum, which_program, ncol4_f2)
        n_tmrs += 1
        pa, pb = F32(a["per"]), F32(b["per"])
        with np.errstate(all="ignore"):
            if pa <= 0.0 or pb <= 0.0:
                per_bad = pa != pb
            else:
                per_bad = bool(abs(pb - pa) / pb > per_epsilon)
            if per_bad:
                msg = ld_line(" ERROR:  per_f2, per_f1 not equal; QUIT")
                out(msg)
                nu_sum.write(msg)
                nu_sum.ld(" n_tmrs, per_f2, per_f1 = ", n_tmrs, b["per"], a["per"])
                break
            if F32(b["m"]) != F32(a["m"]):
                out(ld_line(" ERROR:  m_f2, m_f1  not equal; QUIT"))
                out(ld_line(" n_tmrs, m_f2, m_f1 = ", n_tmrs, b["m"], a["m"]))
                break
            if abs(F32(b["rjb"]) - F32(a["rjb"])) / F32(b["rjb"]) > per_epsilon:
                out(ld_line(" ERROR:  rjb_f2, rjb_f1  not epsilon; QUIT"))
                out(ld_line(" n_tmrs, rjb_f2, rjb_f1 = ", n_tmrs, b["rjb"], a["rjb"]))
                break
            if abs(F32(b["rps"]) - F32(a["rps"])) / F32(b["rjb"]) > per_epsilon:  # divides by Rjb, as Fortran does
                out(ld_line(" ERROR:  rps_f2, rps_f1  not within epsilon; QUIT"))
                out(ld_line(" n_tmrs, rps_f2, rps_f1 = ", n_tmrs, b["rps"], a["rps"]))
                break
        r12, r21, r12sq, r21sq = ratio_row(a, b)
        nu_out.write(ffmt(ROW, a["damp"], a["per"], a["freq"], a["m"], a["rjb"], b["rjb"], a["h"], b["h"],
                         a["rrup"], b["rrup"], a["fff"], b["fff"], a["rps"], b["rps"], a["k0"], b["k0"],
                         a["numsrc"], b["numsrc"], a["stress"], b["stress"], a["y"], b["y"],
                         r12, r21, r12sq, r21sq))


def main(argv):
    name = argv[1] if len(argv) > 1 else DEFAULT_CTL
    try:
        run(name, ".")
    except FortranRuntimeError:
        raise
    except FortranStop as e:
        print(str(e))
