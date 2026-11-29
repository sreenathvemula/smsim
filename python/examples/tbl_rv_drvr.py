"""Python equivalent of tbl_rv_drvr.for: tables of random-vibration PGA, PGV or response spectra against
distance and magnitude, with the BJF site-amplification ratio applied.

The Fortran program asks only for the name of the control file on standard input ("Enter" = tbl_rv_drvr.ctl,
re-asked until the file exists), so run_driver takes the lines of standard input:

    python tbl_rv_drvr.py [tbl_rv_drvr.ctl]

Control file (comment lines start with ! or |; each value line follows its comment lines, read as in
skipcmnt: the first line of a group is always a comment line):
    date of the control-file version (must be 08/24/10, otherwise the program stops)
    summary file name
    message
    params file name
    tag for the table file names (up to 60 characters)
    V1 V2                       (BJF velocities; the ratio PSV(V2)/PSV(V1) multiplies PGA and PSV, not PGV)
    amaglow damag nmag
    rrlow rrhigh ndist          (log-spaced Rxh)
    i_units                     (0 = cgs, 1 = g, for PGA and PSA)
    i_type_rs                   (0 = Sd, 1 = PSV, 2 = PSA)
    damp nper
    nper lines of  per h        (per < 0: PGV; per = 0: PGA; per > 0: response spectrum; h in km, r = sqrt(Rxh^2 + h^2))

Output as in Fortran: the summary file (banner, the control-file comments and values, the write_params echo,
fup, one block per period) and one table per period, <tag><per as _pgv, _pga or 0p10>.tbl, with columns
Rxh logRxh h R logR f_ff rmod and, for each magnitude, the amplitude and its log10. File names are relative
to the working folder.

Reproduced Fortran behaviour. rmod = rmod_calc(r, amag, ...) is called once per distance BEFORE the loop over
magnitudes, so it uses the amag left by the previous call (the last magnitude of the previous distance, or 0
for the first call), and gm_rv uses that rmod for every magnitude of the distance, while the f_ff and rmod
columns print the same stale values. With a magnitude-independent finite-fault factor this has no effect. An
illegal i_type_rs prints a message but the run continues with the previous unit factor (0 at the start).
"""

import sys
from contextlib import ExitStack
from dataclasses import replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.site import bjfv1v2f  # noqa: E402
from smsim.constants import TWOPI  # noqa: E402
from smsim.fortran_io import ld_int, Console, es_, f_, f32, i_
from smsim.paramsio import banner
from smsim.util import date_and_time, skipcmnt, time_diff, trim_text
from smsim.driver_io import date_lines, is_blank4
from smsim.params import read_params  # noqa: E402
from smsim.paramsio import write_params  # noqa: E402
from smsim.path import const_am0_gsprd, rmod_calc  # noqa: E402
from smsim.rv import get_fup, gm_rv  # noqa: E402
from smsim.spectrum import setup_run  # noqa: E402

_f32 = np.float32


def construct_fname(tag, period):
    """File name of one table: tag + '_pgv', '_pga' or the period as 0p10, 5p00, 10p0, + '.tbl'. Ports Construct_Fname."""
    if period < 0.0:
        per_c = "_pgv"
    elif period == 0.0:
        per_c = "_pga"
    else:
        per_c = f_(4, 1, period) if period >= 10.0 else f_(4, 2, period)
        per_c = per_c.replace(".", "p", 1)
    return trim_text(trim_text(tag) + per_c + ".tbl")


def log10_f32(x):
    x = _f32(x)
    with np.errstate(divide="ignore", invalid="ignore"):
        return float(np.log10(x))


def run_driver(lines, workdir=".", echo=True):
    """Run the program on the answers in lines. A Fortran STOP keeps the files with the lines written so far, so the files
    are closed (and flushed) whatever stops the run."""
    with ExitStack() as stack:
        _run_driver(lines, workdir, echo, stack)


def _run_driver(lines, workdir, echo, stack):
    con = Console(lines, echo)
    wd = Path(workdir)

    while True:
        con.prompt(" Enter name of control file (cr = tbl_rv_drvr.ctl; ctl-brk to quit): ")
        f_ctl = con.read_line()[:80]
        if is_blank4(f_ctl):
            f_ctl = "tbl_rv_drvr.ctl"
        f_ctl = trim_text(f_ctl)
        if (wd / f_ctl).exists():
            break
        con.prompt(" ******* CONTROL FILE " + f_ctl + " DOES NOT EXIST, ENTER A VALID FILE NAME ******* ")
    ctl = Console((wd / f_ctl).read_text().splitlines(), echo=False)

    skipcmnt(ctl)
    date_ctl_in = trim_text(ctl.read_a(30))
    if "08/24/10" != date_ctl_in:
        con.prompt(" The control file has the wrong date; STOP!")
        return

    cm = skipcmnt(ctl)
    f_sum = trim_text(ctl.read_a(80))
    nu_sum = stack.enter_context(open(wd / f_sum, "w"))

    def wsum(text=""):
        nu_sum.write(text + "\n")

    banner(nu_sum)
    for c in cm:
        wsum(c)
    wsum(f_sum)

    for c in skipcmnt(ctl):
        wsum(c)
    message = trim_text(ctl.read_a(80))
    wsum(" " + message)

    for c in skipcmnt(ctl):
        wsum(c)
    f_param = trim_text(ctl.read_a(80))
    wsum(f_param)

    for c in skipcmnt(ctl):
        wsum(c)
    tag4fname = trim_text(ctl.read_a(60))
    wsum(tag4fname)

    for c in skipcmnt(ctl):
        wsum(c)
    v1, v2 = (_f32(v) for v in ctl.read_list(2))
    wsum("  " + f_(7, 2, v1) + " " + f_(7, 2, v2))

    for c in skipcmnt(ctl):
        wsum(c)
    amaglow, damag, nmag = ctl.read_list(3)
    amaglow, damag, nmag = _f32(amaglow), _f32(damag), int(nmag)
    wsum("  " + f_(4, 2, amaglow) + " " + f_(4, 2, damag) + " " + i_(2, nmag))
    amag4print = [_f32(_f32(imag) * damag + amaglow) for imag in range(nmag)]  # float(imag-1)*damag + amaglow
    amaghigh = amag4print[nmag - 1]

    for c in skipcmnt(ctl):
        wsum(c)
    rrlow, rrhigh, ndist = ctl.read_list(3)
    rrlow, rrhigh, ndist = _f32(rrlow), _f32(rrhigh), int(ndist)
    wsum("  " + f_(6, 2, rrlow) + " " + f_(7, 2, rrhigh) + " " + i_(3, ndist))
    dlogr = _f32(_f32(1.0) / _f32(ndist - 1)) * np.log10(_f32(rrhigh / rrlow))

    wsum(" *** Results computed using tbl_rv_drvr ***")
    date, time_begin = date_and_time()
    wsum()
    for ln in date_lines(date, time_begin):
        wsum(ln)
    wsum()
    wsum(" file with parameters: " + f_param[:20])

    p = read_params(wd / f_param, tdflag=False)
    write_params(nu_sum, p, False)
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff)
    wsum(" fup calculated in driver = " + es_(10, 3, fup))

    for c in skipcmnt(ctl):
        wsum(c)
    i_units = ctl.read_ints(1)[0]
    wsum(ld_int(i_units))

    for c in skipcmnt(ctl):
        wsum(c)
    i_type_rs = ctl.read_ints(1)[0]
    wsum(ld_int(i_type_rs))

    for c in skipcmnt(ctl):
        wsum(c)
    damp, nper = ctl.read_list(2)
    damp, nper = _f32(damp), int(nper)
    wsum("  " + f_(5, 3, damp) + " " + i_(3, nper))

    for c in skipcmnt(ctl):
        wsum(c)

    amag = _f32(0.0)  # COMMON amag, zero until the first magnitude of the first distance is set
    unit_fctr = _f32(0.0)
    freq_osc = _f32(0.0)
    smsim_out = [_f32(0.0)] * 30
    for _ in range(nper):
        perosc, h = (_f32(v) for v in ctl.read_list(2))
        wsum()
        if perosc > 0.0:
            freq_osc = _f32(TWOPI) / perosc

        f_tbl = construct_fname(tag4fname, perosc)
        nu_tbl = stack.enter_context(open(wd / f_tbl, "w"))

        def wtbl(text=""):
            nu_tbl.write(text + "\n")

        if perosc < 0.0:  # pgv
            wtbl(" log pgv(cm/s)")
            iaorins, idva, amp_bjf, unit_fctr = 1, 1, _f32(1.0), _f32(1.0)
        elif perosc == 0.0:  # pga
            if i_units == 0:
                wtbl(" log pga(cm/s/s)")
                unit_fctr = _f32(1.0)
            else:
                wtbl(" log pga(g)")
                unit_fctr = _f32(1.0) / _f32(981.0)
            iaorins, idva = 1, 2
            amp_bjf = _f32(bjfv1v2f(perosc, v1, v2))
        else:  # response spectrum
            iaorins, idva = 2, 0
            amp_bjf = _f32(bjfv1v2f(perosc, v1, v2))
            if i_type_rs == 0:
                wtbl(" log Sd(cm), T, damp = " + f_(8, 4, perosc) + " " + f_(5, 2, damp))
                unit_fctr = _f32(1.0)
            elif i_type_rs == 1:
                wtbl(" log psv(cm/s), T, damp = " + f_(8, 4, perosc) + " " + f_(5, 2, damp))
                unit_fctr = _f32(1.0)
            elif i_type_rs == 2:
                if i_units == 0:
                    wtbl(" log psa(cm/s/s), T, damp = " + f_(8, 4, perosc) + " " + f_(5, 2, damp))
                    unit_fctr = _f32(1.0)
                else:
                    wtbl(" log psa(g), T, damp = " + f_(8, 4, perosc) + " " + f_(5, 2, damp))
                    unit_fctr = _f32(1.0) / _f32(981.0)
            else:
                con.prompt(f" QUITTING!!! Illegal value of i_type_rs (={i_type_rs:3d})")

        wsum(" Writing results into table " + f_tbl)
        wsum(" Perosc, h, V1, V2, AmpBJF: " + f_(7, 3, perosc) + " " + f_(6, 2, h) + " " + f_(6, 1, v1)
             + f_(6, 1, v2) + " " + es_(10, 3, amp_bjf))

        for ln in date_lines(date, time_begin):
            wtbl(ln)
        wtbl(" file with input parameters: " + f_param[:20])
        wtbl(" maglow, maghigh, dmag, nmag:")
        wtbl("  " + "".join(" " + f_(5, 2, v) for v in (amaglow, amaghigh, damag)) + " " + i_(3, nmag))
        wtbl(" rlow, rhigh, dlogr, ndist:")
        wtbl("  " + "".join(" " + f_(6, 1, v) for v in (rrlow, rrhigh, dlogr)) + " " + i_(3, ndist))
        wtbl("     Rxh logRxh    h       R  logR   f_ff    rmod"
             + "".join("       " + f_(4, 2, a) + " logPSA" for a in amag4print))

        for idist in range(ndist):
            rxh = _f32(rrlow * _f32(10.0) ** (dlogr * _f32(idist)))
            r = _f32(np.sqrt(_f32(rxh ** 2 + h ** 2)))
            # rmod_calc uses the amag of the previous call (stale), see the module docstring
            rmod_s, f_ff_s = rmod_calc(float(r), float(amag), p)
            rmod_s, f_ff_s = f32(rmod_s), f32(f_ff_s)
            for imag in range(nmag):
                amag = amag4print[imag]
                con.prompt(f"+ Compute: per, r, f_ff, rmod, m = {f_(7, 3, perosc)} {f_(6, 1, r)} {f_(4, 1, f_ff_s)} "
                           f"{f_(6, 1, rmod_s)} {f_(5, 2, amag)}")
                run = setup_run(p, float(amag), float(r), rrup=0.0, iaorins=iaorins, idva=idva, damp=float(damp))
                gs = const_am0_gsprd(p, run.scale.am0, float(amag), rmod_s, 0.0)
                run = replace(run, rmod=rmod_s, f_ff=f_ff_s, gs=gs)
                out = _f32(gm_rv(run, fup, float(perosc)).gmsim)
                if perosc > 0.0:  # only for response spectra
                    if i_type_rs == 0:
                        out = _f32(out / freq_osc)
                    if i_type_rs == 2:
                        out = _f32(out * freq_osc)
                smsim_out[imag] = out
            vals = [_f32(amp_bjf * unit_fctr * smsim_out[k]) for k in range(nmag)]
            wtbl(" " + f_(7, 2, rxh) + "  " + f_(5, 2, np.log10(rxh)) + " " + f_(4, 1, h) + " " + f_(7, 2, r) + " "
                 + f_(5, 2, np.log10(r)) + " " + f_(7, 2, f_ff_s) + " " + f_(7, 2, rmod_s)
                 + "".join(" " + es_(10, 3, v) + " " + f_(6, 3, log10_f32(v)) for v in vals))
        nu_tbl.close()

    wsum()
    date, time_end = date_and_time()
    wsum(" Total elapsed time (sec):  " + es_(10, 3, time_diff(time_begin, time_end)))
    nu_sum.close()


def main(argv):
    # the only standard-input answer is the control file name
    src = [argv[1]] if len(argv) > 1 else sys.stdin.read().splitlines()
    run_driver(src)


if __name__ == "__main__":
    main(sys.argv)
