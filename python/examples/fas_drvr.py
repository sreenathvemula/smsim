"""Python equivalent of FAS_DRVR.FOR: Fourier amplitude spectra (displacement, velocity, acceleration, and
oscillator response) of the stochastic model at chosen frequencies, written to a column file.

Reads the same answers the Fortran program reads from standard input, one line per prompt and in the same
order, so a control file made for FAS_DRVR works here:

    python fas_drvr.py < control.txt         # or: python fas_drvr.py control.txt

The prompts, in order (a prompt marked [..] is asked only under that condition):
    message line
    params file name                              (blank = fas_drvr.params; re-asked until the file exists)
    summary file name                             (blank = fas_drvr.<params stem>.sum, see below)
    individual frequencies? (y/n)
        [y] nfreq, then nfreq frequencies         (list-directed)
        [n] freqlow, freqhigh, nfreq              (log-spaced; a zero ends the program)
    compute response spectrum? (y/n)
        [y] individual periods? (y/n)
            [y] damping, nper, then nper periods
            [n] damping, perlow, perhigh, nper    (nper > 4 ends the program)
    Rrup                                          list-directed
    amag                                          list-directed
    column file name                              (blank = <params stem>.mMMMMrps<Rps>_fs.col)
    compute results for another r and M?          (blank or n ends; anything else returns to Rrup)

The suggested names are built from the params file name exactly as in the Fortran, including a directory
part, so the tests give names relative to the working folder. Output as in Fortran: the summary file
(banner, message, date, the write_params echo, and for each M and R the source parameters and the elapsed
time) and the column file (columns M Rrup F_FF Rps Freq Per fds fvs fas ln_fas and, for each oscillator
period, FAS_OSCD, FAS_OSCV, FAS_OSCA). File names are relative to the working folder. The driver calls
get_params with tdflag = .false. and leaves rrup = 0, as the Fortran does.
"""

import sys
from contextlib import ExitStack
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.fortran_io import Console, es_, f_, f32
from smsim.paramsio import banner
from smsim.util import date_and_time, time_diff, trim_text
from smsim.driver_io import date_lines, index_last_dot, is_blank4, mag_dist_name, place, stem_head, stop_line, upper1
from smsim.params import read_params  # noqa: E402
from smsim.paramsio import write_params  # noqa: E402
from smsim.site import kappa_f  # noqa: E402
from smsim.spectrum import gsprd_freq_side_effects, setup_run, smsimfas  # noqa: E402

_f32 = np.float32
NPERMAX = 4


def run_driver(lines, workdir=".", echo=True):
    """Run the program on the answers in lines. A Fortran STOP keeps the files with the lines written so far, so the files
    are closed (and flushed) whatever stops the run."""
    with ExitStack() as stack:
        _run_driver(lines, workdir, echo, stack)


def _run_driver(lines, workdir, echo, stack):
    con = Console(lines, echo)
    wd = Path(workdir)
    pi = _f32(4.0) * np.arctan(_f32(1.0))  # REAL pi of the program

    con.prompt(" Enter a message, if desired: ")
    message = con.read_line()[:80]

    while True:
        con.prompt(' Enter name of file with parameters ("Enter" = fas_drvr.params; ctl-brk to quit): ')
        f_params = trim_text(con.read_line()[:300])
        if f_params == "":
            f_params = "fas_drvr.params"
        if (wd / f_params).exists() or Path(f_params).exists():
            break
        con.prompt(" ******* FILE DOES NOT EXIST ******* ")
    pfile = wd / f_params if (wd / f_params).exists() else Path(f_params)
    indexp = index_last_dot(f_params, -1)  # indexp = -1 when there is no '.'

    f_suggest = trim_text("fas_drvr." + f_params[:indexp] + "sum")
    con.prompt(' Enter name of summary file ("Enter" = ' + f_suggest + "):")
    f_sum = con.read_line()[:400]
    f_sum = f_suggest if is_blank4(f_sum) else trim_text(f_sum)
    nout = stack.enter_context(open(wd / f_sum, "w"))

    def wsum(text=""):
        nout.write(text + "\n")

    banner(nout)
    wsum(message)
    wsum(" output file: " + f_sum)
    wsum(" *** Results computed using FAS_DRVR ***")
    date, time_start = date_and_time()
    wsum()
    for ln in date_lines(date, time_start):
        wsum(ln)
    wsum()

    freq = np.zeros(1000, dtype=_f32)
    con.prompt(" Enter individual frequencies? (y/n): ")
    if upper1(con.read_line()) == "Y":
        con.prompt(" Enter nfreqs: ")
        nfreq = con.read_ints(1)[0]
        for i in range(nfreq):
            con.prompt("    Enter frequency for FAS: ")
            freq[i] = con.read_list(1)[0]
    else:
        con.prompt(" Enter freqlow, freqhigh, nfreq (freq .ne. 0!): ")
        freqlow, freqhigh, nfreq = con.read_list(3)
        nfreq = int(nfreq)
        freqlow, freqhigh = _f32(freqlow), _f32(freqhigh)
        if freqlow == 0.0 or freqhigh == 0.0:
            con.prompt(" ******* FREQ = 0 NOT ALLOWED; ABORTING!! *******")
            nout.close()
            return
        for i in range(nfreq):
            expo = _f32(i) / _f32(nfreq - 1) if nfreq != 1 else _f32(np.nan)
            freq[i] = freqlow * (freqhigh / freqlow) ** expo

    per = np.zeros(10, dtype=_f32)
    damp = 0.0
    con.prompt(" Compute response spectrum? (y/n): ")
    psvcalc = upper1(con.read_line())
    if psvcalc == "Y":
        con.prompt(" Enter individual periods? (y/n): ")
        if upper1(con.read_line()) == "Y":
            con.prompt(f" Enter fractional damping, nperiods (max of {NPERMAX:2d}): ")
            damp, nper = con.read_list(2)
            nper = int(nper)
            for i in range(nper):
                con.prompt("    Enter oscillator period: ")
                per[i] = con.read_list(1)[0]
        else:
            con.prompt(f" Enter fractional damping, perlow, perhigh, nperiods (max of {NPERMAX:2d}): ")
            damp, perlow, perhigh, nper = con.read_list(4)
            nper = int(nper)
            perlow, perhigh = _f32(perlow), _f32(perhigh)
            if nper > NPERMAX:
                con.prompt(f" *** ERROR ****** nper = {nper:4d} >  {NPERMAX:3d}; QUITTING!!!!")
                nout.close()
                return
            for i in range(nper):
                per[i] = perlow if nper == 1 else perlow * (perhigh / perlow) ** (_f32(i) / _f32(nper - 1))
    else:
        nper = 0
    damp = _f32(damp)

    p = read_params(pfile, tdflag=False)  # get_params(f_params, .false.)
    write_params(nout, p, False)

    while True:
        con.prompt(" Rrup: ")
        r = _f32(con.read_list(1)[0])
        con.prompt(" amag: ")
        amag = _f32(con.read_list(1)[0])
        base = setup_run(p, float(amag), float(r), rrup=0.0, iaorins=1, idva=0)  # rrup stays 0 in COMMON
        rmod, f_ff = f32(base.rmod), f32(base.f_ff)

        f_suggest = mag_dist_name(
            f_params, indexp, ".mxxxxrps000000_fs.col", amag, rmod,
            [(10.0, 12, 14, 3, 1), (100.0, 11, 14, 4, 1), (1000.0, 10, 14, 5, 1), (None, 9, 14, 6, 1)])
        con.prompt(' Enter name of column file for FAS results ("Enter" = ' + f_suggest + "):")
        f_col = con.read_line()[:400]
        f_col = f_suggest if is_blank4(f_col) else trim_text(f_col)
        ncol = stack.enter_context(open(wd / f_col, "w"))
        ncol.write(" Parameter file: " + f_params + "\n")

        colfds = stem_head("fds:", f_col, 12)
        colfvs = stem_head("fvs:", f_col, 12)
        colfas = stem_head("fas:", f_col, 12)
        big = [" "] * 350
        for a, b, text in ((5, 5, "M"), (10, 13, "Rrup"), (17, 20, "F_FF"), (26, 28, "Rps"), (31, 38, "Freq(Hz)"),
                           (43, 48, "Per(s)"), (50, 61, colfds), (63, 74, colfvs), (76, 87, colfas),
                           (91, 97, "ln_fas")):
            place(big, a, b, text)
        iseg = 43
        for iper in range(nper):
            iseg += 54
            per_c = trim_text(f_(7, 3, per[iper]))
            n = len(per_c)
            buf_c = list(" FAS_OSCD_T0000000 FAS_OSCV_T0000000 FAS_OSCA_T0000000")
            place(buf_c, 19 - n, 18, per_c)
            place(buf_c, 37 - n, 36, per_c)
            place(buf_c, 55 - n, 54, per_c)
            place(big, iseg + 1, iseg + 54, "".join(buf_c))
        irecord_length = 97 + 54 * nper
        ncol.write("".join(big[:irecord_length]) + "\n")

        date, time_start = date_and_time()
        fds = smsimfas(freq[:nfreq], base)  # iaorins = 1, idva = 0
        fds = fds.astype(_f32)
        if nfreq > 0:
            gsprd_freq_side_effects(base)  # spect_amp left r_ref = 1 in COMMON (gsprd option 2) for the next smsimfas
        last = base  # the run whose spect_scale and const_am0_gsprd values stay in COMMON
        psv = np.zeros((nper, nfreq), dtype=_f32)
        for iper in range(nper):
            perosc = per[iper]
            fosc = _f32(1.0) / perosc
            runosc = setup_run(p, float(amag), float(r), rrup=0.0, iaorins=2, idva=0, fosc=float(fosc), damp=float(damp))
            psv[iper] = smsimfas(freq[:nfreq], runosc).astype(_f32)
            if nfreq > 0:
                gsprd_freq_side_effects(runosc)
            last = runosc

        wsum()
        wsum(" *********** NEW R AND M ***********")
        wsum(" Rrup, f_ff, Rps, amag, kappa = "
             + "".join(" " + es_(10, 3, v) for v in (r, f_ff, rmod, amag, kappa_f(float(amag), p))))
        sc = last.scale
        wsum("  const=  " + es_(10, 3, last.gs.const))  # const of the last smsimfas call (r_ref = 1 after the first)
        if p.numsource in (1, 2, 11):
            wsum("  amag, stress, fa, fb= " + "".join(" " + es_(10, 3, v) for v in (amag, sc.stress, sc.fa, sc.fb)))
        else:
            wsum("  amag, fa, fb= " + "".join(" " + es_(10, 3, v) for v in (amag, sc.fa, sc.fb)))
        wsum("  am0, am0b_m0fa= " + "".join(" " + es_(10, 3, v) for v in (sc.am0, sc.am0b_m0)))

        xmin = _f32(1.0e-30)
        twopi = _f32(2.0) * pi
        for i in range(nfreq):
            fr = freq[i]
            per4freq = _f32(1.0e10)
            if fr != 0.0:
                per4freq = _f32(1.0) / fr
            fds4output = _f32(0.0) if fds[i] < xmin else fds[i]
            fvs = (twopi * fr) * fds[i]
            if fvs < xmin:
                fvs = _f32(0.0)
            fas = (twopi * fr) * fvs
            if fas < xmin:
                fas = _f32(0.0)
                alogfas = _f32(-99.9)
            else:
                alogfas = np.log(fas)
            row = (" " + f_(4, 2, amag) + " " + f_(7, 2, r) + " " + f_(6, 2, f_ff) + " " + f_(7, 2, rmod)
                   + es_(10, 3, fr) + es_(10, 3, per4freq) + " " + es_(12, 5, fds4output) + " " + es_(12, 5, fvs)
                   + " " + es_(12, 5, fas) + f_(9, 4, alogfas))
            big = list(row.ljust(350))
            iseg = 43
            for iper in range(nper):
                iseg += 54
                if psv[iper, i] < xmin:
                    fas_oscd = fas_oscv = fas_osca = _f32(0.0)
                else:
                    perosc = per[iper]
                    fas_oscd = psv[iper, i] / (_f32(2) * pi / perosc)
                    radfreq = _f32(2) * pi * fr
                    fas_oscv = radfreq * fas_oscd
                    fas_osca = radfreq * fas_oscv
                place(big, iseg + 1, iseg + 54, "".join(sp7 + es_(11, 4, v) for sp7, v in
                                                        (("       ", fas_oscd), ("       ", fas_oscv),
                                                         ("       ", fas_osca))))
            ncol.write("".join(big[:irecord_length]) + "\n")
        ncol.close()

        wsum()
        date, time_stop = date_and_time()
        wsum()
        wsum(stop_line(time_stop))
        wsum(" Elapsed time (sec):  " + es_(10, 3, time_diff(time_start, time_stop)))

        con.prompt(' Compute results for another r and M (y/n;"Enter"=quit)? ')
        buf = con.read_line() if not con.at_eof() else ""
        if is_blank4(buf) or buf[:1] in ("n", "N"):
            break
    nout.close()


def main(argv):
    src = open(argv[1]).read().splitlines() if len(argv) > 1 else sys.stdin.read().splitlines()
    run_driver(src)


if __name__ == "__main__":
    main(sys.argv)
