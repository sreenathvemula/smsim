"""Python equivalent of fas_td_drvr.for: Fourier spectra, PGA, PGV, PGD, Arias intensity and response spectra
from time-domain stochastic simulations (arithmetic means only), using smsim.fs_td.fs_td.

Reads the same answers the Fortran program reads from standard input, one line per prompt and in the same
order (note that fs_td itself asks for the Fourier-spectra file name, after the simulations):

    python fas_td_drvr.py < control.txt         # or: python fas_td_drvr.py control.txt

The prompts, in order (a prompt marked [..] is asked only under that condition):
    message line
    params file name                           (blank line quits; re-asked until the file exists)
    summary file name                          (blank = <params stem>.fas_td_drvr.sum)
    compute response spectra? (y/n)
    [y] individual periods? (y/n)
        [y] damping, nper, then nper periods   (list-directed, one period per read)
        [n] standard 91 periods? (y/n)
            [y] damping
            [n] damping, perlow, perhigh, nper (log-spaced)
    amag                                       list-directed
    dist                                       list-directed
    [y] column file name for the response spectra   (blank = <stem>.fas_td_drvr_rs.col)
        [not individual periods] write pga, pgv, pgd to a column file? (y/n)
            [y] its name                       (blank = <stem>.fas_td_drvr_pga_pgv_pgd.col)
    save acc and vel time series? (y/n)
        [y] which simulation, then the file name (blank = fas_td_drvr_avd_time_series.col)
    column file name for the Fourier spectra   (asked inside fs_td; blank = <stem>.mMMMMrRRRRR_fs.td.col)
    compute another r and M? (blank or n quits; anything else returns to amag)

Output files as in Fortran: the summary file (banner, write_params echo, one block per M and R), the
response-spectra column file, the pga/pgv/pgd file, the time series file (T A V D) and the Fourier-spectra
column file. File names are relative to the working folder. rrup stays 0, as in the Fortran drivers. fs_td
starts the random generator again from the seed for every M and R, so the same M and R give the same
series. Unlike gm_td, fs_td writes no SD_sims.out.
"""

import sys
from contextlib import ExitStack
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.constants import TWOPI  # noqa: E402
from smsim.driver_io import write_avd_series, date_lines, index_last_dot, is_blank4, STANDARD_PERIODS, stem_head, upper1
from smsim.fortran_io import at_col, Console, es_, f_, i_
from smsim.paramsio import banner
from smsim.util import date_and_time, time_diff, trim_text
from smsim.fs_td import fs_td  # noqa: E402
from smsim.params import read_params  # noqa: E402
from smsim.paramsio import write_params  # noqa: E402
from smsim.site import kappa_f  # noqa: E402
from smsim.spectrum import setup_run  # noqa: E402
from smsim.unitfiles import FortranUnits  # noqa: E402
from smsim.window import get_npts_for_td_calcs  # noqa: E402

_f32 = np.float32


def run_driver(lines, workdir=".", echo=True):
    """Run the program on the answers in lines. A Fortran STOP keeps the files with the lines written so far, so the files
    are closed (and flushed) whatever stops the run."""
    with ExitStack() as stack:
        _run_driver(lines, workdir, echo, stack)


def _run_driver(lines, workdir, echo, stack):
    units = FortranUnits()  # the units of the Fortran run: the time-series file is never closed (smsim.unitfiles)
    stack.callback(units.finish)
    con = Console(lines, echo)
    wd = Path(workdir)
    twopi = _f32(TWOPI)
    per = np.zeros(400, dtype=_f32)
    per[:91] = STANDARD_PERIODS

    con.prompt(" Enter a message, if desired: ")
    message = con.read_line()[:80]

    while True:
        con.prompt(' Enter name of file with parameters ("Enter" to quit): ')
        f_params = trim_text(con.read_line()[:200])
        if f_params == "":
            return
        if (wd / f_params).exists() or Path(f_params).exists():
            break
        con.prompt(" ******* FILE DOES NOT EXIST ******* ")
    pfile = wd / f_params if (wd / f_params).exists() else Path(f_params)
    indexp = index_last_dot(f_params, 1)

    f_suggest = trim_text(f_params[:indexp] + "fas_td_drvr.sum")
    con.prompt(' Enter name of summary file ("Enter" = ' + f_suggest + "):")
    f_out = con.read_line()[:2200]
    f_out = f_suggest if is_blank4(f_out) else trim_text(f_out)
    nout = stack.enter_context(open(wd / f_out, "w"))
    u_nout = units.open_unit()

    def wsum(text=""):
        nout.write(text + "\n")

    banner(nout)
    wsum(message)
    wsum(" summary file: " + f_out)
    wsum(" *** Results computed using fas_td_drvr ***")
    date, time_start = date_and_time()
    wsum()
    for ln in date_lines(date, time_start):
        wsum(ln)
    wsum()
    wsum(" file with parameters: " + f_params)

    con.prompt(" Compute response spectrum? (y/n): ")
    psvcalc = upper1(con.read_line())
    indvidper = " "
    damp = 0.0
    if psvcalc == "Y":
        con.prompt(" Enter individual periods? (y/n): ")
        indvidper = upper1(con.read_line())
        if indvidper == "Y":
            con.prompt(" Enter fractional damping, nperiods: ")
            damp, nper = con.read_list(2)
            nper = int(nper)
            for i in range(nper):
                con.prompt("    Enter oscillator period: ")
                per[i] = con.read_list(1)[0]
        else:
            con.prompt(" Use standard set of 91 periods? (y/n): ")
            standard = upper1(con.read_line())
            nper = 91
            if standard == "Y":
                con.prompt(" Enter fractional damping: ")
                damp = con.read_list(1)[0]
            else:
                con.prompt(" Enter fractional damping, perlow, perhigh, nper: ")
                damp, perlow, perhigh, nper = con.read_list(4)
                nper = int(nper)
                perlow, perhigh = _f32(perlow), _f32(perhigh)
                for i in range(nper):
                    per[i] = perlow if nper == 1 else perlow * (perhigh / perlow) ** (_f32(i) / _f32(nper - 1))
    else:
        nper = 0
    damp = _f32(damp)

    p = read_params(pfile, tdflag=True)
    write_params(nout, p, True)

    while True:
        con.prompt(" amag: ")
        amag = _f32(con.read_list(1)[0])
        con.prompt(" dist: ")
        r = _f32(con.read_list(1)[0])
        run = setup_run(p, float(amag), float(r), rrup=0.0)
        rmod, f_ff = _f32(run.rmod), _f32(run.f_ff)

        f_col = ""
        ncol = npavd = None
        write_avd = "N"
        t_pgd = t_pgv = t_pga = None
        if psvcalc == "Y":
            f_suggest = trim_text(f_params[:indexp] + "fas_td_drvr_rs.col")
            con.prompt(' Enter name of column file to contain response spectra: ("Enter" = ' + f_suggest + "):")
            f_col = con.read_line()[:80]
            f_col = f_suggest if is_blank4(f_col) else trim_text(f_col)
            ncol = stack.enter_context(open(wd / f_col, "w"))
            u_ncol = units.open_unit()
            ncol.write(" Program file: FAS_TD_DRVR\n")
            ncol.write(" Parameter file: " + f_params + "\n")
            colsd = stem_head("sd:", f_col, 11, last_dot=True)
            colpsv = stem_head("psv:", f_col, 12, last_dot=True)
            colsem = stem_head("sem/psv:", f_col, 16, last_dot=True)
            colpsa = stem_head("psa:", f_col, 12, last_dot=True)
            colpsag = stem_head("psa(g):", f_col, 15, last_dot=True)
            ncol.write(f"    M      r   f_ff   rmod      per     freq {colsd} {colpsv} {colpsa} {colpsag} {colsem}\n")
            if indvidper != "Y":
                con.prompt(" Write pga, pgv, pgd to a column file? (y/n): ")
                write_avd = upper1(con.read_line())
                if write_avd == "Y":
                    f_suggest = trim_text(f_params[:indexp] + "fas_td_drvr_pga_pgv_pgd.col")
                    con.prompt(" Enter name of column file to contain pga, pgv, pgd: (cr = " + f_suggest + "):")
                    f_pavd = con.read_line()[:80]
                    f_pavd = f_suggest if is_blank4(f_pavd) else trim_text(f_pavd)
                    npavd = stack.enter_context(open(wd / f_pavd, "w"))
                    u_npavd = units.open_unit()
                    tl, th = per[0], per[nper - 1]
                    tdiv = (th / tl) ** _f32(0.25)
                    t_pga = [tl, tl * tdiv]
                    t_pgv = [np.sqrt(th * tl / tdiv), np.sqrt(th * tl * tdiv)]
                    t_pgd = [th / tdiv, th]
                    line = ""
                    for col, name in zip((4, 17, 26, 36, 45, 56, 69, 78, 86, 96, 108, 121),
                                         ("t_pgd", "pgd", "w*pgd", "w2*pgd", "t_pgv", "pgv/w", "pgv", "w*pgv",
                                          "t_pga", "pga/w2", "pga/w", "pga")):
                        line = at_col(line, col, name)
                    npavd.write(line + "\n")

        con.prompt(" Save acc & vel time series? (y/n): ")
        save_avd = upper1(con.read_line())
        nacc_save = 0
        f_avd = ""
        if save_avd == "Y":
            con.prompt(f"    Save which simulation (out of {p.nsims:4d})? ")
            nacc_save = con.read_ints(1)[0]
            con.prompt("    Enter file name for time series (cr=fas_td_drvr_avd_time_series.col): ")
            f_avd = con.read_line()[:80]
            f_avd = "fas_td_drvr_avd_time_series.col" if f_avd[:3].ljust(3) == "   " else trim_text(f_avd)

        date, time_start = date_and_time()
        grid = get_npts_for_td_calcs(p, run)
        res = fs_td(p, run, grid, per[:nper], damp, psvcalc == "Y", nacc_save, p.nsims, f_params, con, wd)
        units.close_unit(units.open_unit())  # fs_td opens and closes the file of Fourier spectra

        dt = _f32(p.dt)
        if save_avd == "Y":
            with units.series_file(units.open_unit(), wd / f_avd) as nuacc:  # never closed in Fortran
                write_avd_series(nuacc, res.acc_save, res.vel_save, res.dis_save, grid.npw2, dt)

        nsims = p.nsims
        sqn = np.sqrt(_f32(nsims))
        sc = run.scale
        wsum()
        wsum(" *********** NEW R AND M ***********")
        wsum(" r, f_ff, rmod, amag, kappa = "
             + "".join(" " + es_(10, 3, v) for v in (r, f_ff, rmod, amag, kappa_f(float(amag), p))))
        wsum("  Time Start:  " + time_start)
        if psvcalc == "Y":
            wsum("  Column file with RS: " + f_col)
        wsum("  const=  " + es_(10, 3, run.gs.const))
        durex = _f32(grid.durex)
        if p.numsource in (1, 2, 11):
            wsum("  amag, stress, fa, fb, durex= " + f_(6, 3, amag) + es_(9, 2, sc.stress) + es_(10, 3, sc.fa)
                 + es_(10, 3, sc.fb) + es_(9, 2, durex))
        else:
            wsum("  amag, fa, fb, durex= " + f_(6, 3, amag) + es_(10, 3, sc.fa) + es_(10, 3, sc.fb)
                 + es_(9, 2, durex))
        wsum("  am0, am0b_m0fa= " + " " + es_(10, 3, sc.am0) + " " + es_(10, 3, sc.am0b_m0))
        wsum("  npw2, dt, total duration = " + i_(6, grid.npw2) + f_(8, 5, dt) + f_(6, 1, _f32(grid.npw2) * dt))
        wsum("    pgd(cm)   sem/pgd  pgv(cm/s)  sem/pgv  pga(cm/s2)  sem/pga")
        wsum("".join(" " + es_(10, 2, v) for v in (
            res.pgdsim, (res.pgdsim_std / sqn) / res.pgdsim, res.pgvsim, (res.pgvsim_std / sqn) / res.pgvsim,
            res.pgasim, (res.pgasim_std / sqn) / res.pgasim)))
        wsum(" Arias intensity(cm/s)  sem/Arias")
        wsum("           " + "".join(" " + es_(10, 2, v) for v in (res.arias, (res.arias_std / sqn) / res.arias)))

        if psvcalc == "Y":
            wsum("  Fractional oscillator damping = " + f_(6, 3, damp))
            wsum("    M      r   f_ff   rmod     per     freq  psv(cm/s)    sem/psv  psa(cm/s2)   psa(g)     psd(cm)")
            for i in range(nper):
                pr = per[i]
                w = twopi / pr
                psv = res.psvsim[i]
                sem = (res.psvsim_std[i] / sqn) / psv
                wsum(" " + f_(4, 2, amag) + " " + f_(6, 2, r) + " " + f_(6, 2, f_ff) + " " + f_(6, 2, rmod) + " "
                     + f_(8, 4, pr) + " " + f_(8, 3, _f32(1.0) / pr) + " " + es_(10, 3, psv) + " " + es_(10, 3, sem)
                     + " " + es_(10, 3, w * psv) + " " + es_(10, 3, w * psv / _f32(981.0)) + " " + es_(10, 3, psv / w))
                ncol.write(" " + f_(4, 2, amag) + " " + f_(6, 2, r) + " " + f_(6, 2, f_ff) + " " + f_(6, 2, rmod)
                           + " " + f_(7, 3, pr) + " " + f_(8, 3, _f32(1.0) / pr) + "  " + es_(10, 3, psv / w)
                           + "   " + es_(10, 3, psv) + "   " + es_(10, 3, w * psv) + "      "
                           + es_(10, 3, w * psv / _f32(981.0)) + "       " + es_(10, 3, sem) + "\n")
            ncol.close()
            units.close_unit(u_ncol)
            if write_avd == "Y":
                pgd, pgv, pga = res.pgdsim, res.pgvsim, res.pgasim
                for i in range(2):
                    parts = ((t_pgd[i], pgd, pgd * (twopi / t_pgd[i]), pgd * (twopi / t_pgd[i]) ** 2),
                             (t_pgv[i], pgv / (twopi / t_pgv[i]), pgv, pgv * (twopi / t_pgv[i])),
                             (t_pga[i], pga / (twopi / t_pga[i]) ** 2, pga / (twopi / t_pga[i]), pga))
                    npavd.write("".join(" " + f_(7, 3, t) + " " + es_(10, 3, a) + " " + es_(10, 3, b) + " "
                                        + es_(10, 3, c) for t, a, b, c in parts) + "\n")
                npavd.close()
                units.close_unit(u_npavd)

        wsum()
        date, time_stop = date_and_time()
        wsum()
        wsum(" Time Stop: " + time_stop[0:2] + ":" + time_stop[2:4] + ":" + time_stop[4:10])
        wsum(" Elapsed time (sec):  " + es_(10, 3, time_diff(time_start, time_stop)))

        con.prompt(' Compute results for another r and M (y/n;"Enter"=quit)? ')
        buf = con.read_line() if not con.at_eof() else ""
        if is_blank4(buf) or buf[:1] in ("n", "N"):
            break
    nout.close()
    units.close_unit(u_nout)


def main(argv):
    src = open(argv[1]).read().splitlines() if len(argv) > 1 else sys.stdin.read().splitlines()
    run_driver(src)


if __name__ == "__main__":
    main(sys.argv)
