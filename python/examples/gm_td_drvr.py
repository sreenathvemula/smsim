"""Python equivalent of gm_td_drvr.for: PGA, PGV, PGD, Arias intensity, durations and response spectra from
time-domain stochastic simulations (arithmetic and geometric means over the simulations of the params file).

Reads the same answers the Fortran program reads from standard input, one line per prompt and in the same
order, so a control file made for gm_td_drvr works here:

    python gm_td_drvr.py < control.txt         # or: python gm_td_drvr.py control.txt

The prompts, in order (a prompt marked [..] is asked only under that condition):
    message line
    params file name                           (blank line quits; re-asked until the file exists)
    summary file name                          (blank = <params stem>.gmtd.sum)
    compute response spectra? (y/n)
    [y] individual periods? (y/n)
        [y] damping, nper, then nper periods   (list-directed, one period per read)
        [n] standard 91 periods? (y/n)
            [y] damping
            [n] damping, perlow, perhigh, nper (log-spaced)
    amag                                       list-directed
    dist                                       list-directed
    [y] column file name for the response spectra   (blank = suggested name, uses rmod)
        [not individual periods] write pga, pgv, pgd to a column file? (y/n)
            [y] its name                       (blank = suggested name, uses r)
    save acc and vel time series? (y/n)
        [y] which simulation, then the file name (blank = suggested name, uses rmod)
    compute another r and M? (blank or n quits; anything else returns to amag)

Output files as in Fortran: the summary file (banner, write_params echo, one block per M and R), the response
spectra column file, the pga/pgv/pgd column file, the time series file (T A V D) and SD_sims.out (written by
gm_td when response spectra are computed; see timedomain.write_sd_sims for its column quirk). File names are
relative to the working folder. rrup is not set by the Fortran driver (0), as in a_ts_drvr. The random
generator is started again from the seed of the params file for every M and R, because gm_td does so.
"""

import sys
from contextlib import ExitStack
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.constants import PI, TWOPI  # noqa: E402
from smsim.driver_io import write_avd_series, date_lines, index_last_dot, is_blank4, mag_dist_name, STANDARD_PERIODS, stem_head, upper1
from smsim.fortran_io import at_col, Console, es_, f_, i_
from smsim.paramsio import banner
from smsim.util import date_and_time, time_diff, trim_text
from smsim.timedomain import gm_td  # noqa: E402
from smsim.params import read_params  # noqa: E402
from smsim.paramsio import write_params  # noqa: E402
from smsim.rng import Rng, iseed_from_seed  # noqa: E402
from smsim.site import kappa_f  # noqa: E402
from smsim.spectrum import setup_run  # noqa: E402
from smsim.unitfiles import FortranUnits  # noqa: E402
from smsim.window import get_npts_for_td_calcs  # noqa: E402

_f32 = np.float32
R_SLOTS = [(10.0, 9, 11, 3, 1), (100.0, 8, 11, 4, 1), (None, 7, 11, 5, 1)]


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
        con.prompt(' Enter name of file with parameters (press "Enter" to quit): ')
        f_params = trim_text(con.read_line()[:200])
        if f_params == "":
            return
        if (wd / f_params).exists() or Path(f_params).exists():
            break
        con.prompt(" ******* FILE DOES NOT EXIST ******* ")
    pfile = wd / f_params if (wd / f_params).exists() else Path(f_params)
    indexp = index_last_dot(f_params, 1)

    f_suggest = trim_text(f_params[:indexp] + "gmtd.sum")
    con.prompt(' Enter name of summary file ("Enter" = ' + f_suggest + "):")
    f_out = con.read_line()[:200]
    f_out = f_suggest if is_blank4(f_out) else trim_text(f_out)
    nout = stack.enter_context(open(wd / f_out, "w"))
    u_nout = units.open_unit()

    def wsum(text=""):
        nout.write(text + "\n")

    banner(nout)
    wsum(message)
    wsum(" summary file: " + f_out[:20].ljust(20))
    wsum(" *** Results computed using gm_td_drvr ***")
    date, time_start = date_and_time()
    wsum()
    for ln in date_lines(date, time_start):
        wsum(ln)
    wsum()
    wsum(" file with parameters: " + f_params)

    con.prompt(" Compute response spectra? (y/n): ")
    psvcalc = upper1(trim_text(con.read_line()))
    indvidper = " "
    damp = 0.0
    if psvcalc == "Y":
        con.prompt(" Enter individual periods? (y/n): ")
        indvidper = upper1(trim_text(con.read_line()))
        if indvidper == "Y":
            con.prompt(" Enter fractional damping, nperiods: ")
            damp, nper = con.read_list(2)
            nper = int(nper)
            for i in range(nper):
                con.prompt("    Enter oscillator period: ")
                per[i] = con.read_list(1)[0]
        else:
            con.prompt(" Use standard set of 91 periods? (y/n): ")
            standard = upper1(trim_text(con.read_line()))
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
        write_pavd = " "
        t_pgd = t_pgv = t_pga = None
        if psvcalc == "Y":
            f_suggest = mag_dist_name(f_params, indexp, ".mxxxxr00000_rs.td.col", amag, float(rmod), R_SLOTS)
            con.prompt(' Enter name of column file to contain response spectra ("Enter" = ' + f_suggest + "):")
            f_col = con.read_line()[:200]
            f_col = f_suggest if is_blank4(f_col) else trim_text(f_col)
            ncol = stack.enter_context(open(wd / f_col, "w"))
            u_ncol = units.open_unit()
            ncol.write(" Parameter file: " + f_params + "\n")
            heads = (stem_head(" sd:", f_col, 12), stem_head("psv:", f_col, 12), stem_head("psa:", f_col, 12),
                     stem_head("sem/psv:", f_col, 16), stem_head(" sdgm:", f_col, 14),
                     stem_head("psvgm:", f_col, 14), stem_head("psagm:", f_col, 14),
                     stem_head("sem_psvgm:", f_col, 18))
            colsd, colpsv, colpsa, colsem, colsdgm, colpsvgm, colpsagm, colsemgm = heads
            ncol.write("  damp      per     freq      M       R    F_FF    Rmod numsource  stress "
                       f"{colsd} {colpsv} {colpsa} {colsem} {colsdgm} {colpsvgm} {colpsagm} {colsemgm}\n")
            if indvidper != "Y":
                con.prompt(" Write pga, pgv, pgd to a column file? (y/n): ")
                write_pavd = upper1(trim_text(con.read_line()))
                if write_pavd == "Y":
                    f_suggest = mag_dist_name(f_params, indexp, ".mxxxxr00000_pavd.td.col", amag, float(r), R_SLOTS)
                    con.prompt(' Enter name of column file for to contain pga, pgv, pgd ("Enter" = '
                               + f_suggest + "):")
                    f_pavd = con.read_line()[:200]
                    f_pavd = f_suggest if is_blank4(f_pavd) else trim_text(f_pavd)
                    npavd = stack.enter_context(open(wd / f_pavd, "w"))
                    u_npavd = units.open_unit()
                    tl, th = per[0], per[nper - 1]
                    tdiv = (th / tl) ** _f32(0.25)
                    t_pga = [tl, tl * tdiv]
                    t_pgv = [np.sqrt(th * tl / tdiv), np.sqrt(th * tl * tdiv)]
                    t_pgd = [th / tdiv, th]
                    line = ""
                    for col, name in zip((4, 15, 24, 34, 45, 54, 67, 76, 86, 94, 106, 119),
                                         ("t_pgd", "pgdgm", "w*pgdgm", "w2*pgdgm", "t_pgv", "pgvgm/w", "pgvgm",
                                          "w*pgvgm", "t_pga", "pgagm/w2", "pgagm/w", "pgagm")):
                        line = at_col(line, col, name)
                    npavd.write(line + "\n")

        con.prompt(" Save acc & vel time series? (y/n): ")
        save_avd = upper1(trim_text(con.read_line()))
        nacc_save = 0
        f_avd = ""
        if save_avd == "Y":
            con.prompt(f"    Save which simulation (out of {p.nsims:4d})? ")
            nacc_save = con.read_ints(1)[0]
            f_suggest = mag_dist_name(f_params, indexp, ".mxxxxr00000_avd.td.col", amag, float(rmod), R_SLOTS)
            con.prompt('    Enter file name for time series ("Enter" = ' + f_suggest + "):")
            f_avd = con.read_line()[:200]
            f_avd = f_suggest if f_avd[:3].ljust(3) == "   " else trim_text(f_avd)

        date, time_start = date_and_time()
        grid = get_npts_for_td_calcs(p, run)
        rng = Rng(iseed_from_seed(p.seed))  # gm_td sets iseed itself
        res = gm_td(p, run, grid, rng, per[:nper], damp, psvcalc == "Y", nacc_save,
                    sd_sims=wd / "SD_sims.out" if psvcalc == "Y" else None)
        if psvcalc == "Y":
            units.close_unit(units.open_unit())  # gm_td opens and closes SD_sims.out

        if save_avd == "Y":
            dt = _f32(p.dt)
            with units.series_file(units.open_unit(), wd / f_avd) as nuacc:  # never closed in Fortran
                write_avd_series(nuacc, res.acc_save, res.vel_save, res.dis_save, grid.npw2, dt)

        nsims = p.nsims
        sqn = np.sqrt(_f32(nsims))
        sc = run.scale
        am0 = sc.am0
        wsum()
        wsum(" *********** NEW R AND M ***********")
        # format (a, 1p, 3(1x,e10.3)) holds three values, so the other two go on a second record
        wsum(" r, f_ff, rmod, amag, kappa = " + "".join(" " + es_(10, 3, v) for v in (r, f_ff, rmod)))
        wsum("".join(" " + es_(10, 3, v) for v in (amag, kappa_f(float(amag), p))))
        if psvcalc == "Y":
            wsum("  File with response spectra: " + f_col[:30].ljust(30))
        else:
            wsum("  No response spectra computed")
        wsum("  const=  " + es_(10, 3, run.gs.const))
        durs, durp, durex = _f32(grid.dursource), _f32(grid.durpath), _f32(grid.durex)
        if p.numsource in (1, 2):
            wsum("  amag, stress, fa, fb, dursource, durpath, durex= " + f_(6, 3, amag) + " " + es_(9, 2, sc.stress)
                 + " " + es_(10, 3, sc.fa) + " " + es_(10, 3, sc.fb) + " " + es_(9, 2, durs) + " "
                 + es_(9, 2, durp) + " " + es_(9, 2, durex))
        else:
            wsum("  amag, fa, fb, dursource, durpath, durex= " + f_(6, 3, amag) + " " + es_(10, 3, sc.fa) + " "
                 + es_(10, 3, sc.fb) + " " + es_(9, 2, durs) + " " + es_(9, 2, durp) + " " + es_(9, 2, durex))
        wsum("  am0, am0b_m0fa= " + " " + es_(10, 3, am0) + " " + es_(10, 3, sc.am0b_m0))
        dt = _f32(p.dt)
        wsum("  npw2, ntaper, dt, te, total duration = " + i_(6, grid.npw2) + " " + i_(6, grid.ntaper) + " "
             + f_(8, 5, dt) + " " + f_(6, 1, grid.te) + " " + f_(6, 1, _f32(grid.npw2) * dt))

        wsum("  pgdam(cm)  sem/pgdam  pgvam(cm/s)  sem/pgvam  pgaam(cm/s2)  sem/pgaam")
        wsum(" " + es_(10, 3, res.pgdsim) + " " + es_(10, 3, (res.pgdsim_std / sqn) / res.pgdsim) + "  "
             + es_(10, 3, res.pgvsim) + " " + es_(10, 3, (res.pgvsim_std / sqn) / res.pgvsim) + "   "
             + es_(10, 3, res.pgasim) + " " + es_(10, 3, (res.pgasim_std / sqn) / res.pgasim))
        wsum("  pgdgm(cm)  sem_pgdgm  pgvgm(cm/s)  sem_pgvgm  pgagm(cm/s2)  sem_pgagm")
        inv = _f32(1.0) / sqn
        wsum(" " + es_(10, 3, res.pgdsimgm) + " " + es_(10, 3, _f32(res.pgdsimgm_fctr) ** inv) + "  "
             + es_(10, 3, res.pgvsimgm) + " " + es_(10, 3, _f32(res.pgvsimgm_fctr) ** inv) + "   "
             + es_(10, 3, res.pgasimgm) + " " + es_(10, 3, _f32(res.pgasimgm_fctr) ** inv))
        wsum(" Arias intensity(cm/s)  sem/Arias")
        wsum("          " + es_(10, 3, res.arias) + "          " + es_(10, 3, (res.arias_std / sqn) / res.arias))
        wsum(" Arias intensitygm(cm/s) sem_Ariasgm")
        wsum("              " + es_(10, 3, res.ariasgm) + "  " + es_(10, 3, _f32(res.ariasgm_fctr) ** inv))

        if psvcalc == "Y":
            wsum("  Fractional oscillator damping = " + f_(6, 3, damp))
            wsum("    per(s)      freq   psv(cm/s)    sem/psv   psa(cm/s2) psd(cm)  psvgm(cm/s)  psvgm_sem  "
                 "psagm(cm/s2) psdgm(cm)")
            stress_out = sc.stress if p.numsource in (1, 2, 11) else _f32(0.0)
            for i in range(nper):
                pr = per[i]
                w = twopi / pr
                psv, psvgm = res.psvsim[i], res.psvsimgm[i]
                sem = (res.psvsim_std[i] / sqn) / psv
                semgm = _f32(res.psvsimgm_fctr[i]) ** inv
                wsum(" " + f_(9, 4, pr) + " " + f_(9, 4, _f32(1.0) / pr) + " " + es_(10, 3, psv) + " " + es_(10, 3, sem)
                     + " " + es_(10, 3, w * psv) + " " + es_(10, 3, psv / w) + "  " + es_(10, 3, psvgm) + " "
                     + es_(10, 3, semgm) + "  " + es_(10, 3, w * psvgm) + " " + es_(10, 3, psvgm / w))
                ncol.write(" " + f_(5, 3, damp) + " " + f_(8, 4, pr) + " " + f_(8, 3, _f32(1.0) / pr) + " "
                           + f_(6, 3, amag) + " " + f_(7, 2, r) + " " + f_(7, 2, f_ff) + " " + f_(7, 2, rmod)
                           + "        " + i_(2, p.numsource) + " " + f_(7, 2, stress_out)
                           + "   " + es_(10, 3, psv / w) + "   " + es_(10, 3, psv) + "   " + es_(10, 3, w * psv)
                           + "       " + es_(10, 3, sem)
                           + "     " + es_(10, 3, psvgm / w) + "     " + es_(10, 3, psvgm)
                           + "     " + es_(10, 3, w * psvgm) + "         " + es_(10, 3, semgm) + "\n")
            ncol.close()
            units.close_unit(u_ncol)
            if write_pavd == "Y":
                pgd, pgv, pga = res.pgdsimgm, res.pgvsimgm, res.pgasimgm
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
        wsum(" Elapsed time (sec):  " + es_(10, 3, time_diff(time_start, time_stop)))

        con.prompt(' Compute results for another r and M? (y/n;"Enter"=quit): ')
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
