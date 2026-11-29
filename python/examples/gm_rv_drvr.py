"""Python equivalent of gm_rv_drvr.for: PGD, PGV, PGA and response spectra by random-vibration theory.

Reads the same answers the Fortran program reads from standard input (one line per prompt, the same
order), so a control file made for gm_rv_drvr works here:

    python gm_rv_drvr.py < control.txt         # or: python gm_rv_drvr.py control.txt

The prompts, in order (a prompt marked [..] is asked only under that condition):
    message line
    params file name                           (blank line quits)
    summary file name                          (blank = <params stem>.gmrv.sum)
    compute response spectra? (y/n)
    [y] individual periods? (y/n)
    [y, individual] damping, nper              then nper periods (list-directed, may span lines)
    [y, not individual] standard 91 periods? (y/n)
        [y] damping
        [n] damping, perlow, perhigh, nper     (log-spaced periods)
    amag                                       list-directed
    dist                                       list-directed
    [y] column file name for response spectra  (blank = suggested name)
    [y, not individual] write pga, pgv, pgd column file? (y/n), then its name
    compute another r and M? (blank or n quits; anything else goes back to amag)

Output files, as in Fortran: the summary file (banner, echo of the params file, tables and headings, line
for line as Fortran writes them apart from the date, time and elapsed-time lines), the response spectra
column file (.rv.col) and the optional pga/pgv/pgd column file. File names are relative to the working
folder. Calls rmod_calc, get_fup, gm_rv with rrup = 0, as the Fortran driver does. One RvCommon carries the
values that Fortran leaves in COMMON from one gm_rv call to the next.
"""

import math
import sys
from contextlib import ExitStack
import time
from datetime import datetime
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.constants import TWOPI  # noqa: E402
from smsim.f32math import ifix  # noqa: E402
from smsim.driver_io import STANDARD_PERIODS, is_blank4  # noqa: E402
from smsim.fortran_io import Console, D, f_, f32, ffmt, i_, ld_line  # noqa: E402
from smsim.params import read_params  # noqa: E402
from smsim.paramsio import banner, write_params  # noqa: E402
from smsim.rv import RvCommon, get_fup, gm_rv, gm_rv_many  # noqa: E402
from smsim.site import kappa_f  # noqa: E402
from smsim.spectrum import setup_run  # noqa: E402
from smsim.util import trim_text  # noqa: E402

NL = chr(10)

# ---- column-file name suggestions (gm_rv_drvr, 'xxxx' and 'r00000' filled by formats) ---------
def suggested_name(f_params, indexp, amag, rmod, tag, with_1000_branch):
    s = list(f_params[:indexp - 1] + f".mxxxxr00000_{tag}.rv.col")

    def put(a, b, text):  # 1-based inclusive positions a..b
        s[a - 1:b] = list(text)

    put(indexp + 2, indexp + 5, f_(4, 2, amag))
    if rmod < 10.0:
        put(indexp + 9, indexp + 11, f_(3, 1, rmod))
    elif rmod < 100.0:
        put(indexp + 8, indexp + 11, f_(4, 1, rmod))
    elif rmod < 1000.0 and with_1000_branch:
        put(indexp + 7, indexp + 11, f_(5, 1, rmod))
    elif rmod < 10000.0:
        put(indexp + 8, indexp + 11, i_(4, ifix(rmod)))
    else:
        put(indexp + 7, indexp + 11, i_(5, ifix(rmod)))
    return trim_text("".join(s))


def f32list(v):
    return [f32(x) for x in v]


# Formats of gm_rv_drvr.for, copied from the source (blanks do not matter).
FMT_COL_HEAD = """( 2x,a, 6x,a, 5x,a, 6x,a, 7x,a, 4x,a, 4x,a, 1x,a, 2x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a,
                    2x,a, 4x,a, 6x,a, 7x,a )"""
FMT_PAVD_HEAD = "(t4,a, t17,a, t26,a, t36,a, t45,a, t56,a, t69,a, t78,a, t86,a, t96,a, t108,a, t121,a)"
FMT_NUMS12 = "(2x,a, f6.3, 1p, 1x,e9.2, 2(1x,e10.3), 3(1x,e9.2))"
FMT_NUMS_OTHER = "(2x,a, f6.3, 1p, 2(1x,e10.3), 3(1x,e9.2))"
FMT_PG_HEAD = "( {n}x,a, 2x,a, 4x,a, 6x,a, 6x,a, 1x,a, 8x,a, 8x,a, 8x,a, 8x,a )"
FMT_PG_ROW = "( 30x,es10.2, 2x,f7.2, 1x,f6.4, 1x,f7.2, 1x,f7.2, 1x,f6.2, 4(1x,es12.5) )"
FMT_PER_HEAD = """( 2x,a, 4x,a, 5x,a, 2x,a, 1x,a, 1x,a, 4x,a, 5x,a, 5x,a, 1x,a, 1x,a, 5x,a, 1x,a, 1x,a, 1x,a, 1x,a,
   1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 2x,a, 1x,a, 1x,a, 1x,a, 4x,a, 1x,a, 1x,a, 1x,a,
   2x,a, 1x,a, 8x,a, 8x,a, 8x,a, 8x,a, 7x,a, 2x,a, 4x,a, 6x,a, 7x,a, 4x,a, 1x,a, 1x,a )"""
FMT_PER_ROW = """( t2,f7.3, 1x,f7.3, 1x,es10.3, 1x,es10.3, 1x,es10.3, 1x,f7.2, 1x,f6.4, 1x,f6.1, 1x,f6.1, 1x,f6.2,
   2x,f5.2, 1x,es10.3, 3x,es10.3, 4x,f6.1, 2x,f6.1, 9x,f6.1, 2x,f6.1, 4x,f6.1, 9x,f6.1, 9x,f6.2, 20x,f6.2,
   6x,f6.2, 15x,f6.2, 3x,es10.3, 14x,es10.3, 1x,es10.3, 9x,es10.3, 1x,es10.3, 12x,es10.3, 1x,es10.3, 7x,es10.3,
   3x,es10.3, 14x,es10.3, 1x,es10.3, 9x,es10.3, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es10.3,
   4(1x,es10.3), 1x,es12.5, 7x,es10.3, 7x,es10.3 )"""
FMT_COL_ROW = """( 1x,f5.3, 1x,f8.4, 1x,f8.3, 1x,f6.3, 1x,f7.2, 1x,f7.2, 1x,f7.2, 8x,i2, 1x,f7.2, 3x,es10.3, 3x,es10.3,
   3x,es10.3, 7x,es10.3, 1x,f9.4, 4(1x,es10.3) )"""
PER_HEAD = ["per(s)", "freq", "sd(cm)", "psv(cm/s)", "psa(cm/s2)", "domfreq", "eps", "nx", "nz", "pk_rms", "zupusd",
            "deltay", "deltay_prime", "anz_prime", "ane_psv", "ane_dur4n_trms", "anz_psv", "anz_prime",
            "anz_dur4n_trms", "pk_rms_cl_eq68", "pk_rms_cl_eq68_dur4n_trms", "pk_rms_dk_2", "pk_rms_dk_dur4n_trms",
            "pk_cl_eq68/w", "pk_cl_eq68_dur4n_trms/w", "pk_dk_2/w", "pk_dk_dur4n_trms/w", "pk_cl_eq68",
            "pk_cl_eq68_dur4n_trms", "pk_dk_2", "pk_dk_dur4n_trms", "pk_cl_eq68*w", "pk_cl_eq68_dur4n_trms*w",
            "pk_dk_2*w", "pk_dk_dur4n_trms*w", "amom0", "amom1", "amom2", "amom4", "avib", "dursource",
            "durpath", "durex", "trms", "per/durex", "sqrt(durex/trms)", "sqrt(trms/durex)"]


def run_driver(lines, workdir=".", echo=True):
    """Run the program on the answers in lines. A Fortran STOP keeps the files with the lines written so far, so the files
    are closed (and flushed) whatever stops the run."""
    with ExitStack() as stack:
        _run_driver(lines, workdir, echo, stack)


def _run_driver(lines, workdir, echo, stack):
    con = Console(lines, echo)
    wd = Path(workdir)
    per = list(STANDARD_PERIODS) + [0.001] * 309
    common = RvCommon()

    con.prompt(" Enter a message, if desired: ")
    message = con.read_line()

    while True:
        con.prompt(" ****** NOTE ******")
        con.prompt(" This program uses the Vanmarcke/Der Kiureghian")
        con.prompt(" rms-to-peak factor.")
        con.prompt(' Enter name of file with parameters (press "Enter" to quit): ')
        f_params = con.read_line()
        if is_blank4(f_params):
            return
        f_params = trim_text(f_params)
        if (wd / f_params).exists() or Path(f_params).exists():
            break
        con.prompt(" ******* FILE DOES NOT EXIST ******* ")
    pfile = Path(f_params) if Path(f_params).exists() else wd / f_params
    indexp = f_params.rfind(".") + 1 or 1  # position (1-based) of the last '.', 1 if none

    f_suggest = trim_text(f_params[:indexp] + "gmrv.sum")
    con.prompt(' Enter name of summary file ("Enter" = ' + f_suggest + "):")
    f_sum = con.read_line()
    f_sum = f_suggest if is_blank4(f_sum) else trim_text(f_sum)
    nu_sum = stack.enter_context(open(wd / f_sum, "w"))

    def wsum(text=""):
        nu_sum.write(text + NL)

    banner(nu_sum)
    wsum(message.ljust(80)[:80])
    wsum(" output file: " + f_sum)
    wsum(" *** Results computed using GM_RV_DRVR ***")
    now = datetime.now()
    wsum()
    wsum(" Date: " + now.strftime("%Y/%m/%d"))
    wsum(" Time Start: " + now.strftime("%H:%M:%S.") + f"{now.microsecond // 1000:03d}")
    wsum()
    wsum(" file with parameters: " + f_params.ljust(20)[:20])

    con.prompt(" Compute response spectra? (y/n): ")
    psvcalc = trim_text(con.read_line()).upper()
    indvidper = ""
    damp = 0.0
    if psvcalc[:1] == "Y":
        con.prompt(" Enter individual periods? (y/n): ")
        indvidper = trim_text(con.read_line()).upper()
        if indvidper[:1] == "Y":
            con.prompt(" Enter fractional damping, nperiods: ")
            damp, nper = con.read_list(2)
            damp, nper = f32(damp), int(nper)
            con.prompt("    Enter oscillator periods (space or comma separated, single or multiple lines): ")
            per[:nper] = f32list(con.read_list(nper))
        else:
            con.prompt(" Use standard set of 91 periods? (y/n): ")
            standard = trim_text(con.read_line()).upper()
            nper = 91
            if standard[:1] == "Y":
                con.prompt(" Enter fractional damping: ")
                damp = f32(con.read_list(1)[0])
            else:
                con.prompt(" Enter fractional damping, perlow, perhigh, nper: ")
                damp, perlow, perhigh, nper = con.read_list(4)
                damp, perlow, perhigh, nper = f32(damp), f32(perlow), f32(perhigh), int(nper)
                for i in range(nper):
                    # perlow * (perhigh/perlow)**(float(i-1)/float(nper-1)), all REAL
                    per[i] = perlow if nper == 1 else f32(perlow * float(np.float32(
                        np.float32(perhigh / perlow) ** np.float32(np.float32(i) / np.float32(nper - 1)))))
    else:
        nper = 0

    p = read_params(pfile, tdflag=False)
    write_params(nu_sum, p, False)
    fup = get_fup(p.fm, p.akappa, p.amp_cutoff, nu_sum)

    while True:
        con.prompt(" amag: ")
        amag = f32(con.read_list(1)[0])
        con.prompt(" dist: ")
        r = f32(con.read_list(1)[0])
        run1 = setup_run(p, amag, r, rrup=0.0, iaorins=1, idva=0)  # rrup stays 0 in gm_rv_drvr
        rmod, f_ff = f32(run1.rmod), f32(run1.f_ff)

        ncol = npavd = None
        f_col = ""
        write_pavd = ""
        if psvcalc[:1] == "Y":
            f_suggest = suggested_name(f_params, indexp, amag, rmod, "rs", True)
            con.prompt(" Enter name of column file to contain response spectra"
                       ' ("Enter" = ' + f_suggest + "):")
            f_col = con.read_line()
            f_col = f_suggest if is_blank4(f_col) else trim_text(f_col)
            ncol = stack.enter_context(open(wd / f_col, "w"))
            ncol.write(" Parameter file: " + f_params + NL)
            dot = f_col.find(".") + 1
            stem = f_col[:max(min(8, dot - 1), 0)]
            colsd = (" sd:" + stem + "________")[:12].ljust(12)
            colpsv = ("psv:" + stem + "________")[:12].ljust(12)
            colpsa = ("psa:" + stem + "________")[:12].ljust(12)
            shape = ("psa/pga:" + stem + "________")[:16].ljust(16)
            ncol.write(ffmt(FMT_COL_HEAD, "damp", "per", "freq", "M", "R", "F_FF", "Rmod", "numsource", "stress",
                            colsd, colpsv, colpsa, shape, "domfrqpsv", "dursource", "durpath", "durex", "trms")
                       + NL)
            if indvidper[:1] != "Y":
                con.prompt(" Write pga, pgv, pgd to a column file? (y/n): ")
                write_pavd = trim_text(con.read_line()).upper()
                if write_pavd[:1] == "Y":
                    f_suggest = suggested_name(f_params, indexp, amag, rmod, "pavd", False)
                    con.prompt(" Enter name of column file for to contain pga, pgv, pgd"
                               ' ("Enter" = ' + f_suggest + "):")
                    f_pavd = con.read_line()
                    f_pavd = f_suggest if is_blank4(f_pavd) else trim_text(f_pavd)
                    npavd = stack.enter_context(open(wd / f_pavd, "w"))
                    tl, th = f32(per[0]), f32(per[nper - 1])
                    tdiv = f32(f32(th / tl) ** 0.25)
                    t_pga = f32list([tl, tl * tdiv])
                    t_pgv = f32list([math.sqrt(th * tl / tdiv), math.sqrt(th * tl * tdiv)])
                    t_pgd = f32list([th / tdiv, th])
                    print(" tl, th, tdiv, t_pgd(1,2)=" + ld_line(tl, th, tdiv, t_pgd[0], t_pgd[1]))
                    npavd.write(ffmt(FMT_PAVD_HEAD, "t_pgd", "pgd", "w*pgd", "w2*pgd", "t_pgv", "pgv/w", "pgv",
                                     "w*pgv", "t_pga", "pga/w2", "pga/w", "pga") + NL)

        t_start = time.time()
        results = {}
        for name, idva in (("pgd", 0), ("pgv", 1), ("pga", 2)):
            print(f"  Computing peak {'displacement' if idva == 0 else 'velocity' if idva == 1 else 'acceleration'}")
            results[name] = gm_rv(setup_run(p, amag, r, rrup=0.0, iaorins=1, idva=idva), fup, common=common)
        arias = results["pga"].arias_rv
        pgasim, pgvsim, pgdsim = (results[k].gmsim for k in ("pga", "pgv", "pgd"))
        # COMMON values after the last gm_rv call (PGA): the source scaling is that of the last setup_run
        run_last = setup_run(p, amag, r, rrup=0.0, iaorins=1, idva=2)
        sc = run_last.scale
        rr = results["pga"]

        wsum()
        wsum(" *********** NEW R AND M ********** ")
        wsum(ffmt("(a, 1p, 5(1x,e10.3))", " r, f_ff, rmod, amag, kappa = ", r, f_ff, rmod, amag, kappa_f(amag, p)))
        if psvcalc[:1] == "Y":
            wsum(ffmt("(2x,2a)", "File with response spectra: ", f_col[:30].ljust(30)))
        else:
            wsum(ffmt("(2x,a)", "No response spectra computed"))
        wsum(ffmt("(2x,a,1x,1pe10.3)", " const= ", run_last.gs.const))
        if p.numsource in (1, 2):
            wsum(ffmt(FMT_NUMS12, " amag, stress, fa, fb, dursource, durpath, durex= ", amag, sc.stress, sc.fa,
                      sc.fb, rr.dursource_calc, rr.durpath_calc, rr.durex))
        else:
            wsum(ffmt(FMT_NUMS_OTHER, " amag, fa, fb, dursource, durpath, durex= ", amag, sc.fa, sc.fb,
                      rr.dursource_calc, rr.durpath_calc, rr.durex))
        wsum(ffmt("(2x,a,1p,2(1x,e10.3))", " am0, am0b_m0fa= ", sc.am0, sc.am0b_m0))
        for tag, key, val, n in (("pga(cm/s2)", "pga", pgasim, 30), ("pgv(cm/s)", "pgv", pgvsim, 31),
                                 ("pgd(cm)", "pgd", pgdsim, 33)):
            q = results[key]
            wsum(ffmt(FMT_PG_HEAD.format(n=n), tag, "domfreq", "eps", "nx", "nz", "pk_rms", "amom0", "amom1",
                      "amom2", "amom4"))
            wsum(ffmt(FMT_PG_ROW, val, q.freq20, q.eps_rv, q.ane, q.anz, q.pk_rms_dk80_eq2, q.amom0, q.amom1,
                      q.amom2, q.amom4))
        wsum(ffmt("(t19,a)", "Arias intensity (cm/s)"))
        wsum(ffmt("(1p, t32, e9.2)", arias))

        if psvcalc[:1] == "Y":
            wsum(ffmt("(2x,a,f6.3)", " Fractional oscillator damping = ", damp))
            wsum(ffmt(FMT_PER_HEAD, *PER_HEAD))
            runosc = setup_run(p, amag, r, rrup=0.0, iaorins=2, idva=0, damp=damp)
            stress_out = sc.stress if p.numsource in (1, 2, 11) else 0.0
            twopi = f32(TWOPI)
            osc = gm_rv_many(runosc, fup, [f32(per[i]) for i in range(nper)], common=common)  # one call for all periods
            for i in range(nper):
                print(f"+ Computing response spectra number {i + 1:3d} out of {nper:3d} periods.")
                perosc = f32(per[i])
                q = osc[i]
                psv = f32(q.gmsim)
                w = f32(twopi / perosc)  # real*8 w, assigned a REAL quotient
                pk_cl, pk_dk = f32(q.pk_cl_eq68), f32(q.pk_dk_2)
                d4cl, d4dk = f32(q.pk_cl_eq68_dur4n_trms), f32(q.pk_dk_2_dur4n_trms)
                wsum(ffmt(
                    FMT_PER_ROW,
                    perosc, 1.0 / perosc,
                    D(psv / w), psv, D(w * psv),
                    q.freq20,
                    q.eps_rv, q.ane, q.anz, q.pk_rms_dk80_eq2, q.zup_used,
                    q.deltay, q.deltay_prime,
                    q.anz_prime,
                    q.ane, q.ane_dur4n_trms,
                    q.anz, q.anz_prime, q.anz_dur4n_trms,
                    q.pk_rms_cl_eq68, q.pk_rms_cl_eq68_dur4n_trms,
                    q.pk_rms_dk_2, q.pk_rms_dk_2_dur4n_trms,
                    D(pk_cl / w), D(d4cl / w),
                    D(pk_dk / w), D(d4dk / w),
                    pk_cl, q.pk_cl_eq68_dur4n_trms,
                    pk_dk, q.pk_dk_2_dur4n_trms,
                    D(pk_cl * w), D(d4cl * w),
                    D(pk_dk * w), D(d4dk * w),
                    q.amom0, q.amom1, q.amom2, q.amom4,
                    q.avib,
                    q.dursource_calc, q.durpath_calc, q.durex, q.trms,
                    perosc / q.durex,
                    math.sqrt(q.durex / q.trms), math.sqrt(q.trms / q.durex)))
                wcol = f32(twopi / perosc)
                ncol.write(ffmt(
                    FMT_COL_ROW,
                    damp, perosc, 1.0 / perosc,
                    amag, r, f_ff, rmod,
                    p.numsource, stress_out,
                    psv / wcol, psv, wcol * psv,
                    wcol * psv / pgasim,
                    q.freq20,
                    q.dursource_calc, q.durpath_calc, q.durex, q.trms) + NL)
            ncol.close()
            if write_pavd[:1] == "Y":
                for i in range(2):
                    wp = lambda t: f32(twopi / t)  # noqa: E731
                    npavd.write(ffmt(
                        "(3(1x,f7.3,3(1x,es10.3)))",
                        t_pgd[i], pgdsim, pgdsim * wp(t_pgd[i]), pgdsim * wp(t_pgd[i]) ** 2,
                        t_pgv[i], pgvsim / wp(t_pgv[i]), pgvsim, pgvsim * wp(t_pgv[i]),
                        t_pga[i], pgasim / wp(t_pga[i]) ** 2, pgasim / wp(t_pga[i]), pgasim) + NL)
                npavd.close()

        wsum()
        wsum(ffmt("(a,1x,1pe10.3)", " Elapsed time (sec): ", time.time() - t_start))
        con.prompt(' Compute results for another r and M? (y/n;"Enter"=quit): ')
        buf = con.read_line() if con.pos < len(con.lines) else ""
        if is_blank4(buf) or buf[:1] in ("n", "N"):
            break
    nu_sum.close()


def main(argv):
    src = open(argv[1]).read().splitlines() if len(argv) > 1 else sys.stdin.read().splitlines()
    run_driver(src)


if __name__ == "__main__":
    main(sys.argv)
