"""Python equivalent of tmrsk_loop_td_drvr.for: PGA, PGV and response spectra from time-domain simulations for
loops over kappa_0, stress, magnitude and distance.

    python tmrsk_loop_td_drvr.py [control_file]       # default tmrsk_loop_td_drvr.ctl

The control file is that of the Fortran program (revision date 03/03/23): the summary file name, a comment, the
params file, the column file, the subset-output flag, the column tag (the Fortran read skips the first
character), damping, periods, magnitudes, k0 values, distances, the Rjb-to-Rrup case and the stress values.
Periods must be positive, because PGA and PGV are always computed (nper = 0 gives PGA and PGV only). File names
are relative to the working folder. Every (kappa, stress, M, R) point gets the Fortran sequence: rmod_calc,
Get_Npts_for_TD_Calcs, gm_td (with the seed from the params file, so every point uses the same noise), then the
PGV, PGA and response-spectrum lines of the column file, and a block in the summary file. Where Fortran STOPs,
run raises smsim.fortran_io.StopRun after the files are closed.

The file SD_sims.out that gm_td writes (the last point's spectral displacements per simulation, see
timedomain.write_sd_sims) is written too. Differences: the control file name is an argument, not a prompt. Elapsed
times are from the Python clock.
"""

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.constants import TWOPI  # noqa: E402
from smsim.fortran_io import F32, f32, ffmt, Records, StopRun
from smsim.driver_io import tag_out_of, linspace_m, logspace, Sum
from smsim.paramsio import banner, write_params
from smsim.util import trim_text, upstr
from smsim.looprv import get_fup_write, stress_from_control, update_stressc, write_case_h4  # noqa: E402,F401
from smsim.params import read_params  # noqa: E402
from smsim.path import h4rjb2rrup_f, q  # noqa: E402
from smsim.rng import Rng, iseed_from_seed  # noqa: E402
from smsim.spectrum import setup_run  # noqa: E402
from smsim.timedomain import gm_td  # noqa: E402
from smsim.window import get_npts_for_td_calcs  # noqa: E402

DATE_CTL_CORRECT = "03/03/23"
_TWOPI32 = F32(TWOPI)

HEAD_LESS = "(2x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 4x,a, 5x,a, 5x,a, 1x,a, 3x,a, 2x,a, 1x,a)"
HEAD_FULL = ("(2x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 4x,a, 5x,a, 5x,a, 1x,a, 3x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a,"
             " 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a,"
             " 3x,a, 6x,a, 3x,a, 8x,a)")
_ROW_HEAD_NEG = "1x,f5.3, 1x,es11.4, 1x,es11.4, "
_ROW_HEAD_POS = "1x,f5.3, 1x,es11.5, 1x,es11.5, "
_ROW_MID = "1x,f6.3, 1x,f7.2, 1x,f5.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f6.4, 8x,i2, 1x,f8.2, "
ROW_LESS_NEG = "(" + _ROW_HEAD_NEG + _ROW_MID + "1x,es13.6, 2x,es13.6)"
ROW_LESS_POS = "(" + _ROW_HEAD_POS + _ROW_MID + "1x,es13.6, 2x,es13.6)"
_ROW_TAIL = ("4x,es10.3, 2x,es10.3, 4x,es10.3, 3x,es10.3, 1x,f7.3, 1x,f7.3, 6x,es10.3, 5x,es10.3, 5x,es10.3, "
             "6x,es10.3, 4x,es10.3, 6x,es10.3, 5x,es10.3, 8x,es10.3, 7x,es10.3, 7x,es10.3, 6x,es10.3, 6x,es10.3, "
             "4x,es10.3, 2x,es10.3, 3x,f7.3, 1x,f7.3, 1x,f7.3, 1x,es13.6, 2x,es13.6, 1x,f8.2)")
ROW_FULL_NEG = "(" + _ROW_HEAD_NEG + _ROW_MID + _ROW_TAIL
ROW_FULL_POS = "(" + _ROW_HEAD_POS + _ROW_MID + _ROW_TAIL


def run(ctl_name, workdir="."):
    wd = Path(workdir)
    f_ctl = trim_text(str(ctl_name))
    ctl_path = Path(f_ctl) if Path(f_ctl).is_absolute() else wd / f_ctl
    if not ctl_path.exists():
        raise StopRun(" ******* FILE DOES NOT EXIST ******* ENTER A VALID FILE NAME ******* ")
    ctl = Records.from_file(ctl_path)
    handles = []
    try:
        _run(ctl, wd, f_ctl, handles)
    finally:
        for h in handles:
            h.close()


def _run(ctl, wd, f_ctl, handles):
    ctl.skipcmnt()
    date_in = trim_text(ctl.read_a(30))
    if date_in != DATE_CTL_CORRECT:
        raise StopRun(f" The control file has the wrong date ({date_in}); the proper date is {DATE_CTL_CORRECT}\n STOP!")

    ctl.skipcmnt()
    f_sum = trim_text(ctl.read_a(300))
    ctl.skipcmnt()
    message = trim_text(ctl.read_a(80))
    ctl.skipcmnt()
    f_params = trim_text(ctl.read_a(300))
    if not (wd / f_params).exists():
        raise StopRun(f" ******* PARAMS FILE {f_params} DOES NOT EXIST, QUITTING !!! ******* ")
    if upstr(f_sum)[:200] == upstr(f_params)[:200]:
        f_sum = f_sum + ".sum"
    nu_sum = Sum(wd / f_sum)
    handles.append(nu_sum)
    banner(nu_sum.fh)
    nu_sum.write(" Summary file: " + f_sum)
    nu_sum.write(" Control file: " + f_ctl)
    nu_sum.write(message)
    nu_sum.write(" Parameter file: " + f_params)

    ctl.skipcmnt()
    f_col = trim_text(ctl.read_a(300))
    if upstr(f_col)[:200] == upstr(f_params)[:200]:
        f_col = f_col + ".col"

    ctl.skipcmnt()
    less_output = upstr(trim_text(ctl.read_a(80)))[:1] == "Y"

    ctl.skipcmnt()
    line = ctl.read_a(1000)
    tag_out = tag_out_of(trim_text(line[1:11]))  # read(nu_ctl,'(1x,a)') tag4clabel, a character*10

    ctl.skipcmnt()
    damp = ctl.read_list("f")[0]

    ctl.skipcmnt()
    iperflag = ctl.read_list("i")[0]
    if iperflag == 0:
        ctl.skipcmnt()
        nper, per_start, per_stop = ctl.read_list("iff")
        if per_start <= 0.0:
            raise StopRun(" per_start <= 0.0, which is not allowed--pga and pgv are always computed; QUITTING")
        per = logspace(per_start, per_stop, nper)
    else:
        ctl.skipcmnt()
        nper, per = ctl.read_count_list()
        for v in per:
            if v <= 0.0:
                raise StopRun(" per <= 0.0, which is not allowed--pga and pgv are always computed; QUITTING")

    ctl.skipcmnt()
    imagflag = ctl.read_list("i")[0]
    ctl.skipcmnt()
    if imagflag == 1:
        nmag, amag_in = ctl.read_count_list()
    else:
        m_start, dm, m_stop = ctl.read_list("fff")
        nmag, amag_in = linspace_m(m_start, dm, m_stop)

    ctl.skipcmnt()
    ik0flag = ctl.read_list("i")[0]
    nu_sum.blank()
    nu_sum.write(ffmt("(a,1x,i4)", " ik0flag = ", ik0flag))

    nu_sum.blank()
    ctl.skipcmnt()
    if ik0flag < 0:
        use_k0_from_params_file = True
        nk0 = 1
        ctl.skip(1)
        k0_in = []
    elif ik0flag == 0:
        nk0, k0_start, k0_stop = ctl.read_list("iff")
        nu_sum.blank()
        nu_sum.write(" log_spaced_k0, nk0, k0_start, k0_stop:")
        nu_sum.ld(True, nk0, k0_start, k0_stop)
        if k0_start <= 0.0:
            raise StopRun(" k0_start <= 0.0, which is not allowed ; QUITTING")
        use_k0_from_params_file = False
        k0_in = logspace(k0_start, k0_stop, nk0)
    else:
        nk0, k0_in = ctl.read_count_list()
        nu_sum.blank()
        nu_sum.write(" nk0, (k0_in(ik0), ik0 = 1, nk0):")
        nu_sum.ld(nk0, *k0_in)
        nu_sum.blank()
        use_k0_from_params_file = False

    ctl.skipcmnt()
    idistflag = ctl.read_list("i")[0]
    if idistflag == 0:
        ctl.skipcmnt()
        nr, r_start, r_stop = ctl.read_list("iff")
        if r_start <= 0.0:
            raise StopRun(" r_start = 0.0, which is not allowed;  use a small nonzero number instead; QUITTING")
        r_in = logspace(r_start, r_stop, nr)
    else:
        ctl.skipcmnt()
        nr, r_in = ctl.read_count_list()

    ctl.skipcmnt()
    case_h4 = ctl.read_list("i")[0]
    nu_sum.blank()
    nu_sum.write(ffmt("(a, 1x,i2)", " case_h4rjb2rrup = ", case_h4))
    nu_sum.blank()

    ctl.skipcmnt()
    mech = ctl.read_list("f")[0]
    ctl.skipcmnt()
    m1, h1, c1, c2, c3, m2, h2 = ctl.read_list("fffffff")
    nu_sum.blank()
    nu_sum.write(ffmt("(a, 7(1x,es10.3))", " m1, h1, c1, c2, c3, m2, h2 = ", m1, h1, c1, c2, c3, m2, h2))
    nu_sum.blank()

    ctl.skipcmnt()
    istressflag = ctl.read_list("i")[0]
    nu_sum.blank()
    nu_sum.write(ffmt("(a,1x,i4)", " istressflag = ", istressflag))
    nu_sum.blank()

    nu_sum.blank()
    ctl.skipcmnt()
    stress_start = stress_stop = 0.0
    if istressflag < 0:
        use_stress_from_params_file = True
        nstress = 1
        stress_in = [0.0]
    elif istressflag == 0:
        nstress, stress_start, stress_stop = ctl.read_list("iff")
        nu_sum.blank()
        nu_sum.write(" log_spaced_stresses, nstress, stress_start, stress_stop:")
        nu_sum.ld(True, nstress, stress_start, stress_stop)
        nu_sum.blank()
        if stress_start <= 0.0:
            raise StopRun(" stress_start <= 0.0, which is not allowed ; QUITTING")
        stress_in = logspace(stress_start, stress_stop, nstress)
        use_stress_from_params_file = False
    else:
        nstress, stress_in = ctl.read_count_list()
        nu_sum.blank()
        nu_sum.write(" nstress, (stress_in(istress), istress = 1, nstress):")
        nu_sum.ld(nstress, *stress_in)
        nu_sum.blank()
        use_stress_from_params_file = False

    nu_sum.write(" *** Results computed using tmrsk_loop_td_drvr ***")
    t_begin = time.perf_counter()

    p = read_params(wd / f_params, tdflag=True)
    write_params(nu_sum.fh, p, True)

    if use_k0_from_params_file:
        nk0 = 1
        k0_in = [f32(p.akappa)]
        nu_sum.write(ffmt("(1x,a, 1x,i3, 1x,f6.4)", " Obtain k0 from params file; nk0, k0 = ", nk0, k0_in[0]))

    nu_sum.write(ffmt("(a, 1x,l1)", " use_stress_from_params_file = ", use_stress_from_params_file))

    if not use_stress_from_params_file:
        if 2 < p.numsource < 11:
            raise StopRun(ffmt("(a,1x,i2,a)", " Cannot specify stress for source number ", p.numsource, "; QUITTING"))
        elif istressflag == 0:
            stress_in = logspace(stress_start, stress_stop, nstress)
        else:
            nu_sum.write(" stressc /= 0.0, istressflag /= 0,  so stress_in has been entered from the control file.")
        nu_sum.blank()
        nu_sum.write(ffmt("(3x,a, 4x,a)", "i", "stress_in"))
        for i in range(nstress):
            nu_sum.write(ffmt("(1x,i3, 1x,es12.5)", i + 1, stress_in[i]))
        nu_sum.blank()

    nu_col = Sum(wd / f_col)
    handles.append(nu_col)
    nu_col.write(" Parameter file: " + f_params)
    write_case_h4(nu_col, case_h4, m1, h1, c1, c2, c3, m2, h2)
    t = tag_out
    if less_output:
        nu_col.write(ffmt(HEAD_LESS, "damp", "T:" + t, "F:" + t, "M", "Rjb", "h", "Rrup", "F_FF", "Rps", "k0",
                         "numsource", "S:" + t, "gmim_dk80(g)", "gmim_dk80(cgs)"))
    else:
        nu_col.write(ffmt(
            HEAD_FULL, "damp", "T:" + t, "F:" + t, "M", "Rjb", "h", "Rrup", "F_FF", "Rps", "k0", "numsource",
            "S:" + t, "psa(cgs):" + t, "psa(g):" + t, "psv(cgs):" + t, "sd(cgs):" + t, "fa:" + t, "fb:" + t,
            "Arias(cgs):" + t, "dur_75_05:" + t, "dur_95_05:" + t, "psagm(cgs):" + t, "psagm(g):" + t,
            "psvgm(cgs):" + t, "sdgm(cgs):" + t, "Ariasgm(cgs):" + t, "dur_75_05gm:" + t, "dur_95_05gm:" + t,
            "sd_am_sdev:" + t, "sd_gm_fctr:" + t, "log(psa(cgs))", "log(psa(g))", "DurSource", "DurPath", "DurEx",
            "gmim(g)", "gmim(cgs)", "Q"))

    damp32 = F32(damp)
    for ik0 in range(nk0):
        p.akappa = k0_in[ik0]
        p.dkappadmag = 0.0
        p.amagkref = 0.0
        for istress in range(nstress):
            if not use_stress_from_params_file:
                stress_from_control(p, stress_in[istress])
            for imag in range(nmag):
                amag = F32(amag_in[imag])
                for ir in range(nr):
                    t_r = time.perf_counter()
                    rjb = F32(r_in[ir])
                    h4 = F32(f32(h4rjb2rrup_f(rjb, amag, case_h4, mech, m1, h1, m2, h2, c1, c2, c3)))
                    rrup = F32(np.sqrt(F32(rjb * rjb) + F32(h4 * h4)))
                    run_ = setup_run(p, float(amag), float(rrup), rjb=float(rjb), rrup=float(rrup),
                                     h4rjb2rrup=float(h4))
                    rmod, f_ff = f32(run_.rmod), f32(run_.f_ff)
                    grid = get_npts_for_td_calcs(p, run_)
                    rng = Rng(iseed_from_seed(p.seed))  # gm_td seeds its generator from the params file
                    npsv = max(nper, 0)
                    g = gm_td(p, run_, grid, rng, per=per[:npsv], damp=float(damp32), psvcalc=nper > 0,
                              nacc_save=0, sd_sims=wd / "SD_sims.out")
                    update_stressc(p, float(amag))
                    stress = run_.scale.stress
                    fa, fb = run_.scale.fa, run_.scale.fb
                    common = dict(damp=float(damp32), amag=float(amag), rjb=float(rjb), h=float(h4),
                                  rrup=float(rrup), f_ff=f_ff, rmod=rmod, akappa=p.akappa, numsource=p.numsource,
                                  stress=stress, fa=fa, fb=fb)
                    durs = (grid.dursource, grid.durpath, grid.dursource + grid.durpath)
                    write_td_lines(nu_col, less_output, common, g, per[:npsv], p, durs)

                    nu_sum.blank()
                    nu_sum.write(" damp, nper, amag, rjb, h4rjb2rrup, rrup, f_ff, rmod, stress = ")
                    nu_sum.ld(float(damp32), nper, float(amag), float(rjb), float(h4), float(rrup), f_ff, rmod,
                              p.stressc)
                    nu_sum.write(ffmt("(a,1x,es10.3)", " Elapsed time (sec): ", time.perf_counter() - t_r))

    nu_sum.blank()
    nu_sum.write(ffmt("(a,1x,es10.3)", " Total elapsed time (sec): ", time.perf_counter() - t_begin))


def write_td_lines(nu_col, less_output, c, g, per, p, durs):
    """The column-file lines of one point: PGV (perosc = -1), PGA (0), then one line per period."""
    f_ = F32
    dum = -999.9
    dursource, durpath, durex = durs
    amag, damp = c["amag"], c["damp"]
    base = (damp,)  # followed by perosc, freqosc, then the common part
    common = (amag, c["rjb"], c["h"], c["rrup"], c["f_ff"], c["rmod"], c["akappa"], c["numsource"], c["stress"])

    def line(perosc, freqosc, neg, vals_less, vals_full):
        if less_output:
            spec = ROW_LESS_NEG if neg else ROW_LESS_POS
            nu_col.write(ffmt(spec, *base, perosc, freqosc, *common, *vals_less))
        else:
            spec = ROW_FULL_NEG if neg else ROW_FULL_POS
            nu_col.write(ffmt(spec, *base, perosc, freqosc, *common, *vals_full))

    # q4T is -999 for the PGV and PGA lines
    arias_etc = (g.arias, g.dur_75_05, g.dur_95_05)
    gm_etc = (g.ariasgm, g.dur_75_05gm, g.dur_95_05gm)
    # PGV
    psv = g.pgvsim
    line(-1.0, -1.0, True, (psv, psv),
         (dum, dum, psv, dum, c["fa"], c["fb"], *arias_etc, dum, dum, g.pgvsimgm, dum, *gm_etc, dum, dum, dum, dum,
          dursource, durpath, durex, psv, psv, -999.0))
    # PGA
    psa = g.pgasim
    psag = float(f_(psa) / f_(981.0))
    if psa <= 0.0:
        log_psa = log_psag = -999.9
    else:
        log_psa, log_psag = float(np.log10(f_(psa))), float(np.log10(f_(psag)))
    psagm = g.pgasimgm
    line(0.0, 999.99, False, (psag, psa),
         (psa, psag, dum, dum, c["fa"], c["fb"], *arias_etc, psagm, float(f_(psagm) / f_(981.0)), dum, dum, *gm_etc,
          dum, dum, log_psa, log_psag, dursource, durpath, durex, psag, psa, -999.0))
    # response spectra
    for i, perosc in enumerate(per):
        perosc = F32(perosc)
        freqosc = float(F32(1.0) / perosc)
        q4t = -999.0 if perosc <= 0 else q(freqosc, p, c["amag"])
        omega = F32(_TWOPI32 / perosc)
        psv = F32(g.psvsim[i])
        psa = float(omega * psv)
        psag = float(F32(psa) / F32(981.0))
        if psa <= 0.0:
            log_psa = log_psag = -999.9
        else:
            log_psa, log_psag = float(np.log10(F32(psa))), float(np.log10(F32(psag)))
        sd = float(psv / omega)
        psvgm = F32(g.psvsimgm[i])
        psagm = float(omega * psvgm)
        psagmg = float(F32(psagm) / F32(981.0))
        sdgm = float(psvgm / omega)
        line(float(perosc), freqosc, False, (psag, psa),
             (psa, psag, float(psv), sd, c["fa"], c["fb"], *arias_etc, psagm, psagmg, float(psvgm), sdgm, *gm_etc,
              float(F32(g.psvsim_std[i]) / omega), float(g.psvsimgm_fctr[i]), log_psa, log_psag, dursource, durpath,
              durex, psag, psa, q4t))


def main(argv):
    name = argv[1] if len(argv) > 1 else "tmrsk_loop_td_drvr.ctl"
    try:
        run(name, ".")
    except StopRun as e:
        print(e)


if __name__ == "__main__":
    main(sys.argv)
