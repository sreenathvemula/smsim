"""Python equivalent of fmrsk_loop_fas_drvr.for: Fourier amplitude spectra of ground motion (not of an
oscillator) for loops over kappa_0, stress, magnitude, distance and frequency (or period).

    python fmrsk_loop_fas_drvr.py [control_file]       # default fmrsk_loop_fas_drvr.ctl

The control file is that of the Fortran program (revision date 01/24/21): the summary file name, a comment, the
params file, the column file, the column tag (the Fortran read skips the first character), whether the
predictor variables are frequencies (Y) or periods (N), log-spaced or listed predictor values, magnitudes, k0
values, distances, the Rjb-to-Rrup case (this program has no line for the CY14 mechanism and uses 1, strike
slip) and the stress values. The column file has, for every point, the frequency, period, M, Rjb, h, Rrup,
F_FF, Rps, k0, numsource, stress, the Fourier displacement spectrum (cm-s), the acceleration spectrum (cm/s) and
(g-s), gsprd, Q and the product gsprd*exp(-pi f Rps/(Q c_q)). Listed periods are converted to frequencies and
written in reverse order, as in Fortran. Where Fortran STOPs, run raises smsim.fortran_io.StopRun after the files are
closed. Elapsed time is from the Python clock.
"""

import math
import sys
from datetime import datetime
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.constants import PI, TWOPI  # noqa: E402
from smsim.fortran_io import F32, f32, ffmt, Records, StopRun
from smsim.driver_io import tag_out_of, linspace_m, logspace, Sum
from smsim.paramsio import banner, write_params
from smsim.util import trim_text, upstr
from smsim.looprv import stress_from_control, update_stressc, write_case_h4  # noqa: E402
from smsim.params import read_params  # noqa: E402
from smsim.path import h4rjb2rrup_f, q  # noqa: E402
from dataclasses import replace  # noqa: E402

from smsim.path import const_am0_gsprd  # noqa: E402
from smsim.spectrum import gsprd_freq_side_effects, setup_run, smsimfas  # noqa: E402
from smsim.util import time_diff  # noqa: E402

DATE_CTL_CORRECT = "01/24/21"
HEAD = "(6x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 6x,a, 5x,a, 1x,a, 7x,a, 1x,a, 1x,a, 1x,a, 7x,a, 11x,a, 3x,a)"
ROW = ("(1x,es11.4, 1x,es11.4, 1x,f6.3, 1x,f8.3, 1x,f5.2, 1x,f8.3, 1x,f7.2, 1x,f8.3, 1x,f6.4, 8x,i2, 1x,es12.5, "
       "1x,es14.7, 1x,es14.7, 1x,es13.6, 1x,es11.4, 1x,es11.4, 1x,es11.4)")


def run(ctl_name, workdir="."):
    wd = Path(workdir)
    f_ctl = trim_text(str(ctl_name))
    ctl_path = Path(f_ctl) if Path(f_ctl).is_absolute() else wd / f_ctl
    if not ctl_path.exists():
        raise StopRun(f" ******* FILE {f_ctl} DOES NOT EXIST, ENTER A VALID FILE NAME ******* ")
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
    f_sum = trim_text(ctl.read_a(200))
    ctl.skipcmnt()
    message = trim_text(ctl.read_a(80))
    ctl.skipcmnt()
    f_params = trim_text(ctl.read_a(200))
    if not (wd / f_params).exists():
        raise StopRun(f" ******* FILE {f_params} DOES NOT EXIST, QUITTING ******* ")
    ctl.skipcmnt()
    if upstr(f_sum) == upstr(f_params):
        f_sum = f_sum + ".sum"
    nu_sum = Sum(wd / f_sum)
    handles.append(nu_sum)
    banner(nu_sum.fh)
    nu_sum.write(" summary file: " + f_sum)
    nu_sum.write(" control file: " + f_ctl)
    nu_sum.write(" parameter file: " + f_params)
    nu_sum.write(message)

    f_col = trim_text(ctl.read_a(200))
    ctl.skipcmnt()
    tag_out = tag_out_of(trim_text(ctl.read_a(1000)[1:11]))  # read(nu_ctl,'(1x,a)') tag4clabel, a character*10
    if upstr(f_col) == upstr(f_params):
        f_col = f_col + ".col"

    ctl.skipcmnt()
    predvar_freq = upstr(trim_text(ctl.read_a(200)))[:1] == "Y"

    ctl.skipcmnt()
    ilogpredvarflag = ctl.read_list("i")[0]
    if ilogpredvarflag == 0:
        ctl.skipcmnt()
        npredvar, predvar_start, predvar_stop = ctl.read_list("iff")
        if predvar_start <= 0.0:
            raise StopRun(" predvar_start <= 0.0, which is not allowed for log-spaced predictor variables. QUITTING")
        nfreq = npredvar
        if predvar_freq:
            freq_start, freq_stop = predvar_start, predvar_stop
        else:
            freq_stop = float(F32(1.0) / F32(predvar_start))
            freq_start = float(F32(1.0) / F32(predvar_stop))
        freq = logspace(freq_start, freq_stop, nfreq)
    else:
        ctl.skipcmnt()
        npredvar, predvar = ctl.read_count_list()
        nfreq = npredvar
        freq = []
        if predvar_freq:
            for ifreq in range(nfreq):
                if predvar[npredvar - ifreq - 1] < 0.0:
                    raise StopRun(ffmt("(a,1x,es10.3,1x,a)", " frequency = ", predvar[npredvar - ifreq - 1],
                                      "is not allowed; QUITTING!!!"))
                freq.append(predvar[ifreq])
        else:
            for ifreq in range(nfreq):
                if predvar[npredvar - ifreq - 1] <= 0.0:
                    raise StopRun(ffmt("(a,1x,es10.3,1x,a)", " period = ", predvar[npredvar - ifreq - 1],
                                      "is not allowed; QUITTING!!!"))
                freq.append(float(F32(1.0) / F32(predvar[npredvar - ifreq - 1])))

    ctl.skipcmnt()
    imagflag = ctl.read_list("i")[0]
    ctl.skipcmnt()
    if imagflag == 1:
        nmag, amag_in = ctl.read_count_list()
    else:
        m_start, dm, m_stop = ctl.read_list("fff")
        nmag, amag_in = linspace_m(m_start, dm, m_stop)
    nu_sum.write(ffmt("(a, 1x,i2, 30(1x,f5.2))", " nmag, amag_in = ", nmag, *amag_in))

    ctl.skipcmnt()
    ik0flag = ctl.read_list("i")[0]
    nu_sum.blank()
    nu_sum.write(ffmt("(a,1x,i4)", " ik0flag = ", ik0flag))
    nu_sum.blank()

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
        nu_sum.blank()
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
    m1, h1, c1, c2, c3, m2, h2 = ctl.read_list("fffffff")
    nu_sum.blank()
    nu_sum.write(ffmt("(a, 7(1x,es10.3))", " m1, h1, c1, c2, c3, m2, h2 = ", m1, h1, c1, c2, c3, m2, h2))
    nu_sum.blank()

    ctl.skipcmnt()
    istressflag = ctl.read_list("i")[0]
    nu_sum.blank()
    nu_sum.write(ffmt("(a,1x,i4)", " istressflag = ", istressflag))
    nu_sum.blank()

    ctl.skipcmnt()
    stress_start = stress_stop = 0.0
    if istressflag < 0:
        use_stress_from_params_file = True
        nstress = 1
        stress_in = [0.0]
    elif istressflag == 0:
        nstress, stress_start, stress_stop = ctl.read_list("iff")
        if stress_start <= 0.0:
            raise StopRun(" stress_start <= 0.0, which is not allowed ; QUITTING")
        stress_in = [0.0] * nstress  # computed after get_params; zero (unset) in the DEBUG lines before
        use_stress_from_params_file = False
    else:
        nstress, stress_in = ctl.read_count_list()
        nu_sum.blank()
        nu_sum.write(" DEBUG: nstress, stress_in:")
        for i in range(nstress):
            nu_sum.ld(nstress, stress_in[i])
        nu_sum.blank()
        use_stress_from_params_file = False

    nu_sum.write(" *** Results computed using fmrs_loop_fas_drvr ***")
    now = datetime.now()
    date_text, time_begin = now.strftime("%Y%m%d"), now.strftime("%H%M%S.") + f"{now.microsecond // 1000:03d}"
    nu_sum.blank()
    nu_sum.write(" Date: " + date_text[0:4] + "/" + date_text[4:6] + "/" + date_text[6:8])
    nu_sum.write(" Time Start: " + time_begin[0:2] + ":" + time_begin[2:4] + ":" + time_begin[4:10])
    nu_sum.blank()

    p = read_params(wd / f_params, tdflag=False)
    write_params(nu_sum.fh, p, False)

    if use_k0_from_params_file:
        nk0 = 1
        k0_in = [f32(p.akappa)]
        nu_sum.write(ffmt("(1x,a, 1x,i3, 1x,f6.4)", " Obtain k0 from params file; nk0, k0 = ", nk0, k0_in[0]))

    nu_sum.blank()
    nu_sum.write(" DEBUG: After call get_params: numsource, stressc = ")
    nu_sum.ld(p.numsource, p.stressc)
    if not use_stress_from_params_file:
        nu_sum.write(" DEBUG: nstress, stress_in:")
        for i in range(nstress):
            nu_sum.ld(nstress, stress_in[i])
    nu_sum.blank()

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
    nu_col.write("! Parameter file: " + f_params)
    write_case_h4(nu_col, case_h4, m1, h1, c1, c2, c3, m2, h2)
    t = tag_out
    nu_col.write(ffmt(HEAD, "f:" + t, "T:" + t, "M", "Rjb", "h", "Rrup", "F_FF", "Rps", "k0", "numsource", "S:" + t,
                     "fds(cm-s):" + t, "fas(cm/s):" + t, "fas(g-s):" + t, "gsprd", "Q", "gsprd*Qop"))

    mech = 1.0  # SS: this program sets it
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
                    rjb = F32(r_in[ir])
                    h4 = F32(f32(h4rjb2rrup_f(rjb, amag, case_h4, mech, m1, h1, m2, h2, c1, c2, c3)))
                    nu_sum.blank()
                    nu_sum.write(" case_h4rjb2rrup, h4rjb2rrup = ")
                    nu_sum.ld(case_h4, float(h4))
                    rrup = F32(np.sqrt(F32(rjb * rjb) + F32(h4 * h4)))
                    # smsimfas calls spect_scale and const_am0_gsprd, then spect_amp for each frequency
                    run_ = setup_run(p, float(amag), float(rrup), rjb=float(rjb), rrup=float(rrup),
                                     h4rjb2rrup=float(h4), iaorins=1, idva=0)
                    write_fas_block(nu_col, p, run_, [F32(freq[ifreq]) for ifreq in range(nfreq)], float(rjb), float(h4),
                                    float(rrup))
                    update_stressc(p, float(amag))

    nu_sum.blank()
    now = datetime.now()
    time_end = now.strftime("%H%M%S.") + f"{now.microsecond // 1000:03d}"
    nu_sum.write(ffmt("(a,1x,1pe10.3)", " Total elapsed time (sec): ", time_diff(time_begin, time_end)))


def write_fas_block(nu_col, p, run, freqs, rjb, h4, rrup):
    """The lines of one magnitude and distance: Compute_Write_FAS for every frequency. smsim.fast replaces this by one
    vectorised call (smsim.fast.drivers.use_fast)."""
    for fr in freqs:
        compute_write_fas(nu_col, p, run, fr, rjb, h4, rrup)


def compute_write_fas(nu_col, p, run, freq, rjb, h4, rrup):
    """Compute_Write_FAS: one line of the column file for one frequency.

    smsimfas runs const_am0_gsprd with the r_ref that COMMON holds at that moment, and spect_amp then sets r_ref = 1
    for gsprd option 2 (smsim.spectrum.gsprd_freq_side_effects). So the first line of a params file with option 2 and
    r_ref /= 1 has const for r_ref, and every later line has const for r_ref = 1.
    """
    f_ = F32
    run = replace(run, gs=const_am0_gsprd(p, run.scale.am0, run.amag, run.rmod, run.rrup))
    fds = float(f_(smsimfas(np.array([float(freq)]), run)[0]))
    gsprd_freq_side_effects(run)
    fas = float(f_(f_(f_(TWOPI) * freq) ** 2) * f_(fds))
    per4output = 9999.0 if freq == 0.0 else float(f_(1.0) / freq)
    if freq <= 0:
        q4out = -999.0
        gsprd_times_qop = -999.0
    else:
        q4out = float(f_(q(float(freq), p, run.amag)))
        gsprd_times_qop = float(f_(run.gs.gsprd) * f_(math.exp(-float(f_(f_(PI) * freq * f_(run.rmod))
                                                                 / (f_(q4out) * f_(p.c_q))))))
    stress_out = run.scale.stress if p.numsource in (1, 2, 11, 12, 13) else 0.0
    nu_col.write(ffmt(ROW, float(freq), per4output, run.amag, rjb, h4, rrup, run.f_ff, run.rmod, p.akappa,
                     p.numsource, stress_out, fds, fas, float(f_(fas) / f_(981.0)), run.gs.gsprd, q4out,
                     gsprd_times_qop))


def main(argv):
    name = argv[1] if len(argv) > 1 else "fmrsk_loop_fas_drvr.ctl"
    try:
        run(name, ".")
    except StopRun as e:
        print(e)


if __name__ == "__main__":
    main(sys.argv)
