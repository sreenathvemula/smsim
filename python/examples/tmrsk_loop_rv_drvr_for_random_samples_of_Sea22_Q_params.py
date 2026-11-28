"""Python equivalent of tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for: the random-vibration loop
driver for the Stafford et al. (Sea22) Q model, run for many samples of the Q parameters.

    python tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.py [control_file]

The control file is that of tmrsk_loop_rv_drvr (revision date 03/03/23) with two changes. A line with the name of
the sample file and a line with the number of samples follow the name of the column file, and the line with the
CY14 mechanism is absent (the Fortran program never sets it, so it is zero and the strike-slip Ztor equation is
used). The sample file is a csv file with a header line and one line per sample, Q0, eta_a, eta_b, eta_g. For
each period, magnitude, distance, k0 and stress the program computes the motion once per sample, with
fr1 = -1, qr1 = Q0, s1 = eta_a, ft1 = eta_b, ft2 = eta_g and fr2 = qr2 = s2 = 0, and writes one column line per
sample. A stress from the params file leaves stress_in at zero in the SKMRT lines of the summary file, as in
Fortran. Where Fortran STOPs, run raises smsim.fortran_io.StopRun after the files are closed.
"""

import sys
import time
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.fortran_io import F32, f32, ffmt, Records, StopRun
from smsim.driver_io import tag_out_of, linspace_m, logspace, Sum
from smsim.paramsio import banner, write_params
from smsim.util import trim_text, upstr
from smsim.looprv import (RvLoop, get_fup_write, stress_from_control, write_case_h4,  # noqa: E402
                          write_col_header)
from smsim.params import read_params  # noqa: E402
from smsim.path import h4rjb2rrup_f  # noqa: E402

DATE_CTL_CORRECT = "03/03/23"
PROGRAM = "tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params"


def run(ctl_name, workdir="."):
    wd = Path(workdir)
    f_ctl = trim_text(str(ctl_name))
    ctl_path = Path(f_ctl) if Path(f_ctl).is_absolute() else wd / f_ctl
    if not ctl_path.exists():
        raise StopRun(" ******* FILE DOES NOT EXIST, ENTER A VALID FILE NAME ******* ")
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
        raise StopRun(f" ******* PARAMS FILE {f_params} DOES NOT EXIST, QUITTING !!! ******* ")
    if upstr(f_sum) == upstr(f_params):
        f_sum = f_sum + ".sum"
    nu_sum = Sum(wd / f_sum)
    handles.append(nu_sum)
    banner(nu_sum.fh)
    nu_sum.write(" Summary file: " + f_sum)
    nu_sum.write(" Control file: " + f_ctl)
    nu_sum.write(message)
    nu_sum.write(" Parameter file: " + f_params)

    ctl.skipcmnt()
    f_col = trim_text(ctl.read_a(200))
    if upstr(f_col) == upstr(f_params):
        f_col = f_col + ".col"

    ctl.skipcmnt()
    f_samples = trim_text(ctl.read_a(200))
    if not (wd / f_samples).exists():
        raise StopRun(f" ******* SAMPLES FILE {f_samples} DOES NOT EXIST, QUITTING !!! ******* ")
    sam = Records.from_file(wd / f_samples)
    ctl.skipcmnt()
    nsamples = ctl.read_list("i")[0]
    sam.skip(1)
    samples = []
    for _ in range(nsamples):
        samples.append(tuple(sam.read_list("ffff")))

    ctl.skipcmnt()
    less_output = upstr(trim_text(ctl.read_a(200)))[:1] == "Y"

    ctl.skipcmnt()
    tag_out = tag_out_of(trim_text(ctl.read_a(10)))

    ctl.skipcmnt()
    damp = ctl.read_list("f")[0]

    ctl.skipcmnt()
    loop_order = trim_text(upstr(ctl.read_a(10)))

    ctl.skipcmnt()
    iperflag = ctl.read_list("i")[0]
    ctl.skipcmnt()
    compute_pgv_pga = upstr(trim_text(ctl.read_a(200)))[:1] == "Y"

    if iperflag == 0:
        ctl.skipcmnt()
        nper, per_start, per_stop = ctl.read_list("iff")
        if per_start <= 0.0:
            raise StopRun(" per_start <= 0.0, which is not allowed for log-spaced periods. QUITTING")
        per = logspace(per_start, per_stop, nper)
        if compute_pgv_pga:
            per = [-1.0, 0.0] + per
            nper += 2
    else:
        ctl.skipcmnt()
        nper, per = ctl.read_count_list()

    ctl.skipcmnt()
    imagflag = ctl.read_list("i")[0]
    ctl.skipcmnt()
    if imagflag == 1:
        nmag, amag_in = ctl.read_count_list()
    else:
        m_start, dm, m_stop = ctl.read_list("fff")
        nmag, amag_in = linspace_m(m_start, dm, m_stop)
    nu_sum.write(" nmag, amag_in(1:nmag) = ")
    nu_sum.ld(nmag, *amag_in)

    ctl.skipcmnt()
    ik0flag = ctl.read_list("i")[0]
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

    mech = 0.0  # never set in this program
    ctl.skipcmnt()
    m1, h1, c1, c2, c3, m2, h2 = ctl.read_list("fffffff")
    nu_sum.blank()
    nu_sum.write(ffmt("(a, 7(1x,es10.3))", " m1, h1, c1, c2, c3, m2, h2 = ", m1, h1, c1, c2, c3, m2, h2))
    nu_sum.blank()

    ctl.skipcmnt()
    istressflag = ctl.read_list("i")[0]
    ctl.skipcmnt()
    stress_start = stress_stop = 0.0
    if istressflag < 0:
        use_stress_from_params_file = True
        nstress = 1
        stress_in = [0.0]  # never set in this program (zero in Fortran)
    elif istressflag == 0:
        nstress, stress_start, stress_stop = ctl.read_list("iff")
        if stress_start <= 0.0:
            raise StopRun(" stress_start <= 0.0, which is not allowed ; QUITTING")
        stress_in = []
        use_stress_from_params_file = False
    else:
        nstress, stress_in = ctl.read_count_list()
        nu_sum.blank()
        nu_sum.write(" DEBUG: nstress, stress_in:")
        for i in range(nstress):
            nu_sum.ld(nstress, stress_in[i])
        nu_sum.blank()
        use_stress_from_params_file = False

    nu_sum.write(" *** Results computed using tmrsk_loop_rv_drvr ***")
    now = datetime.now()
    nu_sum.blank()
    nu_sum.write(" Date: " + now.strftime("%Y/%m/%d"))
    nu_sum.write(" Time Start: " + now.strftime("%H:%M:%S.") + f"{now.microsecond // 1000:03d}")
    nu_sum.blank()
    t_begin = time.perf_counter()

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
    nu_col.write(" Parameter file: " + f_params)
    write_case_h4(nu_col, case_h4, m1, h1, c1, c2, c3, m2, h2)
    write_col_header(nu_col, tag_out, less_output, samples=True)

    nu_sum.blank()
    nu_sum.write("nper, nmag, nr, nstress, nk0 =")
    nu_sum.ld(nper, nmag, nr, nstress, nk0)

    st = RvLoop(p, damp, less_output, nu_col, nu_sum, samples=samples)

    def set_k0(ik0):
        p.akappa = k0_in[ik0]
        p.dkappadmag = 0.0
        p.amagkref = 0.0
        st.fup = get_fup_write(nu_sum, p.fm, p.akappa, p.amp_cutoff)

    def set_stress(istress):
        if not use_stress_from_params_file:
            stress_from_control(p, stress_in[istress])

    def point(imag, ir, ip, *, skmrt=False, extra_c=False, istress=0):
        amag, rjb = amag_in[imag], r_in[ir]
        h = f32(h4rjb2rrup_f(F32(rjb), F32(amag), case_h4, mech, m1, h1, m2, h2, c1, c2, c3))
        nu_sum.blank()
        nu_sum.write(" case_h4rjb2rrup, h4rjb2rrup = ")
        nu_sum.ld(case_h4, h)
        if skmrt:
            nu_sum.blank()
        st.prepare(amag, rjb, h)
        if extra_c:
            nu_sum.write("c1_log10_f_ff, c2_log10_f_ff, mh_f_ff, c3_log10_f_ff, c4_log10_f_ff")
            nu_sum.ld(p.c1_log10_f_ff, p.c2_log10_f_ff, p.mh_f_ff, p.c3_log10_f_ff, p.c4_log10_f_ff)
        return amag, rjb, h

    def run_core(ip, amag, istress=None, before_after=False):
        perosc = per[ip]
        if before_after:
            nu_sum.blank()
            nu_sum.write(" Before call to core: perosc, amag, rmod, stress_in, stressc, akappa, fup = ")
            nu_sum.ld(perosc, amag, st.rmod, stress_in[istress], p.stressc, p.akappa, st.fup)
        else:
            nu_sum.write(" perosc, amag, rmod, stressc, akappa, fup = ")
            nu_sum.ld(perosc, amag, st.rmod, p.stressc, p.akappa, st.fup)
        st.point(perosc)
        if before_after:
            nu_sum.blank()
            nu_sum.write(" After call to core: perosc, amag, rmod, stress_in, stressc, akappa, fup = ")
            nu_sum.ld(perosc, amag, st.rmod, stress_in[istress], p.stressc, p.akappa, st.fup)

    if loop_order == "KTMRS":
        for ik0 in range(nk0):
            set_k0(ik0)
            for ip in range(nper):
                for imag in range(nmag):
                    for ir in range(nr):
                        amag, rjb, h = point(imag, ir, ip)
                        for istress in range(nstress):
                            set_stress(istress)
                            st.prepare(amag, rjb, h)
                            run_core(ip, amag)
    elif loop_order == "SKTMR":
        for istress in range(nstress):
            set_stress(istress)
            for ik0 in range(nk0):
                set_k0(ik0)
                for ip in range(nper):
                    for imag in range(nmag):
                        for ir in range(nr):
                            amag, _, _ = point(imag, ir, ip)
                            run_core(ip, amag)
    elif loop_order == "SKTRM":
        for istress in range(nstress):
            set_stress(istress)
            for ik0 in range(nk0):
                set_k0(ik0)
                for ip in range(nper):
                    for ir in range(nr):
                        for imag in range(nmag):
                            amag, _, _ = point(imag, ir, ip, extra_c=True)
                            run_core(ip, amag)
    elif loop_order == "STKMR":
        for istress in range(nstress):
            set_stress(istress)
            for ip in range(nper):
                for ik0 in range(nk0):
                    set_k0(ik0)
                    for imag in range(nmag):
                        for ir in range(nr):
                            amag, _, _ = point(imag, ir, ip)
                            run_core(ip, amag)
    elif loop_order == "SKMRT":
        nu_sum.blank()
        nu_sum.write(" Start SKMRT loop")
        nu_sum.blank()
        for istress in range(nstress):
            set_stress(istress)
            for ik0 in range(nk0):
                set_k0(ik0)
                for imag in range(nmag):
                    for ir in range(nr):
                        amag, rjb = amag_in[imag], r_in[ir]
                        h = f32(h4rjb2rrup_f(F32(rjb), F32(amag), case_h4, mech, m1, h1, m2, h2, c1, c2, c3))
                        nu_sum.blank()
                        nu_sum.write(" case_h4rjb2rrup, h4rjb2rrup = ")
                        nu_sum.ld(case_h4, h)
                        nu_sum.blank()
                        st.prepare(amag, rjb, h)
                        for ip in range(nper):
                            run_core(ip, amag, istress, before_after=True)
    else:
        raise StopRun(f" Loop order string {loop_order} not valid; QUITTING")

    nu_sum.blank()
    nu_sum.write(ffmt("(a,1x,1pe10.3)", " Total elapsed time (sec): ", time.perf_counter() - t_begin))


def main(argv):
    name = argv[1] if len(argv) > 1 else "tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.ctl"
    try:
        run(name, ".")
    except StopRun as e:
        print(e)


if __name__ == "__main__":
    main(sys.argv)
