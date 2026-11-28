"""Python equivalent of TSKfromLoop.MRfromFile.rv_drvr.for: PGV, PGA and response spectra by random-vibration
theory, with the magnitude and distance pairs read from a file and loops over period, kappa_0 and stress.

    python TSKfromLoop_MRfromFile_rv_drvr.py [control_file]   # default TSKfromLoop.MRfromFile.rv_drvr.ctl

The control file is the one of the Fortran program (revision date 03/02/23): the summary file name, a comment,
the params file, the column file, subset-output flag, column tag, damping, the file with M and R (a header line,
then one M R pair per record), loop order (KST, KTS, SKT, STK, TKS or TSK), periods, k0 values, the
Rjb-to-Rrup case and the stress values. File names in it are relative to the working folder. The program writes
the summary file (with the write_params echo of the params file) and the column file in the Fortran formats.
Where Fortran STOPs, run raises smsim.fortran_io.StopRun after the files are closed. A missing M and R file is
created empty, as Fortran's open(status='unknown') does, and the read of its header line then fails with
EOFError (a Fortran runtime error).

The module has an underscore in its name because the Fortran name has dots.
"""

import sys
import time
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.fortran_io import F32, f32, ffmt, Records, StopRun
from smsim.driver_io import tag_out_of, logspace, Sum
from smsim.paramsio import banner, write_params
from smsim.util import trim_text, upstr
from smsim.looprv import (RvLoop, get_fup_write, stress_from_control, write_case_h4,  # noqa: E402
                          write_col_header)
from smsim.params import read_params  # noqa: E402
from smsim.path import h4rjb2rrup_f  # noqa: E402

DATE_CTL_CORRECT = "03/02/23"
PROGRAM = "TSKfromLoop.MRfromFile.rv_drvr"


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
    less_output = upstr(trim_text(ctl.read_a(200)))[:1] == "Y"

    ctl.skipcmnt()
    tag_out = tag_out_of(trim_text(ctl.read_a(10)))

    ctl.skipcmnt()
    damp = ctl.read_list("f")[0]

    ctl.skipcmnt()
    mr_file = trim_text(ctl.read_a(200))
    nu_sum.write(" MRfile: " + mr_file)

    ctl.skipcmnt()
    loop_order = trim_text(upstr(ctl.read_a(10)))

    ctl.skipcmnt()
    iperflag = ctl.read_list("i")[0]
    nu_sum.write(ffmt("(a,1x,i4)", " iperflag = ", iperflag))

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
    nu_sum.write(ffmt("(a,1x,i4)", " nper = ", nper))
    for iper in range(nper):
        nu_sum.ld(iper + 1, per[iper])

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
    ctl.skipcmnt()
    stress_start = stress_stop = 0.0
    if istressflag < 0:
        use_stress_from_params_file = True
        nstress = 1
        stress_in = [f32(-99.9)]
        nu_sum.blank()
        nu_sum.write(" DEBUG: In read ctl, istressflag, nstress:")
        nu_sum.ld(istressflag, nstress)
        nu_sum.blank()
    elif istressflag == 0:
        nstress, stress_start, stress_stop = ctl.read_list("iff")
        nu_sum.write(" nstress, stress_start, stress_stop=")
        nu_sum.ld(nstress, stress_start, stress_stop)
        if stress_start <= 0.0:
            raise StopRun(" stress_start <= 0.0, which is not allowed ; QUITTING")
        stress_in = logspace(stress_start, stress_stop, nstress)
        use_stress_from_params_file = False
    else:
        nstress, stress_in = ctl.read_count_list()
        nu_sum.blank()
        nu_sum.write(" DEBUG: nstress, stress_in:")
        for i in range(nstress):
            nu_sum.ld(nstress, stress_in[i])
        nu_sum.blank()
        use_stress_from_params_file = False

    nu_sum.write(" *** Results computed using TSKfromLoop.MRfromFile.rv_drvr ***")
    now = datetime.now()
    nu_sum.blank()
    nu_sum.write(" Date: " + now.strftime("%Y/%m/%d"))
    nu_sum.write(" Time Start: " + now.strftime("%H:%M:%S.") + f"{now.microsecond // 1000:03d}")
    nu_sum.blank()
    t_begin = time.perf_counter()

    # open(unit=nu_MRfile, file=MRfile, status='unknown') creates an empty file if there is none
    mr_path = wd / mr_file
    if not mr_path.exists():
        mr_path.write_text("")
    mr = Records.from_file(mr_path)

    p = read_params(wd / f_params, tdflag=False)
    write_params(nu_sum.fh, p, False)

    if use_k0_from_params_file:
        nk0 = 1
        k0_in = [f32(p.akappa)]
        nu_sum.blank()
        nu_sum.write(ffmt("(1x,a, 1x,i3, 1x,f6.4)", " Obtain k0 from params file; nk0, k0 = ", nk0, k0_in[0]))

    nu_sum.blank()
    nu_sum.write(" DEBUG: After call get_params: numsource, stressc = ")
    nu_sum.ld(p.numsource, p.stressc)
    if not use_stress_from_params_file:
        nu_sum.write(" DEBUG: nstress, stress_in:")
        for i in range(nstress):
            nu_sum.ld(nstress, stress_in[i])
    nu_sum.blank()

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
    write_col_header(nu_col, tag_out, less_output)

    nu_sum.blank()
    nu_sum.write("nper, nstress, nk0 =")
    nu_sum.ld(nper, nstress, nk0)

    st = RvLoop(p, damp, less_output, nu_col, nu_sum)

    def set_k0(ik0):
        p.akappa = k0_in[ik0]
        p.dkappadmag = 0.0
        p.amagkref = 0.0
        st.fup = get_fup_write(nu_sum, p.fm, p.akappa, p.amp_cutoff)

    def set_stress(istress):
        if not use_stress_from_params_file:
            stress_from_control(p, stress_in[istress])

    def h4_block(amag, rjb):
        """The statements at the head of the period loop: h4rjb2rrup, rrup, rmod."""
        h = f32(h4rjb2rrup_f(F32(rjb), F32(amag), case_h4, mech, m1, h1, m2, h2, c1, c2, c3))
        nu_sum.blank()
        nu_sum.write(" case_h4rjb2rrup, h4rjb2rrup = ")
        nu_sum.ld(case_h4, h)
        st.prepare(amag, rjb, h)

    def core(perosc, amag):
        nu_sum.write(" perosc, amag, rmod, stressc, akappa, fup = ")
        nu_sum.ld(perosc, amag, st.rmod, p.stressc, p.akappa, st.fup)
        st.point(perosc)

    mr.skip(1)  # the header line of the M, R file
    while True:
        try:  # read(nu_MRfile, *, iostat=istatus) amag, rjb: any failure, such as the end of the file, ends the loop
            amag, rjb = mr.read_list("ff")
        except (EOFError, ValueError):
            break

        if loop_order == "KST":
            for ik0 in range(nk0):
                set_k0(ik0)
                for istress in range(nstress):
                    set_stress(istress)
                    for ip in range(nper):
                        h4_block(amag, rjb)
                        core(per[ip], amag)
        elif loop_order == "KTS":
            for ik0 in range(nk0):
                set_k0(ik0)
                for ip in range(nper):
                    h4_block(amag, rjb)
                    for istress in range(nstress):
                        set_stress(istress)
                        core(per[ip], amag)
        elif loop_order == "SKT":
            for istress in range(nstress):
                set_stress(istress)
                for ik0 in range(nk0):
                    set_k0(ik0)
                    for ip in range(nper):
                        h4_block(amag, rjb)
                        core(per[ip], amag)
        elif loop_order == "STK":
            for istress in range(nstress):
                set_stress(istress)
                for ip in range(nper):
                    h4_block(amag, rjb)
                    for ik0 in range(nk0):
                        set_k0(ik0)
                        core(per[ip], amag)
        elif loop_order == "TKS":
            for ip in range(nper):
                h4_block(amag, rjb)
                for ik0 in range(nk0):
                    set_k0(ik0)
                    for istress in range(nstress):
                        set_stress(istress)
                        core(per[ip], amag)
        elif loop_order == "TSK":
            for ip in range(nper):
                h4_block(amag, rjb)
                for istress in range(nstress):
                    set_stress(istress)
                    for ik0 in range(nk0):
                        set_k0(ik0)
                        core(per[ip], amag)
        else:
            raise StopRun(f" Loop order string {loop_order} not valid; QUITTING")

    nu_sum.blank()
    nu_sum.write(ffmt("(a,1x,1pe10.3)", " Total elapsed time (sec): ", time.perf_counter() - t_begin))


def main(argv):
    name = argv[1] if len(argv) > 1 else "TSKfromLoop.MRfromFile.rv_drvr.ctl"
    try:
        run(name, ".")
    except StopRun as e:
        print(e)


if __name__ == "__main__":
    main(sys.argv)
