"""Write an instrumented copy of the random-vibration Fortran that dumps every integrand value and integration step.

The original sources are only read. The copies go to build/rv_trace/ (gm_rv_drvr.for, unchanged, and a patched
smsim_subs_for_rv_programs.for). The patched routines write to unit 91 (file rvtrace.txt in the run folder):

    S  per call of amom_rv: the COMMON values that fix the integrand (fa, fb, am0, stress, freq_indep_factor, rmod,
       iaorins, idva, fosc, f_ff, const, gsprd, amag)
    M  amom_rv entry: imom, fup, eps_int
    D  derivs: imom, f, then every factor of spect_amp (buttrlcf, high_cut_filter, spect_shape, crustal_amp_factor,
       dimin, gsprd_freq, harmoscf), the spectrum a, and dydf(1) = a*a*w**imom
    O  odeint, before rkqs: step number, x, h, y, dydx
    E  rkqs, each try: h, errmax, yerr, ytemp
    Q  odeint, after rkqs: hdid, hnext, x, y
    R  amom_rv result: result(1), amom_rv, nok, nbad

REAL values are written with es17.9e3, which round-trips float32.
Usage: python make_rv_trace.py <ctl name> (default logsp)   -> build/rv_trace/<ctl name>/rvtrace.txt and the compact
reference/data/rv_trace_<ctl name>.txt that python/tests/test_rv_trace.py compares.
"""

import os
import shutil
import struct
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = Path(os.environ.get("SMSIM_FORTRAN_DIR") or Path(__file__).resolve().parents[3] / "05_boore_software" / "smsim") / "source_code"
OUT = HERE / "build" / "rv_trace"
GF = os.path.dirname(os.environ.get("GFORTRAN") or shutil.which("gfortran") or "")

R = "es17.9e3"


def patch(text):
    def rep(old, new, count=1):
        nonlocal text
        assert text.count(old) == count, (old, text.count(old))
        text = text.replace(old, new)

    # derivs
    rep("""      real y(nmax), dydf(nmax)

      include 'smsim.fi'

      f = freq""", """      real y(nmax), dydf(nmax)
      integer interp_type

      include 'smsim.fi'

      f = freq""")
    rep("""        dydf(1)=a*a*w**imom
      end if
""", f"""        dydf(1)=a*a*w**imom
      end if
      interp_type = 2
      gsf = 1.0
      if (i_gsprd_option > 0 .and. i_gsprd_option < 6 ) then
        gsf = gsprd_freq(f, rmod, r_ref, i_gsprd_option,
     :      r1_dmb_gsprd,
     :      pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf, pgsprd_r_gt_r1,
     :      ft1_dmb_gsprd, ft2_dmb_gsprd)
      end if
      hosc = 1.0
      if (iaorins == 2) hosc = harmoscf( f, fosc, damp, idva )
      write(91,'(a,i2,10({R},1x))') 'D', imom, f,
     :   buttrlcf(f, fcut, norder), high_cut_filter(f),
     :   spect_shape(f, fa, fb, pf_a, pd_a,  pf_b, pd_b,
     :      am0b_m0, numsource),
     :   crustal_amp_factor(f, namps, famp, amp, interp_type),
     :   dimin(f), gsf, hosc, a, dydf(1)
""")
    # amom_rv
    rep("      real result(1)\n", "      real result(1)\n      logical op91\n")
    rep("""      result(1) = 0.0
!DEBUG
!      write(*,*) ' Within amom_rv, before call to odeint: '//""", f"""      result(1) = 0.0
      inquire(unit=91, opened=op91)
      if (.not. op91) open(91, file='rvtrace.txt')
      write(91,'(a,1x,i2,1x,6({R},1x),2(i3,1x),5({R},1x))') 'S', i,
     :  fa, fb, am0, stress, freq_indep_factor, rmod, iaorins, idva,
     :  fosc, f_ff, const, gsprd, amag
      write(91,'(a,1x,i2,1x,2({R},1x))') 'M', i, fup, eps_int
!DEBUG
!      write(*,*) ' Within amom_rv, before call to odeint: '//""")
    rep("""      amom_rv = 2.0 * result(1)""", f"""      amom_rv = 2.0 * result(1)
      write(91,'(a,1x,i2,1x,2({R},1x),2(i6,1x))') 'R', i, result(1),
     :   amom_rv, nok, nbad""")
    # odeint
    rep("""        call rkqs(y,dydx,nvar,x,h,eps,yscal,hdid,hnext,derivs)
        if(hdid.eq.h)then""", f"""        write(91,'(a,1x,i6,1x,4({R},1x))') 'O', nstp, x, h, y(1),
     :     dydx(1)
        call rkqs(y,dydx,nvar,x,h,eps,yscal,hdid,hnext,derivs)
        write(91,'(a,1x,4({R},1x))') 'Q', hdid, hnext, x, y(1)
        if(hdid.eq.h)then""")
    # rkqs (the odeint copy in this file)
    rep("""      errmax=errmax/eps
      if(errmax.gt.1.)then
        htemp=SAFETY""", f"""      errmax=errmax/eps
      write(91,'(a,1x,4({R},1x))') 'E', h, errmax, yerr(1), ytemp(1)
      if(errmax.gt.1.)then
        htemp=SAFETY""")
    return text


def f32(text):
    """The REAL value of a number written with es17.9e3, as a float."""
    return struct.unpack("f", struct.pack("f", float(text)))[0]


def compact(trace, out):
    """Reduce a trace to what tests/test_rv_trace.py compares: per moment integral the S and M lines, the number of
    derivs calls, the exact sums (float.hex) of the spectrum and integrand values over all calls, and every accepted step."""
    blocks, cur = [], None
    for ln in open(trace):
        t = ln.split()
        if t[0] == "S":
            cur = {"S": t[2:], "i": t[1], "M": None, "nd": 0, "suma": 0.0, "sumd": 0.0, "Q": [], "R": None}
            blocks.append(cur)
        elif t[0] == "M":
            cur["M"] = t[2:]
        elif t[0] == "D":
            cur["nd"] += 1
            cur["suma"] += f32(t[-2])
            cur["sumd"] += f32(t[-1])
        elif t[0] == "Q":
            cur["Q"].append(t[1:])
        elif t[0] == "R":
            cur["R"] = t[2:4]
    nl = chr(10)
    with open(out, "w") as fh:
        fh.write("# per moment integral of gm_rv_drvr: S (fa fb am0 stress freq_indep_factor rmod iaorins idva fosc f_ff const gsprd amag)," + nl)
        fh.write("# M (fup eps_int), nd (derivs calls), suma and sumd (sums of A and of dydf over the calls, float.hex), Q (hdid hnext x y" + nl)
        fh.write("# of each accepted step) and R (result(1) amom_rv). REAL values as written by es17.9e3." + nl)
        for k, b in enumerate(blocks):
            fh.write(f"I {k} {b['i']} nd {b['nd']} nq {len(b['Q'])} suma {b['suma'].hex()} sumd {b['sumd'].hex()}" + nl)
            fh.write("S " + " ".join(b["S"]) + nl)
            fh.write("M " + " ".join(b["M"]) + nl)
            for q in b["Q"]:
                fh.write("Q " + " ".join(q) + nl)
            fh.write("R " + " ".join(b["R"]) + nl)


def main():
    name = sys.argv[1] if len(sys.argv) > 1 else "logsp"
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "gm_rv_drvr.for").write_text((SRC / "gm_rv_drvr.for").read_text(errors="replace"))
    (OUT / "smsim_subs_for_rv_programs.for").write_text(
        patch((SRC / "smsim_subs_for_rv_programs.for").read_text(errors="replace")))
    exe = OUT / "gm_rv_drvr_trace.exe"
    env = {"PATH": GF + ";" + __import__("os").environ["PATH"]}
    # gfortran runs from the repository folder with relative paths (it stores them in the executable); the original sources
    # are the copies that env.sh makes in build/smsim_src (run a build script of this folder once to make them)
    repo = HERE.parents[1]
    rel = lambda p: Path(p).relative_to(repo).as_posix()
    mirror = HERE / "build" / "smsim_src"
    if not mirror.is_dir():
        sys.exit(f"{mirror} is missing: run a build script of this folder first (for example bash build_get_params_variants.sh)")
    subprocess.run(["gfortran", "-O0", "-ffixed-line-length-none", "-std=legacy", "-w", f"-I{rel(OUT)}", f"-I{rel(mirror)}", "-o", rel(exe),
                    rel(OUT / "gm_rv_drvr.for")], check=True, cwd=repo, env={**__import__("os").environ, **env})
    run = OUT / name
    run.mkdir(exist_ok=True)
    # the control files name ena.v2.test.params: ena_abs_pars.params with the pars files named without a folder, plus the pars files
    inp = HERE.parent / "data" / "smsim_inputs" / "run_ena"
    (run / "ena.v2.test.params").write_text(
        (HERE.parent / "data" / "ena_abs_pars.params").read_text().replace("../data/smsim_inputs/run_ena/", ""), newline="\n")
    for f in inp.glob("*.pars"):
        shutil.copy(f, run / f.name)
    ctl = HERE / "gm_rv_drvr_ctl" / f"{name}.ctl"
    with open(ctl) as fi, open(run / "screen.txt", "w") as fo:
        subprocess.run([str(exe)], stdin=fi, stdout=fo, cwd=run, check=True, env={**__import__("os").environ, **env})
    print("trace:", (run / "rvtrace.txt").relative_to(HERE.parents[1]).as_posix())
    out = HERE.parent / "data" / f"rv_trace_{name}.txt"
    compact(run / "rvtrace.txt", out)
    print("compact trace:", out.relative_to(HERE.parents[1]).as_posix())


if __name__ == "__main__":
    main()
