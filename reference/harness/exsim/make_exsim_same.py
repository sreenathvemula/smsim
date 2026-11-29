"""Write test_exsim_same.for from test_ff_subs.for (the driver of the identical routines of ff_subprograms.for).

The routines zbrent, dist_3df, find_h, km2deg_f, deg2km_f, yintrf, locate, locate_d and gsprd_f are textually the same
in ff_subprograms.for and exsim_dmb_included_subprograms.for (diff_exsim.py), so the driver of the first file runs
on the second after three changes: the include line, the output folder, and the removal of the parts that use
q_f, gsprd_q_f and gsprd_q_avg_f (they are not in the EXSIM file). New sections test trim_c, upstr, skip,
skipcmnt, get_lun, ran1, gasdev, avg_std, time_diff and buttrlcf (see part_exsim_same_extra.for, appended).
"""
import re
from pathlib import Path

H = Path(__file__).resolve().parent
src = (H.parent / "test_ff_subs.for").read_text()
extra = (H / "part_exsim_same_extra.for").read_text()

NL = chr(10)
HEADER = [
    "! Driver for the routines of exsim_dmb_included_subprograms.for that the diff shows identical to ff_subprograms.for or",
    "! to the SMSIM sources (made by make_exsim_same.py from test_ff_subs.for and part_exsim_same_extra.for).",
    "! Usage: test_exsim_same.exe <case>; one process per case (run_exsim_same.sh); numbers to ../../data/exsim/same_<case>.txt.",
    "!   main  locate, locate_d, zbrent, find_h, km2deg_f, deg2km_f, yintrf, gsprd_f",
    "!   d3df  dist_3df;  zb_iter, zb_stop  zbrent messages;  findh_nan  find_h with NaN",
    "!   extra trim_c, upstr, skip, skipcmnt, get_lun, ran1, gasdev, avg_std, time_diff, buttrlcf",
]
head_end = src.index("      program test_ff_subs")
src = NL.join(HEADER) + NL + src[head_end:]

src = src.replace("test_ff_subs", "test_exsim_same")
src = src.replace("fn = '../data/ff_rv/ff_' // trim(c) // '.txt'", "fn = '../../data/exsim/same_' // trim(c) // '.txt'")
src = src.replace("        call t_q_f" + NL, "").replace("        call t_zbrent_gsprd" + NL, "")
src = src.replace("      case ('d3df')", "      case ('extra')" + NL + "        call t_extra" + NL + "      case ('d3df')")


def drop(text, name):
    m = re.search(r"^      subroutine " + name + r"\b.*?^      end" + NL, text, re.S | re.M)
    return text[:m.start()] + text[m.end():]


src = drop(src, "t_q_f")
src = drop(src, "t_zbrent_gsprd")
src = src.replace("          dummy = gsprd_q_f_setup(1.0, nseg, rlow, a_s, b_s, m_s," + NL
                  + "     :                          mags(im), 1000.0, 3.7, 10.0)" + NL
                  + "          dummy = gsprd_q_avg_f_setup(1.0, nseg, rlow, a_s, b_s, m_s," + NL
                  + "     :                          mags(im), 893.0, 3.5, 2.5, 0.01)" + NL, "")
src = src.replace("            g2 = gsprd_q_f(r)" + NL + "            g3 = gsprd_q_avg_f(r)" + NL
                  + "            write(40,'(a,2i2,4(1x,es17.9e3))') 'GSPRD', ic, im, r, g1," + NL
                  + "     :         g2, g3",
                  "            write(40,'(a,2i2,2(1x,es17.9e3))') 'GSPRD', ic, im, r, g1")
src = src.replace("          dummy = gsprd_q_f_deallocate()" + NL + "          dummy = gsprd_q_avg_f_deallocate()" + NL, "")
src = src.replace("      include 'ff_locate_only.for'" + NL + "      include 'ff_subprograms.for'" + NL,
                  extra + NL + "      include 'exsim_dmb_included_subprograms.for'" + NL)
code = [ln for ln in src.split(NL) if not ln.lstrip().startswith("!") and not ln.startswith("c")]
assert not [ln for ln in code if "q_f" in ln.replace("q_func", "")], [ln for ln in code if "q_f" in ln]
(H / "test_exsim_same.for").write_text(src)
print("written")
