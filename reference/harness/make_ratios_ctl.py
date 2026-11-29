"""Writes the control files and hand-made column files for the ratios_of_loop_program_output tests.

ratios_ctl/loops/*.ctl   control files of the Fortran loop programs (tmrsk_loop_rv_drvr, tmrsk_loop_td_drvr,
                         fmrsk_loop_fas_drvr) that make the column files the ratios program reads
ratios_ctl/*.ctl         control files of ratios_of_loop_program_output
ratios_ctl/handmade/     column files written by hand for list-directed read edge cases
Run build_ratios.sh (it calls this script first).
"""
from pathlib import Path

H = Path(__file__).resolve().parent / "ratios_ctl"
GEO = "!! case h4rjb2rrup:\n2\n!! mech:\n1\n!! case 1 parameters:\n3.75  0.0\n 0.0 0.0 0.0\n 7.50  0.0\n"
PERGRP = "1\n!! compute pgv and pga also if log-spaced? (Y/N):\nY\n"


def rv(name, params, less, k0="2 0.01 0.04", stress="2 100.0 200.0", periods="3 0.2 1.0 3.0", mags="2 5.0 6.5",
       dists="2 10.0 50.0", order="SKTMR", geo=None):
    return f"""!! Control file for program tmrsk_loop_rv_drvr
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
{name}.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
{params}
!! Name of Output Column File:
{name}.col
!! Write a subset of usual output information:
{less}
!! Character tag:
tmrs
!! Fractional damping:
0.05
!! Order of loops:
{order}
!! log-spaced periods (0) or individual periods (1):
{PERGRP}!! periods:
{periods}
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
{mags}
!! k0 from params (-1), log (0), individual (1):
1
!! k0 line:
{k0}
!! log-spaced distances (0) or individual (1):
1
!! distances:
{dists}
{geo or GEO}!! stress from params (-1), log (0), individual (1):
1
!! stress line:
{stress}

Stop
"""


def td(name, params, periods="2 0.2 1.0", mags="1 5.5", dists="2 10.0 40.0", k0="2 0.01 0.04"):
    return f"""!! Control file for program tmrsk_loop_td_drvr
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
{name}.sum
!! Comment:
td test
!! Name of file with SMSIM input parameters:
{params}
!! Name of Output Column File:
{name}.col
!! Write a subset of usual output information:
Y
!! Character tag:
tmrs
!! Fractional damping:
0.05
!! log-spaced periods (0) or individual periods (1):
1
!! periods:
{periods}
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
{mags}
!! k0 from params (-1), log (0), individual (1):
1
!! k0 line:
{k0}
!! log-spaced distances (0) or individual (1):
1
!! distances:
{dists}
{GEO}!! stress from params (-1), log (0), individual (1):
1
!! stress line:
2 100.0 200.0

Stop
"""


def fas(name, params, freqs="5 0.01, 0.1, 0.2, 1.0, 2.0", k0="2 0.01 0.04", mags="2 5.0 6.5"):
    return f"""!! Control file for program fmrsk_loop_fas_drvr
!! Revision date of the control file:
   01/24/21
!! Name of Summary File:
{name}.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
{params}
!! Name of Output Column File:
{name}.col
!! Character tag:
 fmrs
!! Are the predictor variables frequencies? (Y/N):
Y
!! log-spaced predictor variables (0) or individual (1):
1
!! predictor variables:
{freqs}
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
{mags}
!! k0 from params (-1), log (0), individual (1):
1
!! k0 line:
{k0}
!! log-spaced distances (0) or individual (1):
1
!! distances:
2 10.0 50.0
!! case h4rjb2rrup:
2
!! case 1 parameters:
3.75  0.0
 0.0 0.0 0.0
 7.50  0.0
!! stress from params (-1), log (0), individual (1):
1
!! stress line:
2 100.0 200.0

Stop
"""


PGA = "6 -1.0 0.0 0.2 1.0 -2.0 -3.0"
loops = {
    "rv_less_a": ("rv", rv("rv_less_a", "ena.params", "Y")),
    "rv_less_b": ("rv", rv("rv_less_b", "ena.params", "Y", k0="2 0.02 0.03", stress="2 80.0 120.0")),
    "rv_full_a": ("rv", rv("rv_full_a", "ena.params", "N")),
    "rv_full_b": ("rv", rv("rv_full_b", "ena.params", "N", k0="2 0.02 0.03", stress="2 80.0 120.0")),
    "rv_pga_a": ("rv", rv("rv_pga_a", "ena.params", "Y", periods=PGA, mags="1 6.0", dists="1 20.0", k0="1 0.01",
                          stress="1 100.0")),
    "rv_pga_b": ("rv", rv("rv_pga_b", "ena.params", "Y", periods=PGA, mags="1 6.0", dists="1 20.0", k0="1 0.02",
                          stress="1 100.0")),
    "rv_per_other": ("rv", rv("rv_per_other", "ena.params", "Y", periods="3 0.2 1.05 3.0", k0="1 0.01",
                              stress="1 100.0", mags="1 5.0", dists="1 10.0")),
    "rv_mag_other": ("rv", rv("rv_mag_other", "ena.params", "Y", k0="1 0.01", stress="1 100.0", mags="2 5.0 6.6",
                              dists="1 10.0")),
    "rv_dist_other": ("rv", rv("rv_dist_other", "ena.params", "Y", k0="1 0.01", stress="1 100.0", mags="1 5.0",
                               dists="1 10.5")),
    "rv_short": ("rv", rv("rv_short", "ena.params", "Y", k0="1 0.01", stress="1 100.0", mags="1 5.0",
                          dists="1 10.0")),
    "rv_short_b": ("rv", rv("rv_short_b", "ena.params", "Y", k0="1 0.01", stress="1 100.0", mags="1 5.0",
                            dists="2 10.0 50.0")),
    "rv_less_h": ("rv", rv("rv_less_h", "ena.params", "Y", k0="2 0.02 0.03", stress="2 80.0 120.0",
                           geo="!! case h4rjb2rrup:\n1\n!! mech:\n1\n!! case 1 parameters:\n6.0 5.0 0.5 0.1 0.01 7.0 1.0\n")),
    "td_a": ("td", td("td_a", "ena_td5.params")),
    "td_b": ("td", td("td_b", "ena_td5.params", k0="2 0.02 0.03")),
    "fas_a": ("fas", fas("fas_a", "ofr.params")),
    "fas_b": ("fas", fas("fas_b", "ofr.params", k0="2 0.02 0.03")),
    "fas_zero_a": ("fas", fas("fas_zero_a", "ofr.params", freqs="3 0.0 1.0 2.0", k0="1 0.01", mags="1 5.0")),
}
(H / "loops").mkdir(parents=True, exist_ok=True)
for n, (_, t) in loops.items():
    (H / "loops" / f"{n}.ctl").write_text(t, newline="\n")
(H / "loops" / "programs.txt").write_text("\n".join(f"{n} {p}" for n, (p, _) in loops.items()) + "\n", newline="\n")


def ratios(name, f1, f2, prog, skip="3 3", cols="14 13 14 13", eps="0.001", date="03/03/16", out=None, sumf=None):
    return f"""!! Control file for program RATIOS_OF_LOOP_PROGRAM_OUTPUT
!! Revision date:
   {date}
!! Name of summary file:
{sumf or name + '.sum'}
!! Name of output file:
{out or name + '.out'}
!! Relative accuracy of period to be equal (dPer/Per):
{eps}
!! Output from which program?
{prog}
!! Lines to skip in files 1 and 2:
{skip}
!! ncols2read and ncol4gmim for files 1 and 2:
{cols}
!! List of smsim files:
{f1}
{f2}
"""


R = {
    "r_rv_less": ratios("r_rv_less", "rv_less_a.col", "rv_less_b.col", 1),
    "r_rv_less_cgs": ratios("r_rv_less_cgs", "rv_less_a.col", "rv_less_b.col", 1, cols="14 14 14 14"),
    "r_rv_mixed_cols": ratios("r_rv_mixed_cols", "rv_less_a.col", "rv_less_b.col", 1, cols="14 14 14 13"),
    "r_rv_full": ratios("r_rv_full", "rv_full_a.col", "rv_full_b.col", 1),
    "r_rv_full_vs_less": ratios("r_rv_full_vs_less", "rv_full_a.col", "rv_less_a.col", 1),
    "r_rv_pga": ratios("r_rv_pga", "rv_pga_a.col", "rv_pga_b.col", 1),
    "r_rv_pga_self": ratios("r_rv_pga_self", "rv_pga_a.col", "rv_pga_a.col", 1),
    "r_td": ratios("r_td", "td_a.col", "td_b.col", 2),
    "r_fas_d": ratios("r_fas_d", "fas_a.col", "fas_b.col", 3, cols="13 12 13 12"),
    "r_fas_a": ratios("r_fas_a", "fas_a.col", "fas_b.col", 3, cols="13 13 13 13"),
    "r_fas_zero": ratios("r_fas_zero", "fas_zero_a.col", "fas_zero_a.col", 3, cols="13 12 13 13"),
    "r_per_mismatch": ratios("r_per_mismatch", "rv_less_a.col", "rv_per_other.col", 1),
    "r_per_loose": ratios("r_per_loose", "rv_less_a.col", "rv_per_other.col", 1, eps="0.1"),
    "r_m_mismatch": ratios("r_m_mismatch", "rv_less_a.col", "rv_mag_other.col", 1),
    "r_rjb_mismatch": ratios("r_rjb_mismatch", "rv_short.col", "rv_dist_other.col", 1),
    "r_rps_mismatch": ratios("r_rps_mismatch", "rv_less_a.col", "rv_less_h.col", 1),
    "r_f1_short": ratios("r_f1_short", "rv_short.col", "rv_less_a.col", 1),
    "r_f2_short": ratios("r_f2_short", "rv_less_a.col", "rv_short.col", 1),
    "r_f2_short_b": ratios("r_f2_short_b", "rv_short_b.col", "rv_short.col", 1),
    "r_badprog": ratios("r_badprog", "rv_less_a.col", "rv_less_b.col", 7),
    "r_prog0": ratios("r_prog0", "rv_less_a.col", "rv_less_b.col", 0),
    "r_baddate": ratios("r_baddate", "rv_less_a.col", "rv_less_b.col", 1, date="03/03/15"),
    "r_skip0": ratios("r_skip0", "rv_less_a.col", "rv_less_b.col", 1, skip="0 0"),
    "r_skip_diff": ratios("r_skip_diff", "rv_less_a.col", "hm_skip2.col", 1, skip="3 2"),
    "r_skip_more": ratios("r_skip_more", "rv_less_a.col", "rv_less_b.col", 1, skip="4 4"),
    "r_skip_neg": ratios("r_skip_neg", "rv_less_a.col", "rv_less_b.col", 1, skip="-2 -1"),
    "r_nofile1": ratios("r_nofile1", "missing_file1.col", "rv_less_b.col", 1),
    "r_nofile2": ratios("r_nofile2", "rv_less_a.col", "missing_file2.col", 1),
    "r_hm_edge": ratios("r_hm_edge", "hm_edge1.col", "hm_edge2.col", 1, skip="1 1", cols="14 13 14 14"),
    "r_hm_fas": ratios("r_hm_fas", "hm_fas1.col", "hm_fas2.col", 3, skip="1 1", cols="13 12 13 13"),
    "r_hm_badtoken": ratios("r_hm_badtoken", "hm_bad1.col", "hm_bad1.col", 1, skip="1 1"),
    "r_cols0": ratios("r_cols0", "rv_short.col", "rv_short.col", 1, cols="0 13 0 13"),
    "r_few_cols": ratios("r_few_cols", "rv_less_a.col", "rv_less_b.col", 1, cols="12 12 12 12"),
    "r_td_cols14": ratios("r_td_cols14", "td_a.col", "td_b.col", 2, cols="14 14 14 14"),
}
for n, t in R.items():
    (H / f"{n}.ctl").write_text(t, newline="\n")

HM = H / "handmade"
HM.mkdir(exist_ok=True)
hdr = "header line\n"
rows1 = [
    "0.050 2.00000E-01 5.00000E+00 6.000 10.00 5.00 11.18 5.613 12.51 0.0100 1 80.00 3.0E+00 4.0E+00",
    "0.050, 2.0E-01, 5.0E+00, 6.000, 10.00, 5.00, 11.18, 5.613, 12.51, 0.0100, 1, 80.00, 3.0E+00, -4.0E+00",
    "0.050 2.0D-01 5.0 6.0 10.0 5.0 11.18 5.613 12.51 0.0100 1.9 80.00",
    "3.0 5.0",
    "0.050 -1.0 -1.0 6.000 10.00 5.00 11.18 5.613 12.51 0.0100 1 80.00 1.0 0.0",
    "0.050 0.0 999.99 6.000 10.00 5.00 11.18 5.613 12.51 0.0100 1 80.00 NaN 2.0",
    "0.050 0.0 999.99 6.000 10.00 5.00 11.18 5.613 12.51 0.0100 123 80.00 2.0 0.0",
    "0.050 2 5 6 10 5 11.18 5.613 12.51 0.0100 1 80.00 2*3.0",
    "0.050 2 5 6 10 5 11.18 5.613 12.51 0.0100 1 80.00 -2.0 2.0",
    "0.050 2 5 6 10 5 11.18 5.613 12.51 0.0100 1 80.00 3.0 2.0",
]
rows2 = [
    "0.050 2.00000E-01 5.00000E+00 6.000 10.00 5.00 11.18 5.613 12.51 0.0100 1 80.00 6.0E+00 2.0E+00",
    "0.050 2.00000E-01 5.00000E+00 6.000 10.00 5.00 11.18 5.613 12.51 0.0100 1 80.00 6.0E+00 2.0E+00",
    "0.050 2.0E-01 5.0 6.0 10.0 5.0 11.18 5.613 12.51 0.0100 1 80.00\n6.0 2.0",
    "0.050 -1.0 -1.0 6.000 10.00 5.00 11.18 5.613 12.51 0.0100 1 80.00 1.0 0.0",
    "0.050 0.0 999.99 6.000 10.00 5.00 11.18 5.613 12.51 0.0100 1 80.00 1.0 1.0",
    "0.050 0.0 999.99 6.000 10.00 5.00 11.18 5.613 12.51 0.0100 1 80.00 1.0 -5.0",
    "0.050 2 5 6 10 5 11.18 5.613 12.51 0.0100 1 80.00 1.0 1.0e-30",
    "0.050 2 5 6 10 5 11.18 5.613 12.51 0.0100 1 80.00 1.0 1.0E+30",
    "0.050 2 5 6 10 5 11.18 5.613 12.51 0.0100 1 80.00 1.0 2.0",
    "0.050 2 5 6 10 5 11.18 5.613 12.51 0.0100 1 80.00 1.0 2.0",
]
(HM / "hm_edge1.col").write_text(hdr + "\n".join(rows1) + "\n", newline="\n")
(HM / "hm_edge2.col").write_text(hdr + "\n".join(rows2) + "\n", newline="\n")
(HM / "hm_bad1.col").write_text(hdr + rows1[0] + "\n" + "0.050 x 5.0 6.0\n" + rows1[0] + "\n", newline="\n")
fas = ["  1.0E-02  1.0E+02 5.000 10.000 6.96 12.186 0.00 12.186 0.0100 1 1.0E+02 1.0 2.0",
       "  1.0E-01  1.0E+01 5.000 10.000 6.96 12.186 0.00 12.186 0.0100 1 1.0E+02 2.0 0.5",
       "  0.0E+00  1.0E+02 5.000 10.000 6.96 12.186 0.00 12.186 0.0100 1 1.0E+02 2.0 / ",
       "  2.0E+00  5.0E-01 5.000 10.000 6.96 12.186 0.00 12.186 0.0100 1 1.0E+02 2.0 0.5",
       "  2.0E+00  5.0E-01 5.000 10.000 6.96 12.186 0.00 12.186 0.0100 1 1.0E+02,, 0.5 0.5 3.0"]
(HM / "hm_fas1.col").write_text(hdr + "\n".join(fas) + "\n", newline="\n")
(HM / "hm_fas2.col").write_text(
    hdr + "\n".join(fas[:2] + [fas[2].replace("/", "7.0"), fas[3], fas[4]]) + "\n", newline="\n")
