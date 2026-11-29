"""Write control files for the Fortran program reff and for crustal_amps_interpolate.

Files go to ../data/reff_runs (reff) and ../data/crustal_amps_runs (crustal_amps_interpolate).
reff_cases.list lists the reff cases ("name expect") where expect is ok, or stop for runs on which
the Fortran program stops without writing output files.
Run by build_standalone.sh. The pytest files read the same files.
"""

import os
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
SMSIM = Path(os.environ.get("SMSIM_FORTRAN_DIR") or Path(__file__).resolve().parents[3] / "05_boore_software" / "smsim")
RUNS = DATA / "reff_runs"
CRUNS = DATA / "crustal_amps_runs"

SEGS3 = ((1.0, -1.3, 0.0, 6.5), (70.0, 0.2, 0.0, 6.5), (140.0, -0.5, 0.0, 6.5))
Q_SHIPPED = (1.0, 1000.0, 0.0, 1.4242, 1.4242, 1.0, 893.0, 0.32, 3.7)
SITES_N = ((14.7, 2.5), (14.7, 160.0), (31.9, 0.0), (189.4, 0.0))


def ctl(name, version="02/17/09", amag=7.0, stress=140.0, lat=0.0, lon=0.0, strike=0.0, dip=90.0,
        h=0.0, ftype="R", fl=29.4, fw=9.0, dl=1.5, dw=1.5, sref=70.0, rref=1.0, segs=SEGS3,
        q=Q_SHIPPED, fq=10.0, flag=3, sites=SITES_N, move="N", sep=" "):
    j = sep.join
    L = ["!Control file for program reff", "! Revision of program involving a change in the "
         "control file on this date:", "   " + version, "!MW, Stress ", f"  {amag} {stress}",
         "!lat and lon of upper edge of fault", f"  {lat} {lon}  ", "!strike,dip, depth of fault",
         f"  {strike} {dip} {h}", "!fault type (S=strikeslip; R=reverse; N=normal; U=undifferentiated)",
         "! (Only used if Wells and Coppersmith is used to obtain FL and FW).", f"  {ftype}",
         "!fault length and width, dl, dw, stress_ref",
         f"  {fl} {fw} {dl} {dw} {sref} ! used for WC scaling", "|gsprd: r_ref, nsegs, (rlow, a_s, b_s, m_s)",
         f"    {rref}", f"    {len(segs)}"]
    L += ["      " + j(str(v) for v in s) for s in segs]
    L += ["!q: fr1, Qr1, s1, ft1, ft2, fr2, qr2, s2, c_q", "   " + j(str(v) for v in q), "!fq",
          f"   {fq}", "!Output file names stem", f"  reff_{name}",
          "!Number of Sites, coord flag (1=lat,long; 2=R,Az; 3=N,E)", f"   {len(sites)} {flag}",
          "!Coordinates of each site"]
    L += [" " + j(str(v) for v in s) for s in sites]
    L += ["!Move the sites to the midpoint and end of the surface projection ",
          "!of the upper edge of the fault if isitecoordflag = 3 and ", " " + move, "", "!second block",
          "   1 3", " 1.0 1.0"]
    return "\n".join(L) + "\n"


def reff_cases():
    c = {}
    c["wc_r"] = ctl("wc_r", amag=6.5, stress=100.0, fl=0.0, fw=0.0, dl=2.0, dw=2.0, ftype="R")
    c["wc_s"] = ctl("wc_s", amag=7.2, stress=140.0, fl=0.0, fw=0.0, dl=2.5, dw=1.0, ftype="S",
                    sref=70.0)
    c["wc_n"] = ctl("wc_n", amag=6.0, stress=70.0, fl=0.0, fw=0.0, dl=1.0, dw=1.0, ftype="N")
    c["wc_u"] = ctl("wc_u", amag=6.8, stress=200.0, fl=0.0, fw=0.0, dl=2.0, dw=2.0, ftype="U")
    c["wc_lower_s"] = ctl("wc_lower_s", amag=7.0, stress=140.0, fl=0.0, fw=0.0, ftype="s")
    c["wc_other"] = ctl("wc_other", amag=7.0, stress=140.0, fl=0.0, fw=0.0, ftype="Xyz")
    c["len_only"] = ctl("len_only", fl=40.0, fw=0.0, ftype="N", amag=7.1)
    c["wid_only"] = ctl("wid_only", fl=0.0, fw=12.0, ftype="R", amag=6.9)
    c["dl_big"] = ctl("dl_big", dl=100.0, dw=50.0)
    c["flag1_latlon"] = ctl("flag1_latlon", lat=34.0, lon=-118.0, strike=30.0, dip=45.0, h=5.0, flag=1,
                            sites=((34.3, -117.7), (33.8, -118.4), (34.0, -118.0), (35.0, -118.0),
                                   (34.0, -116.5), (33.0, -119.5)))
    c["flag1_move_y"] = ctl("flag1_move_y", lat=34.0, lon=-118.0, strike=0.0, dip=70.0, h=1.0, flag=1,
                            sites=((34.3, -117.7), (33.8, -118.4)), move="Y")
    c["flag2_raz"] = ctl("flag2_raz", lat=10.0, lon=20.0, strike=15.0, dip=60.0, h=2.0, flag=2,
                         sites=((5.0, 0.0), (5.0, 90.0), (20.0, 135.0), (50.0, 270.0), (100.0, 359.0)))
    c["flag2_move_y"] = ctl("flag2_move_y", flag=2, move="Y",
                            sites=((5.0, 0.0), (5.0, 90.0), (20.0, 135.0), (50.0, 270.0)))
    c["flag3_move_y"] = ctl("flag3_move_y", flag=3, move="Y",
                            sites=((0.0, 0.0), (0.0, 5.0), (5.0, 0.0), (2.5, 3.0), (40.0, 0.0)))
    c["flag3_move_lower_y"] = ctl("flag3_move_lower_y", flag=3, move="yes please",
                                  sites=((0.0, 0.0), (3.0, 4.0)))
    c["strike_dip"] = ctl("strike_dip", strike=40.0, dip=60.0, h=2.0, flag=3,
                          sites=((10.0, 10.0), (-5.0, 8.0), (-10.0, -10.0), (30.0, -3.0), (0.0, 0.0)))
    c["dip_low"] = ctl("dip_low", strike=100.0, dip=10.0, h=6.0, flag=3,
                       sites=((10.0, 10.0), (-5.0, 8.0), (-10.0, -10.0), (30.0, -3.0), (0.0, 20.0)))
    c["shallow_campbell"] = ctl("shallow_campbell", strike=0.0, dip=45.0, h=0.5, flag=3,
                                sites=((5.0, 20.0), (5.0, -10.0), (-3.0, 4.0)))
    c["q_mid"] = ctl("q_mid", q=(1.0, 600.0, 0.4, 2.0, 6.0, 3.0, 200.0, 0.8, 3.5), fq=3.0)
    c["q_zero_fq"] = ctl("q_zero_fq", fq=0.0)
    c["q_low_fq"] = ctl("q_low_fq", q=(1.0, 600.0, 0.4, 2.0, 6.0, 3.0, 200.0, 0.8, 3.5), fq=1.0)
    c["q_high_fq"] = ctl("q_high_fq", q=(1.0, 600.0, 0.4, 2.0, 6.0, 3.0, 200.0, 0.8, 3.5), fq=20.0)
    c["q_fr1"] = ctl("q_fr1", q=(0.5, 200.0, 0.2, 1.0, 2.0, 10.0, 800.0, 0.9, 3.7), fq=1.5)
    c["gsprd_1seg"] = ctl("gsprd_1seg", segs=((1.0, -1.0, 0.1, 6.0),), amag=6.0, stress=100.0)
    c["gsprd_2seg_bs"] = ctl("gsprd_2seg_bs", segs=((1.0, -1.1, 0.05, 6.5), (50.0, -0.5, 0.05, 6.5)),
                             amag=7.5, rref=1.0)
    c["gsprd_4seg"] = ctl("gsprd_4seg", segs=((1.0, -1.0, 0.0, 6.0), (30.0, -0.5, 0.1, 6.0),
                                              (80.0, 0.3, 0.0, 6.0), (200.0, -1.5, 0.0, 6.0)))
    c["rref_2"] = ctl("rref_2", rref=2.0)
    c["many_sites"] = ctl("many_sites", flag=2, sites=tuple((10.0 ** (k / 8.0), 45.0) for k in range(0, 20)))
    c["site_at_origin"] = ctl("site_at_origin", lat=34.0, lon=-118.0, flag=1,
                              sites=((34.0, -118.0), (34.0, -118.0001), (34.0001, -118.0)))
    c["lat_neg"] = ctl("lat_neg", lat=-20.0, lon=150.0, flag=1,
                       sites=((-20.2, 150.1), (-19.5, 149.0), (-21.0, 151.5)))
    c["lat60"] = ctl("lat60", lat=60.0, lon=10.0, flag=3, sites=((10.0, 10.0), (0.0, 30.0)))
    c["tiny_fault"] = ctl("tiny_fault", amag=4.0, stress=70.0, fl=0.0, fw=0.0, dl=0.5, dw=0.5,
                          flag=2, sites=((5.0, 0.0), (5.0, 90.0), (20.0, 45.0)))
    # a site closer to the fault than its subfaults: gsprd_q is not bracketed and Fortran pauses
    c["pause_unbracketed"] = ctl("pause_unbracketed", amag=4.0, stress=70.0, fl=0.0, fw=0.0, dl=0.5,
                                 dw=0.5, flag=2, sites=((1.0, 0.0), (1.0, 90.0), (5.0, 45.0)))
    c["big_nl"] = ctl("big_nl", dl=0.25, dw=0.4, flag=2, sites=((10.0, 30.0), (100.0, 200.0)))
    c["separators"] = ctl("separators", sep=",\t", sites=((14.7, 2.5), (31.9, 0.0)))
    c["bad_move_strike"] = ctl("bad_move_strike", strike=30.0, move="Y")
    c["bad_version"] = ctl("bad_version", version="02/17/10")
    return c


AMPS_A = """! test table A
! second header line
 7
 0.01 1.00
 0.1  1.20
 1.0  1.80
 3.0  2.40
 10.0 2.90
 30.0 3.30
 100.0 3.50
"""
AMPS_B = """!header only line
 4
 0.5 1.0
 2.0 4.0
 8.0 2.5
 20.0 5.0
"""


def crustal_ctl(table, vel_in, dens_in, vel_out, dens_out, flag, freqs, interp, out, version="02/10/15"):
    L = ["!Control file for crustal_amps_interpolate:", "!", "! Revision date", "   " + version,
         "!Files with site amps:", "  " + table, "!vel, dens used for input site amps",
         f"  {vel_in} {dens_in}", "!vel, dens for modified site amps", f"  {vel_out} {dens_out}",
         "!log-spaced (0) or individual (1)", f" {flag}", "!freqs", "  " + freqs,
         "!Type of interpolation:", f" {interp}", "!File with output:", "  " + out, ""]
    return "\n".join(L)


def main():
    RUNS.mkdir(parents=True, exist_ok=True)
    CRUNS.mkdir(parents=True, exist_ok=True)
    names = []
    for name, text in reff_cases().items():
        (RUNS / f"c_{name}.ctl").write_text(text, newline="\n")
        names.append((name, "stop" if name.startswith("bad_") else
                      "pause" if name.startswith("pause_") else "ok"))
    shutil.copy(SMSIM / "control_files" / "reff.ctl", RUNS / "c_shipped.ctl")
    names.append(("shipped", "ok"))
    (DATA / "reff_cases.list").write_text("".join(f"{n} {e}\n" for n, e in names), newline="\n")

    (CRUNS / "amps_a.txt").write_text(AMPS_A, newline="\n")
    (CRUNS / "amps_b.txt").write_text(AMPS_B, newline="\n")
    rows = [(10 ** (-2 + 4 * i / 29), 1.0 + 0.8 * (i / 29) ** 0.5 + 0.2 * (i % 3)) for i in range(30)]
    (CRUNS / "amps_c.txt").write_text("! generated table, 30 points\n 30\n" + "".join(
        f" {f:.6f} {a:.5f}\n" for f, a in rows), newline="\n")
    cases = []
    k = 0
    for table in ("amps_a.txt", "amps_b.txt", "amps_c.txt"):
        for interp in (1, 2, 3, 4):
            for flag, freqs in ((0, "50 0.005 100"), (0, "1 2.0 9.0"), (1, "7 0.5, 1.0, 2.0, 5.0, 10.0, 20.0 100.0"),
                                (1, "4 0.001 3.0 12.5 500.0")):
                k += 1
                name = f"ca_{k:02d}"
                vo, do = (3.7, 2.8) if k % 3 else (2.0, 2.6)
                (CRUNS / f"c_{name}.ctl").write_text(
                    crustal_ctl(table, 3.7, 2.8, vo, do, flag, freqs, interp, f"out_{name}.txt"),
                    newline="\n")
                cases.append((name, "ok"))
    # shipped control file with the shipped table (its frequency line is read as nfreqs, so it is not valid)
    (CRUNS / "c_ca_badinterp.ctl").write_text(
        crustal_ctl("amps_a.txt", 3.7, 2.8, 3.7, 2.8, 0, "5 0.1 10.0", 5, "out_ca_badinterp.txt"), newline="\n")
    cases.append(("ca_badinterp", "interp5"))
    (CRUNS / "c_ca_badfreq.ctl").write_text(
        crustal_ctl("amps_a.txt", 3.7, 2.8, 3.7, 2.8, 0, "5 -0.1 10.0", 4, "out_ca_badfreq.txt"), newline="\n")
    cases.append(("ca_badfreq", "stop"))
    (CRUNS / "c_ca_badver.ctl").write_text(
        crustal_ctl("amps_a.txt", 3.7, 2.8, 3.7, 2.8, 0, "5 0.1 10.0", 4, "out_ca_badver.txt", version="02/10/16"),
        newline="\n")
    cases.append(("ca_badver", "stop"))
    (DATA / "crustal_amps_cases.list").write_text("".join(f"{n} {e}\n" for n, e in cases), newline="\n")


if __name__ == "__main__":
    main()
