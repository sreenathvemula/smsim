"""Write params-file variants for test_exsim_params.for into reference/data/exsim/variants/.

Each variant changes the base params file (a copy of Boore's sample) so that every branch of
getInputParameters, getAmps and writePar runs at least once. Writes test_exsim_params.cases
(one label per line). The folder variants/ also holds the files the params files name: the crustal
and site amplification files (several forms) and slip weight files, so that the Fortran driver and the
Python test run with that folder as the working folder.
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent.parent / "data" / "exsim" / "variants"
OUT.mkdir(parents=True, exist_ok=True)

BASE = dict(
    version="   08/16/24",
    title="  Runs for comparing EXSIM and SMSIM ",
    rho_line="    2.8 3.7 0.707 0.55 2.0",
    gsprd=["    1.0", "    3", "      1.0 -1.3 0.0 6.5", "     70.0 +0.2 0.0 6.5", "    140.0 -0.5 0.0 6.5"],
    q="   1.0 1000.0 0.0 1.4242 1.4242 1.0 893.0 0.32 3.7   ",
    dur=["    4", "    0.0 0.0", "   10.0 0.0", "   70.0 9.6", "  130.0 7.8", "  0.04"],
    site_dim="    0.0 0.005 0.0 6.0",
    lowcut=" 0.05 8",
    window="    1 0.05 0.2 0.05 2.12 2.0",
    timing=" 50.0 20.0 0.002 309.0 5             \t",
    ms="  7.0 140.0    \t",
    latlon="  0.0 0.0  !use when only care about sites around a fault in a cartesian world",
    strike="  0.0 50.0 2.0            \t",
    ftype="  R                               ",
    fault="  0  0  1.5 1.5 70.0 !fault length and width, dl, dw, stress_ref",
    vrup="  0.8              ",
    hypo=" -1.0 -1.0 -2  ! Two random hypocenters                         ",
    rise=" 2",
    dyn="  1   50.0                  \t",
    scalef="  2                               ",
    slipw="  -1                       \t",
    slipf="  slip_weights.txt",
    papa="  0   1.0  90.0  4.0  10.\t\t",
    crust="  crustal_amps_sample.txt",
    site="  site_amps_sample.txt",
    fas_avg="  3                               ",
    psa_sims="  1                               ",
    psa_hypos="  2                               ",
    wsite=" Y",
    stem=" Sites_on_radial_line_from_midpoint",
    damp=" 5.0",
    nfreq="  100 0.1   99.               \t",
    nfout=" 4 ",
    fout=" -1.0 99.0 0.5 5.0",
    coordflag="  2                      \t",
    move=" Y",
    sites=["  1              45", "  100            45", " stop", " 1000 45"],
)


def build(**kw):
    d = dict(BASE)
    d.update(kw)
    L = []
    c = L.append
    c("!Parameter file for program exsim_dmb")
    c("! Revision of program involving a change in the control file on this date:")
    c(d["version"])
    c("!")
    c("!Title")
    c(d["title"])
    c("!rho, beta, prtitn, radpat, fs:")
    c(d["rho_line"])
    c("!gsprd: r_ref, nsegs, (rlow(i), a_s, b_s, m_s(i))")
    L.extend(d["gsprd"])
    c("!q: fr1, Qr1, s1, ft1, ft2, fr2, qr2, s2, c_q")
    c(d["q"])
    c("!path duration (ndur_hinges, ")
    c("! (rdur(i), dur(i), i = 1, ndur_hinges), durslope)")
    L.extend(d["dur"])
    c("!site diminution parameters: fmax, kappa_0, dkappadmag, amagkref")
    c(d["site_dim"])
    c("!low-cut filter corner, nslope")
    c(d["lowcut"])
    c("!window params")
    c(d["window"])
    c("!tpadl, tpadt, dt, seed, nsims")
    c(d["timing"])
    c("!M, Stress")
    c(d["ms"])
    c("!lat and lon of corner on upper edge of fault")
    c(d["latlon"])
    c("!strike,dip, depth of corner on upper edge of fault: ")
    c(d["strike"])
    c("!fault type")
    c(d["ftype"])
    c("!fault length and width, dl, dw, stress_ref")
    c(d["fault"])
    c("!vrup/beta ")
    c(d["vrup"])
    c("!hypo location information")
    c(d["hypo"])
    c("!Enter type of risetime (1=original, 2=1/f0)")
    c(d["rise"])
    c("!DynamicFlag (0=no), PulsingPercent")
    c(d["dyn"])
    c("!iflagscalefactor")
    c(d["scalef"])
    c("!islipweight")
    c(d["slipw"])
    c("! Text file containing matrix of slip weights")
    c(d["slipf"])
    c("!deterministic flag (0=no deterministic pulse),gama,nu,t0, impulse peak")
    c(d["papa"])
    c("!Name of crustal amplification file:")
    c(d["crust"])
    c("!Name of site amplification file:")
    c(d["site"])
    c("!iflagfas_avg")
    c(d["fas_avg"])
    c("!iflagpsa_avg_over_sims")
    c(d["psa_sims"])
    c("!iflagpsa_avg_over_hypos")
    c(d["psa_hypos"])
    c("!Write acc, psa, husid files for each site?")
    c(d["wsite"])
    c("!Output file names stem:")
    c(d["stem"])
    c("! %damping of response spectra")
    c(d["damp"])
    c("!# of f and Min and Max F for response spectra")
    c(d["nfreq"])
    c("!no. of frequencies for summary output (10 max):")
    c(d["nfout"])
    c("!frequency (-1.0, 99.0 for pgv, pga):")
    c(d["fout"])
    c("!Site coord flag (1=lat,long; 2=R,Az; 3=N,E)")
    c(d["coordflag"])
    c("!Special purpose: site locations relative to midpoint or far end of a fault with a strike of 0.0.")
    c(d["move"])
    c("!Coordinates of each site (siteLocation(1), siteLocation(2)):")
    L.extend(d["sites"])
    return "\n".join(L) + "\n"


LONG30 = "crustal_amps_name_30_chars.txt"  # exactly 30 characters
LONGER = "crustal_amps_name_longer_than_30_chars.txt"  # cut to 30 characters: "crustal_amps_name_longer_than_3"
CRUST = "5                ! nfrequencies\n    0.5    1.0   ! frequency, amplification\n    1.0    1.13  !\n    2.0    1.22  !\n    5.0    1.36  \n   10.0    1.41\n"
SITE1 = "1              ! nfrequencies\n1.0000    1.00 ! frequency, amplification\n"
SITE3 = "3\n0.5 1.0 comment\n 2.0, 1.5\n20.0 0.8\n"

VARIANTS = {
    "base": {},
    # fault geometry
    "wc_strike_slip": dict(ftype=" s", fault=" 0 0 2.0 2.0 70.0", ms=" 6.5 100.0"),
    "wc_normal": dict(ftype=" N  ", fault=" 0 0 2.0 2.0 70.0", ms=" 6.0 60.0"),
    "wc_undifferentiated": dict(ftype=" U", fault=" 0 0 2.0 2.0 70.0", ms=" 7.2 70.0"),
    "wc_other_letter": dict(ftype=" xyz", fault=" 0 0 2.0 2.0 70.0", ms=" 5.5 70.0"),
    "wc_blank_type": dict(ftype=" ", fault=" 0 0 2.0 2.0 70.0", ms=" 5.5 70.0"),
    "wc_length_only": dict(fault=" 0 12.0 2.0 2.0 70.0"),
    "wc_width_only": dict(fault=" 30.0 0 2.0 2.0 70.0"),
    "given_length_width": dict(fault=" 30.0 12.0 3.0 2.0 70.0"),
    "dl_not_dividing": dict(fault=" 31.0 13.0 4.7 3.1 70.0"),
    "single_subfault": dict(fault=" 5.0 4.0 10.0 10.0 70.0", ms=" 5.0 100.0"),
    "nl1_nw_many": dict(fault=" 1.0 9.0 4.0 1.0 70.0"),
    "dl_zero": dict(fault=" 30.0 12.0 0.0 0.0 70.0"),
    # hypocentre
    "hypo_fixed": dict(hypo=" 10.0 5.0 1  ! one hypocentre"),
    "hypo_fixed_many": dict(hypo=" 10.0 5.0 7"),
    "hypo_random_one": dict(hypo=" 0.0 0.0 -1"),
    "hypo_random_five": dict(hypo=" 3.0 4.0 -5"),
    "hypo_zero_count": dict(hypo=" 3.0 4.0 0"),
    "hypo_single_subfault": dict(fault=" 5.0 4.0 10.0 10.0 70.0", hypo=" 1.0 1.0 -3", ms=" 5.0 100.0"),
    # source flags
    "rise_1": dict(rise=" 1"),
    "dyn_off": dict(dyn=" 0 50.0"),
    "scalef_1": dict(scalef=" 1"),
    "scalef_3": dict(scalef=" 3"),
    "papa_on": dict(papa=" 1 1.0 90.0 4.0 10."),
    "papa_other": dict(papa=" 2 0.5 45.0 3.0 5."),
    # slip weights
    "slip_unity": dict(slipw=" -1"),
    "slip_file": dict(slipw=" 0", slipf=" slip_weights_file.txt", fault=" 36.0 12.0 3.0 2.0 70.0"),
    "slip_random": dict(slipw=" 1"),
    "slip_random_seed7": dict(slipw=" 1", timing=" 50.0 20.0 0.002 7.0 3"),
    "slip_random_single": dict(slipw=" 1", fault=" 5.0 4.0 10.0 10.0 70.0", ms=" 5.0 100.0", timing=" 50.0 20.0 0.002 55.0 2"),
    "slip_illegal": dict(slipw=" 2"),
    "slip_illegal_neg": dict(slipw=" -2"),
    # time and seed
    "seed_negative": dict(timing=" 50.0 20.0 0.002 -309.0 5"),
    "seed_fraction": dict(timing=" 50.0 20.0 0.002 309.9 5", slipw=" 1"),
    "seed_zero": dict(timing=" 50.0 20.0 0.002 0.0 5", slipw=" 1"),
    "seed_big": dict(timing=" 50.0 20.0 0.001 123456789.0 12", slipw=" 1"),
    "nsims_integer_token": dict(timing=" 50.0 20.0 0.002 309.0 5.0"),
    # Q and path
    "q_two_corners": dict(q="   1.0 1000.0 0.0 1.0 4.0 1.0 893.0 0.32 3.7"),
    "q_equal_transition": dict(q="   1.0 600.0 0.5 2.0 2.0 1.0 893.0 0.32 3.7"),
    "dur_two_hinges": dict(dur=["    2", "    0.0 0.0", "   50.0 0.0", "  0.05"]),
    "dur_six_hinges": dict(dur=["    6", "    0.0 0.0", "   10.0 1.0", "   30.0 3.0", "   50.0 5.5", "   70.0 9.6", "  130.0 7.8", "  0.04"]),
    "dur_one_hinge": dict(dur=["    1", "    0.0 2.0", "  0.1"]),
    "gsprd_one_seg": dict(gsprd=["    1.0", "    1", "      1.0 -1.0 0.0 6.5"]),
    "gsprd_mag_dep": dict(gsprd=["    1.0", "    2", "      1.0 -1.0 0.1 6.0", "     50.0 -0.5 -0.1 6.0"]),
    # site diminution
    "kappa_zero_fmax": dict(site_dim="    10.0 0.0 0.0 6.0"),
    "kappa_and_fmax": dict(site_dim="    15.0 0.01 0.002 6.0", ms=" 7.0 140.0"),
    "kappa_dkappa": dict(site_dim="    0.0 0.01 0.005 6.0"),
    "no_diminution": dict(site_dim="    0.0 0.0 0.0 6.0"),
    # filter, window
    "lowcut_none": dict(lowcut=" 0.0 0"),
    "lowcut_4": dict(lowcut=" 0.2 4"),
    "window_box": dict(window="    0 0.1 0.2 0.05 2.12 2.0"),
    "window_other": dict(window="    2 0.1 0.2 0.05 2.12 2.0"),
    # amplification files
    "amps_site3": dict(site=" site_amps_3.txt"),
    "amps_crustal_one": dict(crust=" crustal_one.txt"),
    "amps_missing_crustal": dict(crust=" no_such_crustal.txt"),
    "amps_missing_site": dict(site=" no_such_site.txt"),
    "amps_name_30_chars": dict(crust=LONG30),
    "amps_name_over_30": dict(crust=LONGER),
    "amps_name_leading_blank_30": dict(crust=" " + LONG30),
    # averages
    "avg_1_1_1": dict(fas_avg=" 1", psa_sims=" 1", psa_hypos=" 1"),
    "avg_2_2_3": dict(fas_avg=" 2", psa_sims=" 2", psa_hypos=" 3"),
    "avg_3_3_2": dict(fas_avg=" 3", psa_sims=" 3", psa_hypos=" 2"),
    # output
    "write_site_n": dict(wsite=" N"),
    "write_site_lower": dict(wsite=" y"),
    "write_site_word": dict(wsite=" yes please"),
    "write_site_other": dict(wsite=" maybe"),
    "stem_long": dict(stem=" " + "s" * 118),
    "stem_over_120": dict(stem=" " + "t" * 130),
    "damp_2": dict(damp=" 2.0"),
    "nfreq_one": dict(nfreq="  1 1.0 1.0"),
    "nfreq_500": dict(nfreq="  500 0.01 100."),
    "nfreq_501": dict(nfreq="  501 0.01 100."),
    "nfreq_negative": dict(nfreq="  -5 0.01 100."),
    "nfout_one": dict(nfout=" 1", fout=" 2.5"),
    "nfout_ten": dict(nfout=" 10", fout=" -1.0 99.0 0.1 0.2 0.5 1.0 2.0 5.0 10.0 20.0"),
    "nfout_split_lines": dict(nfout=" 4", fout=" -1.0 99.0\n 0.5 5.0"),
    # sites
    "sites_latlon": dict(coordflag=" 1", move="N", latlon=" 36.0 -120.0", sites=[" 36.1 -119.9", " 36.5, -119.0", " stop"]),
    "sites_latlon_move_y": dict(coordflag=" 1", move="Y", latlon=" 36.0 -120.0", sites=[" 36.1 -119.9", " stop"]),
    "sites_ne_nomove": dict(coordflag=" 3", move="N", sites=[" 10 20", " -5.5 3.25", " stop"]),
    "sites_ne_move_zero_first": dict(coordflag=" 3", move="Y", sites=[" 0 50", " 0 0", " 10 0", " 7 7", " stop"]),
    "sites_ra_nomove": dict(coordflag=" 2", move="N", sites=[" 10 20", " 50 -30", " 100 270", " stop"]),
    "sites_ra_move_y": dict(coordflag=" 2", move="Y", sites=[" 1 45", " 100 45", " 30 0", " 30 90", " 30 180", " stop"]),
    "sites_move_lowercase": dict(coordflag=" 2", move=" y", sites=[" 20 30", " stop"]),
    "sites_move_strike_nonzero": dict(coordflag=" 2", move="Y", strike="  30.0 50.0 2.0", sites=[" 20 30", " stop"]),
    "sites_move_strike_nonzero_ne": dict(coordflag=" 3", move="Y", strike="  -10.0 40.0 1.0", sites=[" 0 30", " stop"]),
    "sites_stop_lowercase": dict(sites=[" 5 10", " Stop here", " 7 7"]),
    "sites_none": dict(sites=[" stop"]),
    "sites_tab_separated": dict(coordflag=" 3", move="N", sites=["\t10\t20", "  30 ,\t40  ! comment", " stop"]),
    "sites_many": dict(sites=[f" {k} 45" for k in range(1, 61)] + [" stop"]),
    "sites_no_stop": dict(sites=[" 5 10"]),
    # version and comment forms
    "version_wrong": dict(version="   08/16/23"),
    "version_blank": dict(version="   "),
    "version_trailing_text": dict(version="   08/16/24 extra text that is long enough to exceed 30 chars"),
    "version_with_tab": dict(version="\t08/16/24\t"),
    "title_long": dict(title="  " + "T" * 90),
    "title_blank": dict(title=" "),
    "bar_comments": dict(),
    "values_commas": dict(rho_line="    2.8, 3.7, 0.707, 0.55, 2.0", q="1.0,1000.0,0.0,1.4242,1.4242,1.0,893.0,0.32,3.7"),
    "values_split_lines": dict(rho_line="    2.8 3.7 0.707\n 0.55 2.0"),
    "values_d_exponent": dict(rho_line="    2.8d0 3.7e0 7.07e-1 .55 2."),
    "stress_other": dict(ms=" 6.5 35.0", fault=" 0 0 1.0 1.0 70.0"),
}


def main():
    for f, txt in (("crustal_amps_sample.txt", CRUST), ("site_amps_sample.txt", SITE1), ("site_amps_3.txt", SITE3),
                   ("crustal_one.txt", SITE1), (LONG30, CRUST), (LONGER[:30], CRUST), (LONGER, CRUST)):
        (OUT / f).write_text(txt)
    # 12 x 6 subfaults of 3.0 x 2.0 km: weights i fastest, several per line
    vals = [0.2 + 0.1 * ((7 * i) % 11) for i in range(12 * 6)]
    lines = [" ".join(f"{v:.2f}" for v in vals[k:k + 5]) for k in range(0, len(vals), 5)]
    (OUT / "slip_weights_file.txt").write_text("\n".join(lines) + "\n")
    (OUT / "slip_weights.txt").write_text("1 1\n")
    labels = []
    for label, kw in VARIANTS.items():
        text = build(**kw)
        if label == "bar_comments":
            text = text.replace("!Title", "|Title").replace("!rho, beta", "| rho, beta").replace("!q:", "!!q:")
            text = text.replace("!M, Stress", "!M, Stress\n!second comment line\n|third")
        (OUT / f"{label}.params").write_text(text)
        labels.append(label)
    (HERE / "test_exsim_params.cases").write_text("\n".join(labels) + "\n")
    print(len(labels), "variants")


if __name__ == "__main__":
    main()
