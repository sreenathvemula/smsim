"""Write small params files for runs of the whole EXSIM_DMB program (Fortran and Python) into
reference/data/exsim/run_variants/, with the files they name, and exsim_dmb_run.cases (one label per line).

Every variant changes the small base run (eight subfaults, two sites, two simulations, dt = 0.01 s)
so that each branch of the main program, of the routines it calls and of the output writers runs at least
once. The folder also holds the amplification and slip weight files, so that a run with this folder as
the working folder finds them. Labels that start with "stop_" are runs that must end in a STOP.
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE.parent.parent / "data" / "exsim" / "run_variants"
OUT.mkdir(parents=True, exist_ok=True)

BASE = dict(
    version="   08/16/24",
    title="  Small EXSIM_DMB test run ",
    rho_line="    2.8 3.7 0.707 0.55 2.0",
    gsprd=["    1.0", "    3", "      1.0 -1.3 0.0 6.5", "     70.0 +0.2 0.0 6.5", "    140.0 -0.5 0.0 6.5"],
    q="   1.0 1000.0 0.0 1.4242 1.4242 1.0 893.0 0.32 3.7   ",
    dur=["    4", "    0.0 0.0", "   10.0 0.0", "   70.0 9.6", "  130.0 7.8", "  0.04"],
    site_dim="    0.0 0.005 0.0 6.0",
    lowcut=" 0.05 8",
    window="    1 0.05 0.2 0.05 2.12 2.0",
    timing=" 4.0 4.0 0.01 309.0 2",
    ms="  5.6 120.0",
    latlon="  0.0 0.0",
    strike="  0.0 60.0 1.0",
    ftype="  R",
    fault="  6.0  4.0  1.5 1.5 70.0",
    vrup="  0.8",
    hypo=" -1.0 -1.0 -2",
    rise=" 2",
    dyn="  1   50.0",
    scalef="  2",
    slipw="  -1",
    slipf="  slip_weights_run.txt",
    papa="  0   1.0  90.0  4.0  10.",
    crust="  crustal_amps_sample.txt",
    site="  site_amps_sample.txt",
    fas_avg="  3",
    psa_sims="  1",
    psa_hypos="  2",
    wsite=" Y",
    stem=" run_{label}",
    damp=" 5.0",
    nfreq="  8 0.2   20.",
    nfout=" 4 ",
    fout=" -1.0 99.0 0.5 5.0",
    coordflag="  2",
    move=" N",
    sites=["  15              45", "  40            90", " stop", " 1000 45"],
)

# the files named by the params files
FILES = {
    "crustal_amps_sample.txt": "5 ! nfrequencies\n 0.5 1.0\n 1.0 1.13\n 2.0 1.22\n 5.0 1.36\n 10.0 1.41\n",
    "site_amps_sample.txt": "1 ! no amplification\n 1.0 1.00\n",
    "crustal_one.txt": "1\n 1.0 1.0\n",
    "site_three.txt": "3\n 0.3 0.8\n 3.0 1.5\n 20.0 0.9\n",
    "slip_weights_run.txt": " 1.0 2.0 3.0 4.0 0.5 0.7 1.2 0.9\n",
    "slip_weights_run_big.txt": " ".join(f"{1 + 0.1 * k:.2f}" for k in range(60)) + "\n",
}

CASES = {
    "base": {},
    "sites_flag1": dict(latlon="  35.0 -118.0", coordflag="  1", sites=["  35.1 -118.05", "  34.9 -117.9", " stop"]),
    "sites_flag3": dict(coordflag="  3", sites=["  10 20", "  -5 30", " stop"]),
    "sites_flag3_move": dict(coordflag="  3", move=" Y", sites=["  0 15", "  30 0", "  8 12", " stop"]),
    "sites_flag2_move": dict(coordflag="  2", move=" Y", sites=["  12 60", "  30 135", " stop"]),
    "sites_flag1_move": dict(latlon="  35.0 -118.0", coordflag="  1", move=" Y", sites=["  35.05 -118.1", " stop"]),
    "move_strike_warning": dict(strike="  30.0 60.0 1.0", coordflag="  2", move=" Y", sites=["  12 60", " stop"]),
    "strike_dip": dict(strike="  40.0 30.0 3.0", sites=["  15 45", "  25 200", " stop"]),
    "dip_90_strikeslip": dict(strike="  0.0 90.0 0.5", ftype="  S", sites=["  8 60", "  20 300", " stop"]),
    "hypo_fixed": dict(hypo=" 2.0 1.0 1"),
    "hypo_fixed_many": dict(hypo=" 4.0 3.0 7"),
    "hypo_single_subfault": dict(fault="  1.4  1.2  1.5 1.5 70.0"),
    "hypo_random_one": dict(hypo=" -1.0 -1.0 -1"),
    "hypo_random_three": dict(hypo=" -1.0 -1.0 -3", timing=" 4.0 4.0 0.01 12345.0 1"),
    "slip_file": dict(slipw="  0"),
    "slip_random": dict(slipw="  1"),
    "slip_random_nl_many": dict(slipw="  1", fault="  6.0  4.0  0.5 1.0 70.0", timing=" 4.0 4.0 0.01 55.0 1"),
    "dyn_off": dict(dyn="  0   50.0"),
    "dyn_pulse_100": dict(dyn="  1   100.0"),
    "dyn_pulse_20": dict(dyn="  1   20.0"),
    "rise_1": dict(rise=" 1"),
    "scale_1": dict(scalef="  1"),
    "scale_3": dict(scalef="  3"),
    "wind_box": dict(window="    0 0.05 0.2 0.05 2.12 2.0"),
    "wind_taper_10": dict(window="    1 0.10 0.2 0.05 2.12 2.0"),
    "papa_on": dict(papa="  1   1.0  90.0  4.0  10."),
    "papa_other": dict(papa="  1   1.5  30.0  6.0  25.", ms="  6.55 120.0"),
    "kappa_default": dict(site_dim="    0.0 0.005 0.0 6.0"),
    "kappa_dkappa": dict(site_dim="    0.0 0.005 0.002 6.0"),
    "fmax_only": dict(site_dim="    12.0 0.0 0.0 6.0"),
    "kappa_and_fmax": dict(site_dim="    15.0 0.02 0.0 6.0"),
    "no_diminution_limit": dict(site_dim="    40.0 0.0 0.0 6.0"),
    "fas_avg_1": dict(fas_avg="  1"),
    "fas_avg_2": dict(fas_avg="  2"),
    "psa_sims_2": dict(psa_sims="  2"),
    "psa_sims_3": dict(psa_sims="  3"),
    "psa_hypos_1": dict(psa_hypos="  1"),
    "psa_hypos_3": dict(psa_hypos="  3"),
    "no_site_files": dict(wsite=" N"),
    "lowfreq_avg3": dict(nfreq="  8 0.02   20.", fas_avg="  3"),
    "lowfreq_avg1": dict(nfreq="  8 0.02   20.", fas_avg="  1"),
    "lowfreq_avg2": dict(nfreq="  8 0.02   20.", fas_avg="  2"),
    "nfreq_one": dict(nfreq="  1 1.0   20."),
    "nfreq_many": dict(nfreq="  40 0.1   30."),
    "nfout_one": dict(nfout=" 1 ", fout=" 99.0"),
    "nfout_ten": dict(nfout=" 10 ", fout=" -1.0 99.0 0.1 0.5 1.0 2.5 5.0 9.99 10.0 25.0"),
    "damp_2": dict(damp=" 2.0"),
    "q_transition": dict(q="   1.0 1000.0 0.1 0.8 2.5 1.0 893.0 0.32 3.7   "),
    "gsprd_one_seg": dict(gsprd=["    1.0", "    1", "      1.0 -1.0 0.0 6.5"]),
    "gsprd_mag_dep": dict(gsprd=["    1.0", "    2", "      1.0 -1.3 0.1 6.5", "     50.0 +0.2 -0.1 6.5"]),
    "dur_one_hinge": dict(dur=["    1", "    0.0 3.0", "  0.05"]),
    "dur_two_hinges": dict(dur=["    2", "    0.0 0.0", "   50.0 5.0", "  0.04"]),
    "dur_six_hinges": dict(dur=["    6", "    0.0 0.0", "   10.0 1.0", "   30.0 2.0", "   50.0 4.0", "   70.0 6.0",
                                 "  130.0 7.8", "  0.04"]),
    "wc_reverse": dict(fault="  0  0  1.5 1.5 70.0", ftype="  R", ms="  5.0 70.0"),
    "wc_strike": dict(fault="  0  0  1.0 1.0 70.0", ftype="  S", ms="  5.0 70.0"),
    "wc_normal": dict(fault="  0  0  1.0 1.0 70.0", ftype="  N", ms="  5.0 100.0"),
    "wc_other": dict(fault="  0  0  1.0 1.0 70.0", ftype="  U", ms="  5.0 70.0"),
    "wc_length_only": dict(fault="  0  3.0  1.0 1.0 70.0", ftype="  R", ms="  5.2 70.0"),
    "crustal_one": dict(crust="  crustal_one.txt"),
    "site_three": dict(site="  site_three.txt"),
    "lowcut_none": dict(lowcut=" 0.0 8"),
    "lowcut_4": dict(lowcut=" 0.1 4"),
    "nsims_one": dict(timing=" 4.0 4.0 0.01 309.0 1"),
    "nsims_three": dict(timing=" 4.0 4.0 0.01 77.5 3"),
    "dt_0005": dict(timing=" 3.0 3.0 0.005 309.0 1", nfreq="  6 0.5   30."),
    "vrup_slow": dict(vrup="  0.6"),
    "stress_scale": dict(ms="  5.6 60.0"),
    "m_65": dict(ms="  6.5 100.0", fault="  14.0  8.0  3.5 4.0 70.0", timing=" 8.0 8.0 0.01 309.0 1",
                 sites=["  25 45", " stop"]),
    "stop_rise3": dict(rise=" 3"),
    "stop_iwind2": dict(window="    2 0.05 0.2 0.05 2.12 2.0"),
    "stop_slipweight3": dict(slipw="  3"),
    "stop_scale4": dict(scalef="  4"),
    "stop_missing_crustal": dict(crust="  no_such_crustal.txt"),
    "stop_fas_avg4": dict(fas_avg="  4"),
}

# runs that use another stem for the output files
SPECIAL_STEM = {}


def build(label, **kw):
    d = dict(BASE)
    d.update(kw)
    d["stem"] = d["stem"].format(label=label)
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


def _w(path, text):
    with open(path, "wb") as fh:
        text = text.encode()
        fh.write(text)


if __name__ == "__main__":
    for name, text in FILES.items():
        _w(OUT / name, text)
    for label, kw in CASES.items():
        _w(OUT / f"{label}.params", build(label, **kw))
    _w(HERE / "exsim_dmb_run.cases", chr(10).join(CASES) + chr(10))
    print(len(CASES), "variants written to reference/data/exsim/run_variants")
