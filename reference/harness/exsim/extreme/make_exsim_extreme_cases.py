"""Write the params files of the extreme-input runs of EXSIM_DMB (Fortran and Python) into
reference/data/exsim/extreme_variants/, with the files they name, and extreme.cases (one label per line).

Every case changes a small base run (four subfaults, two sites, one simulation, one hypocentre, dt = 0.02 s,
1 s of padding) by one physically absurd or degenerate input. The answer of such a run is meaningless: the
test only asks that Python gives the same text as the gfortran build of the original.
The blocks that can be replaced are the keys of BASE in make_exsim_dmb_cases.py.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import make_exsim_dmb_cases as mc  # noqa: E402

DATA = HERE.parent.parent.parent / "data" / "exsim"
OUT = DATA / "extreme_variants"

XBASE = dict(
    timing=" 2.0 2.0 0.02 309.0 1",
    fault="  4.0  3.0  2.0 1.5 70.0",
    nfreq="  4 0.5   10.",
    nfout=" 3 ",
    fout=" -1.0 99.0 1.0",
    hypo=" -1.0 -1.0 -1",
    psa_hypos="  2",
    sites=["  15              45", "  40            90", " stop"],
    slipf="  sw_one.txt",
)

FILES = {
    "sw_one.txt": " 0.0 0.0 1.0 0.0\n",
    "sw_zero.txt": " 0.0 0.0 0.0 0.0\n",
    "sw_equal.txt": " 2.5 2.5 2.5 2.5\n",
    "sw_ratio.txt": " 1.0e-30 1.0 1.0e30 1.0\n",
    "sw_neg.txt": " -1.0 2.0 3.0 4.0\n",
    "sw_huge.txt": " 1.0e38 1.0e38 1.0e38 1.0e38\n",
    "sw_short.txt": " 1.0 2.0\n",
    "amps_zero.txt": "2\n 0.5 0.0\n 10.0 0.0\n",
    "amps_one_pt.txt": "1\n 3.0 2.0\n",
    "amps_none.txt": "0\n",
    "amps_unsorted.txt": "3\n 5.0 2.0\n 1.0 1.0\n 3.0 4.0\n",
    "amps_neg.txt": "2\n 0.5 -1.0\n 10.0 -2.0\n",
    "amps_f0.txt": "2\n 0.0 1.0\n 10.0 3.0\n",
    "amps_dup.txt": "3\n 1.0 1.0\n 1.0 2.0\n 10.0 3.0\n",
    "amps_huge.txt": "2\n 0.5 1.0e30\n 10.0 1.0e30\n",
    "amps_above.txt": "2\n 100.0 1.0\n 200.0 5.0\n",
    "amps_below.txt": "2\n 0.001 1.0\n 0.002 5.0\n",
    "amps_short.txt": "3\n 1.0 1.0\n",
}

CASES = {}


def add(label, **kw):
    assert label not in CASES, label
    CASES[label] = kw


# ---- geometry and size
add("xbase")
add("one_subfault", fault="  1.4  1.2  1.5 1.5 70.0")
add("one_subfault_dyn_off", fault="  1.4  1.2  1.5 1.5 70.0", dyn="  0   50.0")
add("one_subfault_dyn_pulse0", fault="  1.4  1.2  1.5 1.5 70.0", dyn="  1   0.0")
add("one_subfault_dyn_pulse100", fault="  1.4  1.2  1.5 1.5 70.0", dyn="  1   100.0")
add("many_subfaults_200", fault="  60.0  30.0  3.0 3.0 70.0", hypo=" -1.0 -1.0 -1")
add("many_subfaults_1001_along_strike", fault="  1501.5  3.0  1.5 3.0 70.0", sites=["  15 45", " stop"], wsite=" N",
    timing=" 0.5 8.0 0.05 309.0 1")
add("fault_dl_larger_than_length", fault="  4.0  3.0  50.0 40.0 70.0")
add("fault_dl_zero", fault="  4.0  3.0  0.0 1.5 70.0")
add("fault_dl_negative", fault="  4.0  3.0  -2.0 1.5 70.0")
add("fault_dl_tiny_rel", fault="  4.0  3.0  1.0e-3 1.5 70.0", wsite=" N")
add("fault_length_negative", fault="  -4.0  3.0  2.0 1.5 70.0")
add("fault_width_tiny", fault="  4.0  1.0e-5  2.0 1.5 70.0")
add("fault_huge_float", fault="  1.0e30  3.0  1.0e29 1.5 70.0", wsite=" N")
add("fault_dip_0", strike="  0.0 0.0 1.0")
add("fault_dip_90", strike="  0.0 90.0 1.0")
add("fault_dip_180", strike="  0.0 180.0 1.0")
add("fault_dip_negative", strike="  0.0 -30.0 1.0")
add("fault_strike_360", strike="  360.0 60.0 1.0")
add("fault_strike_negative", strike="  -725.0 60.0 1.0")
add("fault_depth_zero", strike="  0.0 60.0 0.0")
add("fault_depth_negative", strike="  0.0 60.0 -5.0")
add("fault_depth_huge", strike="  0.0 60.0 1.0e4")
add("fault_lat_lon_extreme", latlon="  89.9 179.9")
add("fault_lat_lon_flag1_pole", latlon="  90.0 0.0", coordflag="  1", sites=["  89.0 10.0", "  -89.0 170.0", " stop"])
add("fault_type_unknown", ftype="  Z", fault="  0  0  1.5 1.5 70.0", ms="  5.0 70.0")
add("fault_type_lowercase", ftype="  n", fault="  0  0  1.5 1.5 70.0", ms="  5.0 100.0")

# ---- magnitude
add("m_tiny", ms="  -2.0 120.0")
add("m_zero", ms="  0.0 120.0")
add("m_negative_large", ms="  -12.0 120.0")
add("m_huge_for_fault", ms="  9.5 120.0")
add("m_12", ms="  12.0 120.0")
add("m_overflow_moment", ms="  20.0 120.0")
add("m_wc_tiny", fault="  0  0  1.5 1.5 70.0", ms="  1.0 70.0")
add("m_wc_very_tiny", fault="  0  0  1.5 1.5 70.0", ms="  -5.0 70.0")
add("m_wc_huge", fault="  0  0  100.0 100.0 70.0", ms="  9.0 70.0", timing=" 0.2 2.0 0.02 309.0 1")
add("m_wc_huge_dl_small_overflow", fault="  0  0  1.0e4 1.0e4 70.0", ms="  15.0 70.0", wsite=" N")

# ---- sites
add("site_dist_0", sites=["  0 0", "  0 90", " stop"])
add("site_dist_1e4", sites=["  10000 45", "  10000 0", " stop"], wsite=" N")
add("site_dist_1e4_files", sites=["  10000 45", " stop"], timing=" 2.0 2.0 0.1 309.0 1")
add("site_dist_1e5", sites=["  1.0e5 45", " stop"], wsite=" N")
add("site_dist_negative", sites=["  -5 45", " stop"])
add("site_flag3_far", coordflag="  3", sites=["  1.0e4 1.0e4", " stop"], wsite=" N")
add("site_flag3_origin", coordflag="  3", sites=["  0.0 0.0", "  0.0 3.0", "  4.0 0.0", "  4.0 3.0", " stop"])
add("site_on_trace_h1", coordflag="  3", sites=["  2.0 0.0", "  0.0 2.0", "  -2.0 0.0", "  0.0 -2.0", "  2.0 2.0", " stop"])
add("site_on_trace_h0", coordflag="  3", strike="  0.0 60.0 0.0",
    sites=["  2.0 0.0", "  0.0 2.0", "  -2.0 0.0", "  0.0 -2.0", "  2.0 2.0", " stop"])
add("site_on_fault_dip0", strike="  0.0 0.0 0.0", fault="  3.0  3.0  1.5 1.5 70.0", hypo=" 0.5 0.5 1", coordflag="  3",
    sites=["  0.75 0.75", "  0.75 -0.75", "  -0.75 0.75", "  2.25 2.25", " stop"])
add("site_at_hypocentre_one_sub", strike="  0.0 0.0 0.0", fault="  1.5  1.5  1.5 1.5 70.0", coordflag="  3",
    sites=["  0.75 0.75", "  0.75 -0.75", "  -0.75 0.75", "  0.0 0.0", " stop"])
add("site_at_hypocentre_dip90", strike="  0.0 90.0 0.0", fault="  1.5  1.5  1.5 1.5 70.0", coordflag="  3",
    sites=["  0.75 0.0", "  0.0 0.0", "  1.5 0.0", " stop"])
add("site_flag1_extreme", latlon="  35.0 -118.0", coordflag="  1",
    sites=["  100.0 200.0", "  -80.0 100.0", "  35.0 -118.0", "  35.0 62.0", " stop"], wsite=" N")
add("site_flag1_same_as_fault", latlon="  35.0 -118.0", coordflag="  1", sites=["  35.0 -118.0", " stop"])
add("site_flag_unknown", coordflag="  4")
add("site_flag_zero", coordflag="  0")
add("site_move_flag3_zero", coordflag="  3", move=" Y", sites=["  0 0", "  0 15", "  30 0", " stop"])
add("site_move_flag2_r0", coordflag="  2", move=" Y", sites=["  0 0", "  1.0e4 180", " stop"], wsite=" N")
add("site_none", sites=[" stop"])
add("site_many_100", sites=[f"  {10 + k % 10} {45 + k % 7}" for k in range(100)] + [" stop"], wsite=" N",
    fault="  1.4  1.2  1.5 1.5 70.0")

# ---- hypocentre
add("hypo_c00", hypo=" 0.0 0.0 1")
add("hypo_cL0", hypo=" 3.99 0.0 1")
add("hypo_c0W", hypo=" 0.0 2.99 1")
add("hypo_cLW", hypo=" 3.99 2.99 1")
add("hypo_edge_mid_y0", hypo=" 2.0 0.0 1")
add("hypo_edge_mid_x0", hypo=" 0.0 1.5 1")
add("hypo_edge_mid_xmax", hypo=" 3.99 1.5 1")
add("hypo_edge_mid_ymax", hypo=" 2.0 2.99 1")
add("hypo_at_far_edge", hypo=" 4.0 3.0 1")
add("hypo_beyond_fault", hypo=" 40.0 30.0 1")
add("hypo_negative_small", hypo=" -1.0 -1.0 1")
add("hypo_negative_large", hypo=" -3.0 -3.0 1")
add("hypo_n_zero", hypo=" -1.0 -1.0 0")
add("hypo_random_five", hypo=" -1.0 -1.0 -5")
add("hypo_fixed_many_n", hypo=" 2.0 1.0 9")
add("hypo_corner_dip0_site_at_it", strike="  0.0 0.0 0.0", hypo=" 0.0 0.0 1", coordflag="  3", sites=["  1.0 0.75", " stop"])

# ---- slip weights
add("slip_file_one_nonzero", slipw="  0", slipf="  sw_one.txt")
add("slip_file_all_zero", slipw="  0", slipf="  sw_zero.txt")
add("slip_file_all_equal", slipw="  0", slipf="  sw_equal.txt")
add("slip_file_extreme_ratio", slipw="  0", slipf="  sw_ratio.txt")
add("slip_file_negative", slipw="  0", slipf="  sw_neg.txt")
add("slip_file_huge", slipw="  0", slipf="  sw_huge.txt")
add("slip_file_too_short", slipw="  0", slipf="  sw_short.txt")
add("slip_file_missing", slipw="  0", slipf="  no_such_weights.txt")
add("slip_equal_ones", slipw="  -1")
add("slip_random", slipw="  1")
add("slip_random_one_sub", slipw="  1", fault="  1.4  1.2  1.5 1.5 70.0")
add("slip_random_seed0", slipw="  1", timing=" 2.0 2.0 0.02 0.0 1")

# ---- stress
add("stress_1e-3", ms="  5.6 0.001")
add("stress_1e5", ms="  5.6 100000.0")
add("stress_1e-3_rise1", ms="  5.6 0.001", rise=" 1")
add("stress_1e5_rise1", ms="  5.6 100000.0", rise=" 1")
add("stress_zero", ms="  5.6 0.0")
add("stress_negative", ms="  5.6 -120.0")
add("stress_1e30", ms="  5.6 1.0e30")
add("stress_wc_fault_zero", ms="  5.6 0.0", fault="  0  0  1.5 1.5 70.0")
add("stress_ref_zero", fault="  0  0  1.5 1.5 0.0")

# ---- kappa and fmax
add("kappa_zero_fmax_zero", site_dim="    0.0 0.0 0.0 6.0")
add("kappa_1", site_dim="    0.0 1.0 0.0 6.0")
add("kappa_100", site_dim="    0.0 100.0 0.0 6.0")
add("kappa_negative", site_dim="    0.0 -0.01 0.0 6.0")
add("kappa_dkappa_makes_negative", site_dim="    0.0 0.005 1.0 6.0")
add("kappa_huge_dkappa", site_dim="    0.0 0.005 1.0e30 6.0")
add("fmax_tiny", site_dim="    0.001 0.0 0.0 6.0")
add("fmax_above_nyquist", site_dim="    1000.0 0.0 0.0 6.0")
add("fmax_negative", site_dim="    -10.0 0.0 0.0 6.0")
add("fmax_and_kappa_both_extreme", site_dim="    0.001 100.0 0.0 6.0")

# ---- Q
add("q0_1", q="   1.0 1.0 0.0 1.4242 1.4242 1.0 893.0 0.32 3.7   ")
add("q0_1e9", q="   1.0 1.0e9 0.0 1.4242 1.4242 1.0 893.0 0.32 3.7   ")
add("q_all_1", q="   1.0 1.0 0.0 1.4242 1.4242 1.0 1.0 0.0 3.7   ")
add("q_zero", q="   1.0 0.0 0.0 1.4242 1.4242 1.0 893.0 0.32 3.7   ")
add("q_negative", q="   1.0 -100.0 0.0 1.4242 1.4242 1.0 893.0 0.32 3.7   ")
add("q_ft_differ_extreme", q="   1.0 1.0 2.0 0.1 100.0 1.0 1.0e9 -2.0 3.7   ")
add("q_ft_differ_q1_to_1e9", q="   1.0 1.0 0.0 0.5 5.0 1.0 1.0e9 0.0 3.7   ")
add("q_fr1_zero", q="   0.0 1000.0 0.0 1.4242 1.4242 1.0 893.0 0.32 3.7   ")
add("q_cq_zero", q="   1.0 1000.0 0.0 1.4242 1.4242 1.0 893.0 0.32 0.0   ")
add("q_cq_huge", q="   1.0 1000.0 0.0 1.4242 1.4242 1.0 893.0 0.32 1.0e6   ")
add("q_s_huge", q="   1.0 1000.0 5.0 1.4242 1.4242 1.0 893.0 5.0 3.7   ")

# ---- geometrical spreading
add("gsprd_exp_0", gsprd=["    1.0", "    1", "      1.0 0.0 0.0 6.5"])
add("gsprd_exp_minus3", gsprd=["    1.0", "    1", "      1.0 -3.0 0.0 6.5"])
add("gsprd_exp_plus3", gsprd=["    1.0", "    1", "      1.0 3.0 0.0 6.5"])
add("gsprd_exp_minus30", gsprd=["    1.0", "    1", "      1.0 -30.0 0.0 6.5"])
add("gsprd_rref_zero", gsprd=["    0.0", "    1", "      1.0 -1.0 0.0 6.5"])
add("gsprd_rref_negative", gsprd=["    -1.0", "    1", "      1.0 -1.0 0.0 6.5"])
add("gsprd_rref_huge", gsprd=["    1.0e6", "    1", "      1.0 -1.0 0.0 6.5"])
add("gsprd_nsegs_zero", gsprd=["    1.0", "    0"])
add("gsprd_rlow_unsorted", gsprd=["    1.0", "    3", "     70.0 -1.0 0.0 6.5", "      1.0 -2.0 0.0 6.5", "    140.0 -0.5 0.0 6.5"])
add("gsprd_rlow_above_all", gsprd=["    1.0", "    1", "      1.0e6 -1.0 0.0 6.5"])
add("gsprd_first_rlow_above_sites", gsprd=["    1.0", "    2", "      100.0 -1.0 0.0 6.5", "     200.0 -2.0 0.0 6.5"])
add("gsprd_mag_dep_extreme", gsprd=["    1.0", "    2", "      1.0 -1.3 5.0 6.5", "     50.0 +0.2 -5.0 6.5"])
add("gsprd_many_segs_same_rlow", gsprd=["    1.0", "    3", "      10.0 -1.0 0.0 6.5", "      10.0 -2.0 0.0 6.5", "     10.0 -3.0 0.0 6.5"])

# ---- pulsing and dynamic corner frequency
add("dyn_on_pulse0", dyn="  1   0.0")
add("dyn_on_pulse100", dyn="  1   100.0")
add("dyn_on_pulse_above_100", dyn="  1   150.0")
add("dyn_on_pulse_negative", dyn="  1   -10.0")
add("dyn_on_pulse1e-3", dyn="  1   0.001")
add("dyn_off_pulse100", dyn="  0   100.0")
add("dyn_flag_2", dyn="  2   50.0")
add("dyn_flag_negative", dyn="  -1   50.0")
add("dyn_on_pulse0_many", fault="  12.0  9.0  1.5 1.5 70.0", dyn="  1   0.0")
add("dyn_on_pulse100_many", fault="  12.0  9.0  1.5 1.5 70.0", dyn="  1   100.0")
add("dyn_on_pulse_tiny_many", fault="  12.0  9.0  1.5 1.5 70.0", dyn="  1   0.5")

# ---- rupture velocity, rise time
add("vrup_tiny", vrup="  0.001")
add("vrup_tiny_rise1", vrup="  0.001", rise=" 1")
add("vrup_above_1", vrup="  1.5")
add("vrup_10", vrup="  10.0")
add("vrup_above_shear_rise1", vrup="  3.0", rise=" 1")
add("vrup_zero", vrup="  0.0")
add("vrup_negative", vrup="  -0.8")
add("vrup_huge", vrup="  1.0e20")
add("rise_1", rise=" 1")
add("rise_0", rise=" 0")
add("rise_negative", rise=" -1")
add("rise1_huge_subfault", rise=" 1", fault="  400.0  300.0  200.0 150.0 70.0", wsite=" N")
add("rise2_tiny_f0_high_stress", rise=" 2", ms="  5.6 1.0e5", fault="  1.0  1.0  1.0 1.0 70.0")

# ---- time step and number of simulations
add("dt_1e-3", timing=" 2.0 2.0 0.001 309.0 1", nfreq="  3 0.5   10.")
add("dt_0.1", timing=" 2.0 2.0 0.1 309.0 1")
add("dt_0.5", timing=" 2.0 2.0 0.5 309.0 1")
add("dt_5", timing=" 2.0 2.0 5.0 309.0 1")
add("dt_100", timing=" 2.0 2.0 100.0 309.0 1")
add("dt_0.1_lowfreq", timing=" 2.0 2.0 0.1 309.0 1", nfreq="  4 0.2   2.", fout=" -1.0 99.0 0.5")
add("dt_0.5_lowfreq", timing=" 2.0 2.0 0.5 309.0 1", nfreq="  4 0.05   0.8", fout=" -1.0 99.0 0.2", nfout=" 3 ")
add("dt_1e-4", timing=" 0.5 0.5 0.0001 309.0 1", nfreq="  3 0.5   10.", fault="  1.4  1.2  1.5 1.5 70.0")
add("freq_just_below_nyquist", nfreq="  4 0.5   24.9")
add("dt_1e5", timing=" 2.0 2.0 1.0e5 309.0 1")
add("dt_zero", timing=" 2.0 2.0 0.0 309.0 1")
add("dt_negative", timing=" 2.0 2.0 -0.02 309.0 1")
add("pad_zero", timing=" 0.0 0.0 0.02 309.0 1")
add("pad_negative", timing=" -1.0 -2.0 0.02 309.0 1")
add("pad_huge", timing=" 100.0 100.0 0.02 309.0 1", fault="  1.4  1.2  1.5 1.5 70.0", nfreq="  2 0.5 10.", wsite=" N")
add("nsims_1", timing=" 2.0 2.0 0.02 309.0 1")
add("nsims_2", timing=" 2.0 2.0 0.02 309.0 2")
add("nsims_zero", timing=" 2.0 2.0 0.02 309.0 0")
add("nsims_negative", timing=" 2.0 2.0 0.02 309.0 -2")

# ---- seeds
add("seed_0", timing=" 2.0 2.0 0.02 0.0 1")
add("seed_1", timing=" 2.0 2.0 0.02 1.0 1")
add("seed_2147483646", timing=" 2.0 2.0 0.02 2147483646.0 1")
add("seed_2147483647", timing=" 2.0 2.0 0.02 2147483647.0 1")
add("seed_negative", timing=" 2.0 2.0 0.02 -309.0 1")
add("seed_minus_1", timing=" 2.0 2.0 0.02 -1.0 1")
add("seed_fraction", timing=" 2.0 2.0 0.02 0.7 1")
add("seed_1e10", timing=" 2.0 2.0 0.02 1.0e10 1")
add("seed_1e38", timing=" 2.0 2.0 0.02 1.0e38 1")
add("seed_0_slip_random_hypo_random", timing=" 2.0 2.0 0.02 0.0 1", slipw="  1", hypo=" -1.0 -1.0 -3")
add("seed_2147483646_slip_random", timing=" 2.0 2.0 0.02 2147483646.0 1", slipw="  1", hypo=" -1.0 -1.0 -3")

# ---- frequencies of the response spectra and of the summary output
add("freq_near_0", nfreq="  4 1.0e-6   10.")
add("freq1_zero", nfreq="  4 0.0   10.")
add("freq1_negative", nfreq="  4 -1.0   10.")
add("freq_decreasing", nfreq="  4 10.0   0.5")
add("freq_equal", nfreq="  3 1.0   1.0")
add("freq_above_nyquist", nfreq="  4 0.5   1000.")
add("freq_all_above_nyquist", nfreq="  4 30.0   1000.")
add("freq_at_nyquist", nfreq="  3 25.0   25.0")
add("nfreq_zero", nfreq="  0 1.0   10.")
add("nfreq_negative", nfreq="  -1 1.0   10.")
add("nfreq_one_zero_freq", nfreq="  1 0.0   10.")
add("fout_extreme", nfout=" 6 ", fout=" -1.0 99.0 0.0 1.0e-6 1000.0 -5.0")
add("fout_nfout_zero", nfout=" 0 ", fout=" ")
add("fout_between_freq", nfout=" 2 ", fout=" 0.55 9.9")
add("damp_zero", damp=" 0.0")
add("damp_100", damp=" 100.0")
add("damp_negative", damp=" -5.0")
add("damp_1e3", damp=" 1000.0")

# ---- low-cut filter, window
add("lowcut_above_fmax", lowcut=" 20.0 8", site_dim="    5.0 0.0 0.0 6.0")
add("lowcut_above_nyquist", lowcut=" 1000.0 8")
add("lowcut_equal_fmax", lowcut=" 5.0 8", site_dim="    5.0 0.0 0.0 6.0")
add("lowcut_zero_nslope_zero", lowcut=" 0.0 0")
add("lowcut_negative", lowcut=" -1.0 8")
add("lowcut_nslope_100", lowcut=" 5.0 100")
add("lowcut_nslope_negative", lowcut=" 5.0 -4")
add("lowcut_above_kappa_cut", lowcut=" 20.0 8", site_dim="    0.0 0.5 0.0 6.0")
add("win_eps0", window="    1 0.05 0.0 0.05 2.12 2.0")
add("win_eps1", window="    1 0.05 1.0 0.05 2.12 2.0")
add("win_eta0", window="    1 0.05 0.2 0.0 2.12 2.0")
add("win_eta1", window="    1 0.05 0.2 1.0 2.12 2.0")
add("win_taper0", window="    1 0.0 0.2 0.05 2.12 2.0")
add("win_f_tb2te_zero", window="    1 0.05 0.2 0.05 0.0 2.0")
add("win_f_te_xtnd_zero", window="    1 0.05 0.2 0.05 2.12 0.0")
add("win_boxcar_taper0", window="    0 0.0 0.2 0.05 2.12 2.0")
add("win_boxcar_taper_half", window="    0 0.5 0.2 0.05 2.12 2.0")
add("win_boxcar_taper_above_half", window="    0 0.9 0.2 0.05 2.12 2.0")
add("win_boxcar_taper_negative", window="    0 -0.1 0.2 0.05 2.12 2.0")

# ---- amplification tables
add("crustal_all_zero", crust="  amps_zero.txt")
add("site_amps_all_zero", site="  amps_zero.txt")
add("both_amps_all_zero", crust="  amps_zero.txt", site="  amps_zero.txt")
add("crustal_one_point", crust="  amps_one_pt.txt")
add("site_one_point", site="  amps_one_pt.txt")
add("crustal_no_points", crust="  amps_none.txt")
add("site_no_points", site="  amps_none.txt")
add("crustal_unsorted", crust="  amps_unsorted.txt")
add("crustal_negative", crust="  amps_neg.txt")
add("crustal_freq0", crust="  amps_f0.txt")
add("crustal_duplicate_freq", crust="  amps_dup.txt")
add("crustal_huge_amp", crust="  amps_huge.txt")
add("crustal_all_above_band", crust="  amps_above.txt")
add("crustal_all_below_band", crust="  amps_below.txt")
add("crustal_file_short", crust="  amps_short.txt")

# ---- analytical pulse
add("papa_on_default", papa="  1   1.0  90.0  4.0  10.")
add("papa_gama_zero", papa="  1   0.0  90.0  4.0  10.")
add("papa_nu_zero", papa="  1   1.0  0.0  4.0  10.")
add("papa_t0_zero", papa="  1   1.0  90.0  0.0  10.")
add("papa_t0_negative", papa="  1   1.0  90.0  -4.0  10.")
add("papa_t0_beyond_record", papa="  1   1.0  90.0  1.0e4  10.")
add("papa_peak_zero", papa="  1   1.0  90.0  4.0  0.0")
add("papa_peak_huge", papa="  1   1.0  90.0  4.0  1.0e30")
add("papa_peak_negative", papa="  1   1.0  90.0  4.0  -10.")
add("papa_gama_huge", papa="  1   1.0e6  90.0  4.0  10.")
add("papa_nu_huge", papa="  1   1.0  1.0e6  4.0  10.")
add("papa_gama_negative", papa="  1   -1.0  90.0  4.0  10.")
add("papa_all_huge", papa="  1   1.0e6  1.0e6  1.0e6  1.0e6")
add("papa_all_tiny", papa="  1   1.0e-6  1.0e-6  1.0e-6  1.0e-6")
add("papa_flag_2", papa="  2   1.0  90.0  4.0  10.")
add("papa_extreme_with_m_tiny", papa="  1   1.0  90.0  4.0  10.", ms="  -2.0 120.0")
add("papa_extreme_two_sims", papa="  1   1.0e3  1.0e3  4.0  1.0e3", timing=" 2.0 2.0 0.02 77.0 2")

# ---- averaging flags, scale factor, window flag
add("fas_avg_0", fas_avg="  0")
add("fas_avg_negative", fas_avg="  -1")
add("psa_sims_0", psa_sims="  0")
add("psa_sims_2_nsims1", psa_sims="  2")
add("psa_sims_3_nsims2", psa_sims="  3", timing=" 2.0 2.0 0.02 309.0 2")
add("psa_hypos_0", psa_hypos="  0", hypo=" -1.0 -1.0 -2")
add("scale_0", scalef="  0")
add("scale_1_m_tiny", scalef="  1", ms="  -2.0 120.0")
add("scale_3_stress_1e5", scalef="  3", ms="  5.6 100000.0")
add("scale_2_stress_1e-3", scalef="  2", ms="  5.6 0.001")
add("scale_negative", scalef="  -1")
add("iwind_2", window="    2 0.05 0.2 0.05 2.12 2.0")

# ---- path duration
add("dur_zero", dur=["    1", "    0.0 0.0", "  0.0"])
add("dur_negative", dur=["    2", "    0.0 -5.0", "  100.0 -5.0", "  0.0"])
add("dur_slope_huge", dur=["    1", "    0.0 0.0", "  10.0"])
add("dur_slope_negative", dur=["    1", "    0.0 3.0", "  -1.0"])
add("dur_no_hinges", dur=["    0", "  0.04"])
add("dur_hinges_unsorted", dur=["    3", "   70.0 9.6", "    0.0 0.0", "  130.0 7.8", "  0.04"])
add("dur_hinges_above_sites", dur=["    1", "  1000.0 5.0", "  0.04"])
add("dur_huge_with_site_1e4", dur=["    2", "    0.0 0.0", "  100.0 100.0", "  0.1"], sites=["  10000 45", " stop"], wsite=" N")

# ---- physical constants and text
add("beta_zero", rho_line="    2.8 0.0 0.707 0.55 2.0")
add("beta_tiny", rho_line="    2.8 0.001 0.707 0.55 2.0")
add("beta_huge", rho_line="    2.8 1000.0 0.707 0.55 2.0")
add("beta_negative", rho_line="    2.8 -3.7 0.707 0.55 2.0")
add("rho_zero", rho_line="    0.0 3.7 0.707 0.55 2.0")
add("rho_negative", rho_line="    -2.8 3.7 0.707 0.55 2.0")
add("rho_huge", rho_line="    1.0e30 3.7 0.707 0.55 2.0")
add("partition_zero_radpat_zero_fs_zero", rho_line="    2.8 3.7 0.0 0.0 0.0")
add("partition_huge", rho_line="    2.8 3.7 1.0e20 1.0e20 1.0e20")
add("version_wrong", version="   01/01/00")
add("title_long", title="  " + "T" * 200)
add("stem_long", stem=" run_" + "s" * 150)
add("stem_one_char", stem=" x")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for name, text in {**mc.FILES, **FILES}.items():
        mc._w(OUT / name, text)
    for label, kw in CASES.items():
        d = dict(XBASE)
        d.update(kw)
        if "stem" not in d:
            d["stem"] = " run_{label}"
        mc._w(OUT / f"{label}.params", mc.build(label, **d))
    mc._w(HERE / "extreme.cases", "\n".join(CASES) + "\n")
    print(len(CASES), "extreme cases written to reference/data/exsim/extreme_variants")


if __name__ == "__main__":
    main()
