"""Write the params files, control files and the manifest for the extreme-input parity runs.

Each program case is (program, name, control text, params files). Output, next to this script:
  params/x_<label>.params   ena.params with a few data lines replaced (pars-file names without a folder)
  ctl/<program>/<name>.ctl
  manifest.tsv              program<TAB>name<TAB>params files separated by commas
Run by build_extreme.sh. The cases are inputs that are physically absurd or degenerate; the answer is
meaningless and only the equality of the Fortran and Python results matters.
Line numbers refer to the data lines of run_ena/ena.params (1-based).
"""
from pathlib import Path

HERE = Path(__file__).resolve().parent
# copy of Boore's run_ena/ena.params in reference/data/smsim_inputs (made by ../vendor_inputs.sh)
BASE = (HERE.parents[1] / "data" / "smsim_inputs" / "run_ena" / "ena.params").read_text().splitlines()

RHO, SHAPE, STRESS, SCALING, FFF, GOPT, DMB, RREF, NSEG, SEG1, SEG2 = 7, 57, 71, 93, 167, 186, 198, 210, 211, 212, 213
Q, WSRC, DURN, DURL, AMPN, AMP1, AMPL, KAPPA, FCUT, HCUT, RVP = 236, 248, 258, 267, 278, 279, 292, 299, 301, 305, 309
PARS1, PARS2, WINDOW, TIMING = 326, 330, 332, 337


def tim(dur_fctr=1.3, dt=0.02, tshift=5.0, seed=123.0, nsims=1, iran=0):
    return {TIMING: f"{dur_fctr} {dt} {tshift} {seed} {nsims} {iran}"}


def win(idx=1, tapr=0.05, eps=0.2, eta=0.05, f_tb2te=2.12, f_te=1.0):
    return {WINDOW: f"{idx} {tapr} {eps} {eta} {f_tb2te} {f_te}"}


def amps(pairs):
    """Crustal amplification table: replaces lines AMPN..AMPL."""
    e = {AMPN: str(len(pairs))}
    for k, (f, a) in enumerate(pairs):
        e[AMP1 + k] = f"{f} {a}"
    for ln in range(AMP1 + len(pairs), AMPL + 1):
        e[ln] = None
    return e


def rvp(zup=10.0, eps_int=1e-5, amp_cutoff=0.001, osc=4):
    return {RVP: f"{zup} {eps_int} {amp_cutoff} {osc}"}


def merge(*ds):
    out = {}
    for d in ds:
        out.update(d)
    return out


# Physics variants (used by the time-domain and the random-vibration programs).
PHYS = {
    "stress_lo": {STRESS: "1 1e-3 0.0 6.5 4.0 0.0"},
    "stress_hi": {STRESS: "1 1e5 0.0 6.5 4.0 0.0"},
    "stress_0": {STRESS: "1 0.0 0.0 6.5 4.0 0.0"},
    "stress_neg": {STRESS: "1 -100.0 0.0 6.5 4.0 0.0"},
    "stress_dm5": {STRESS: "1 171.9 5.0 6.5 4.0 0.0"},
    "kappa_0": {KAPPA: "0.0 0.0 0.0 6.0"},
    "kappa_1": {KAPPA: "0.0 1.0 0.0 6.0"},
    "kappa_neg": {KAPPA: "0.0 -0.05 0.0 6.0"},
    "kappa_dk": {KAPPA: "0.0 0.006 1.0 6.0"},
    "fmax_tiny": {KAPPA: "0.001 0.0 0.0 6.0"},
    "fmax_kappa": {KAPPA: "0.5 0.5 0.0 6.0"},
    "q_tiny": {Q: "1.0 1.0 0.5 1.0 1.0 1.0 1.0 0.5 3.5"},
    "q_huge": {Q: "1.0 1e9 0.5 1.0 1.0 1.0 1e9 0.5 3.5"},
    "q_zero": {Q: "1.0 0.0 0.5 1.0 1.0 1.0 0.0 0.5 3.5"},
    "q_s0": {Q: "1.0 410 0.0 1.0 1.0 1.0 410 0.0 3.5"},
    "q_s5": {Q: "1.0 410 5.0 1.0 1.0 1.0 410 5.0 3.5"},
    "q_cq0": {Q: "1.0 410 0.5 1.0 1.0 1.0 410 0.5 0.0"},
    "qs_q0_tiny": {Q: "-1.0 1.0 0.5 0.0 5.0 0.0 0.0 0.0 3.5"},
    "qs_q0_huge": {Q: "-1.0 1e9 0.5 0.0 5.0 0.0 0.0 0.0 3.5"},
    "qs_eta0": {Q: "-1.0 205.4 0.0 0.0 5.1278 0.0 0.0 0.0 3.5"},
    "qs_eta2": {Q: "-1.0 205.4 2.0 0.0 5.1278 0.0 0.0 0.0 3.5"},
    "qs_eta_big": {Q: "-1.0 205.4 20.0 20.0 5.0 0.0 0.0 0.0 3.5"},
    "gs_0": {SEG1: "1.0 0.0 0.0 6.5", SEG2: "50.0 0.0 0.0 6.5"},
    "gs_m3": {SEG1: "1.0 -3.0 0.0 6.5", SEG2: "50.0 -3.0 0.0 6.5"},
    "gs_p2": {SEG1: "1.0 2.0 0.0 6.5", SEG2: "50.0 2.0 0.0 6.5"},
    "gs_rref0": {RREF: "0.0"},
    "gs_rref_big": {RREF: "1e6"},
    "gs_1seg": {NSEG: "1", SEG2: None},
    "gs_rlow_big": {SEG1: "1e5 -1.0 0.0 6.5", SEG2: "2e5 -0.5 0.0 6.5"},
    "gs_m_dep": {SEG1: "1.0 -1.0 -1.0 6.5", SEG2: "50.0 -0.5 0.5 6.5"},
    "rho_lo": {RHO: "0.001 3.6 0.71 0.55 2.0"},
    "rho_hi": {RHO: "1e6 3.6 0.71 0.55 2.0"},
    "rho_0": {RHO: "0.0 3.6 0.71 0.55 2.0"},
    "beta_lo": {RHO: "2.8 0.01 0.71 0.55 2.0"},
    "beta_hi": {RHO: "2.8 100.0 0.71 0.55 2.0"},
    "beta_0": {RHO: "2.8 0.0 0.71 0.55 2.0"},
    "prtitn_0": {RHO: "2.8 3.6 0.0 0.55 2.0"},
    "radpat_0": {RHO: "2.8 3.6 0.71 0.0 2.0"},
    "fs_0": {RHO: "2.8 3.6 0.71 0.55 0.0"},
    "amp_ones": amps([(0.001, 1.0), (100.0, 1.0)]),
    "amp_zeros": amps([(0.001, 0.0), (100.0, 0.0)]),
    "amp_single": amps([(1.0, 2.0)]),
    "amp_single0": amps([(1.0, 0.0)]),
    "amp_narrow": amps([(1.0, 1.0), (1.0, 5.0)]),
    "amp_neg": amps([(0.001, -1.0), (100.0, 1.0)]),
    "amp_f0": amps([(0.0, 1.0), (10.0, 2.0)]),
    "amp_big": amps([(0.001, 1e30), (100.0, 1e30)]),
    "fcut_above_hcut": merge({FCUT: "60.0 8"}, {HCUT: "1 25.0 50.0 1.0"}),
    "fcut_hc_cross": merge({FCUT: "30.0 8"}, {HCUT: "2 10.0 20.0 1.0"}),
    "hcut_f1_gt_f2": {HCUT: "1 50.0 25.0 1.0"},
    "hcut_f1_eq_f2": {HCUT: "1 25.0 25.0 1.0"},
    "hcut_eta0": {HCUT: "1 25.0 50.0 0.0"},
    "hcut2_eta_big": {HCUT: "2 25.0 50.0 50.0"},
    "hcut_zero": {HCUT: "1 0.0 0.0 1.0"},
    "fcut_n0": {FCUT: "1.0 0"},
    "fcut_n1": {FCUT: "1.0 1"},
    "fcut_n100": {FCUT: "1.0 100"},
    "fcut_neg": {FCUT: "-1.0 8"},
    "fcut_small": {FCUT: "0.01 8"},
    "fcut_big": {FCUT: "1000.0 8"},
    "fff_huge": {FFF: "1 1 100.0 1.0 0.0 0.0 0.0"},
    "fff_neg": {FFF: "1 1 -100.0 1.0 0.0 0.0 0.0"},
    "fff_none": {FFF: "0 0 0.0 0.0 0.0 0.0 0.0"},
    "fff_add": {FFF: "2 1 1.0 0.5 0.0 0.0 0.0"},
    "fff_n3_dm0": {FFF: "1 3 -1.8276 0.43 -0.5126 0.235 0.0"},
    "shape_pf0": {SHAPE: "1 0.0 0.0 0.0 0.0"},
    "shape_pd0": {SHAPE: "1 2.0 0.0 0.0 0.0"},
    "shape_big": {SHAPE: "1 50.0 50.0 0.0 0.0"},
    "shape_neg": {SHAPE: "1 -2.0 1.0 0.0 0.0"},
    "src2_stress0": {SHAPE: "2 2.0 1.0 0.0 0.0", STRESS: "1 0.0 0.0 6.5 4.0 0.0"},
    "src3": {SHAPE: "3 2.0 1.0 0.0 0.0"},
    "src13": {SHAPE: "13 2.0 1.0 0.0 0.0"},
    "src11_zero": {SHAPE: "11 4.0 0.25 4.0 0.25", SCALING: "0.0 0.0 0.0 0.0 0.0 0.0"},
    "src12_eps": {SHAPE: "12 2.0 1.0 2.0 1.0", SCALING: "2.41 -0.533 0.0 2.52 -0.637 0.0"},
    "wsrc_0": {WSRC: "0.0 0.0"},
    "wsrc_big": {WSRC: "1e6 1e6"},
    "dur_zero": {DURN: "2", DURN + 1: "0.0 0.0", DURN + 2: "1.0 0.0", DURN + 3: "0.0",
                 **{ln: None for ln in range(DURN + 4, DURL + 1)}},
    "dur_slope_neg": {DURL: "-0.5"},
    "gopt1": {GOPT: "1"},
    "gopt4_h0": {GOPT: "4", DMB: "0.0 0.0 0.0 0.0 0.0 0.0"},
    "gopt2_extreme": {GOPT: "2", DMB: "1.0 -3.0 0.0 -3.0 1.0 1.0"},
    "gopt2_f12": {GOPT: "2", DMB: "40.0 -1.0 -1.5 -0.5 5.0 1.0"},
    "gopt6_gamma0": {GOPT: "6", NSEG: "0", SEG1: "-0.0 40.0 0.0 1.2", SEG2: None},
    "gopt7_rt0": {GOPT: "7", NSEG: "0", SEG1: "-1.1611 0.0 -0.5", SEG2: None},
    # random vibration parameters
    "rv_zup0": rvp(zup=0.0),
    "rv_zup_tiny": rvp(zup=1e-3),
    "rv_zup_big": rvp(zup=1e3),
    "rv_eps_loose": rvp(eps_int=1.0),
    "rv_eps_01": rvp(eps_int=0.1),
    "rv_eps_tight": rvp(eps_int=1e-9),
    "rv_eps_0": rvp(eps_int=0.0),
    "rv_cut0": rvp(amp_cutoff=0.0),
    "rv_cut1": rvp(amp_cutoff=1.0),
    "rv_cut_big": rvp(amp_cutoff=1e3),
    "rv_osc0": rvp(osc=0),
    "rv_osc1": rvp(osc=1),
    "rv_osc2": rvp(osc=2),
    "rv_osc3": rvp(osc=3),
    "rv_osc5": rvp(osc=5),
    "rv_osc_neg": rvp(osc=-1),
    "rv_osc6": rvp(osc=6),
    # time-domain timing and window parameters
    "td_dt_tiny": tim(dt=1e-4),
    "td_dt_big": tim(dt=100.0),
    "td_dt_med": tim(dt=0.5),
    "td_dt_0": tim(dt=0.0),
    "td_dt_neg": tim(dt=-0.01),
    "td_tshift0": tim(tshift=0.0),
    "td_tshift_neg": tim(tshift=-5.0),
    "td_tshift_big": tim(tshift=1000.0),
    "td_durf0": tim(dur_fctr=0.0),
    "td_durf_small": tim(dur_fctr=0.1),
    "td_durf_neg": tim(dur_fctr=-1.0),
    "td_durf_big": tim(dur_fctr=50.0),
    "td_seed0": tim(seed=0.0),
    "td_seed1": tim(seed=1.0),
    "td_seed_max": tim(seed=2147483646.0),
    "td_seed_neg": tim(seed=-5.0),
    "td_seed_big": tim(seed=1e10),
    "td_seed_frac": tim(seed=7.9),
    "td_unif": tim(iran=1),
    "td_unif_seed0": tim(iran=1, seed=0.0),
    "td_unif_seed_max": tim(iran=1, seed=2147483646.0),
    "td_unif_seed_neg": tim(iran=1, seed=-3.0),
    "td_iran2": tim(iran=2),
    "td_box": win(idx=0),
    "td_box_tapr0": win(idx=0, tapr=0.0),
    "td_box_tapr1": win(idx=0, tapr=1.0),
    "td_box_tapr_big": win(idx=0, tapr=3.0),
    "td_box_tapr_neg": win(idx=0, tapr=-0.5),
    "td_exp_eps0": win(eps=0.0),
    "td_exp_eps1": win(eps=1.0),
    "td_exp_eps_big": win(eps=5.0),
    "td_exp_eta0": win(eta=0.0),
    "td_exp_eta1": win(eta=1.0),
    "td_exp_eta_big": win(eta=100.0),
    "td_exp_tb2te0": win(f_tb2te=0.0),
    "td_exp_tb2te_big": win(f_tb2te=1000.0),
    "td_exp_te0": win(f_te=0.0),
    "td_exp_te_small": win(f_te=0.001),
    "td_exp_te_big": win(f_te=100.0),
    "td_idx2": win(idx=2),
}


def write_params():
    out = HERE / "params"
    out.mkdir(exist_ok=True)
    labels = dict(PHYS)
    labels["base"] = {}
    labels["td"] = {}
    base_td = tim()
    for label, edits in labels.items():
        lines = list(BASE)
        # pars file names without a folder (the programs open them relative to the working folder, which holds copies)
        lines[PARS1 - 1] = "  bt15_wna_acr_trms4osc.dk_rms2pk.pars"
        lines[PARS2 - 1] = "  bt15_ena_scr_trms4osc.dk_rms2pk.pars"
        allx = {**base_td, **edits}
        for ln, new in allx.items():
            if new is not None:
                lines[ln - 1] = new
        text = "\n".join(l for i, l in enumerate(lines, 1) if allx.get(i, "") is not None) + "\n"
        (out / f"x_{label}.params").write_bytes(text.encode())
    return list(labels)


CASES = []  # (program, name, ctl text, [params files])


def add(prog, name, ctl, params):
    CASES.append((prog, name, ctl, params if isinstance(params, list) else [params]))


def P(label):
    return f"x_{label}.params"


def tag(x):
    return str(x).replace("-", "m").replace(".", "p")


# ----------------------------------------------------------------------------- a_ts_drvr
def ats_ctl(params, M, R, nsims="2 1 2", stem="x_"):
    return ("!Control file for program a_ts_drvr\n!Comment:\n extreme case\n!Name of Summary File:\n x.sum\n"
            f"!Name of File with Input Parameters:\n {params}\n!Stem name for smc files.\n {stem}\n"
            f"! M, R:\n {M} {R}\n!Total number of simulations, number of first simulation to save, number to save:\n {nsims}\n")


def build_ats():
    for M in (-1, 0, 0.5, 9.5, 10, 10.5):
        add("a_ts_drvr", f"mag_{tag(M)}", ats_ctl(P("td"), M, 20.0), P("td"))
    for M in (-1, 0, 9.5, 10):
        add("a_ts_drvr", f"mag_{tag(M)}_dt1e-4_r1", ats_ctl(P("td_dt_tiny"), M, 1.0), P("td_dt_tiny"))
    for R in (0.0, 1e-3, 1.0):
        add("a_ts_drvr", f"dist_{tag(R)}", ats_ctl(P("td"), 5.0, R), P("td"))
    add("a_ts_drvr", "dist_1e5", ats_ctl(P("td_dt_med"), 5.0, 1e5), P("td_dt_med"))
    add("a_ts_drvr", "dist_neg", ats_ctl(P("td"), 5.0, -20.0), P("td"))
    add("a_ts_drvr", "dist_1e5_m0", ats_ctl(P("td_dt_big"), 0.0, 1e5), P("td_dt_big"))
    add("a_ts_drvr", "dist_0_m9", ats_ctl(P("td"), 9.5, 0.0), P("td"))
    for lab in PHYS:
        if lab.startswith("rv_"):
            continue
        add("a_ts_drvr", f"p_{lab}", ats_ctl(P(lab), 5.0, 20.0), P(lab))
    add("a_ts_drvr", "nsims_1", ats_ctl(P("td"), 5.0, 20.0, "1 1 1"), P("td"))
    add("a_ts_drvr", "nsims_0", ats_ctl(P("td"), 5.0, 20.0, "0 1 1"), P("td"))
    add("a_ts_drvr", "nsims_neg", ats_ctl(P("td"), 5.0, 20.0, "-1 1 1"), P("td"))
    add("a_ts_drvr", "save_0", ats_ctl(P("td"), 5.0, 20.0, "2 1 0"), P("td"))
    add("a_ts_drvr", "save_start_beyond", ats_ctl(P("td"), 5.0, 20.0, "2 5 2"), P("td"))
    add("a_ts_drvr", "save_more_than_nsims", ats_ctl(P("td"), 5.0, 20.0, "2 1 9"), P("td"))
    add("a_ts_drvr", "m_nonnumber", ats_ctl(P("td"), "abc", 20.0), P("td"))
    full = ats_ctl(P("td"), 5.0, 20.0)
    add("a_ts_drvr", "ctl_no_nsims", full[:full.index("!Total number")], P("td"))
    add("a_ts_drvr", "ctl_r_missing", full.replace(" 5.0 20.0\n", " 5.0\n"), P("td"))
    add("a_ts_drvr", "ctl_nsims_real", full.replace(" 2 1 2\n", " 2.5 1 2\n"), P("td"))
    add("a_ts_drvr", "ctl_nsims_short", full.replace(" 2 1 2\n", " 2\n"), P("td"))
    add("a_ts_drvr", "ctl_no_params_file", full.replace(P("td"), "nonexistent.params"), P("td"))
    add("a_ts_drvr", "ctl_empty_stem", full.replace(" x_\n", "\n"), P("td"))
    add("a_ts_drvr", "m_nan", ats_ctl(P("td"), "NaN", 20.0), P("td"))
    add("a_ts_drvr", "m_inf", ats_ctl(P("td"), "Infinity", 20.0), P("td"))
    add("a_ts_drvr", "r_nan", ats_ctl(P("td"), 5.0, "NaN"), P("td"))
    add("a_ts_drvr", "m_huge_1e30", ats_ctl(P("td"), 1e30, 20.0), P("td"))


# ----------------------------------------------------------------------------- gm_rv_drvr
def gmrv_ctl(params, M=5.0, R=20.0, psv=True, per=(0.5,), damp=0.05, logsp=None, pavd=False, more=()):
    """Standard input of gm_rv_drvr. per: individual periods; logsp: (perlow, perhigh, nper)."""
    L = ["extreme case", params, "x.sum"]
    if not psv:
        L.append("n")
    elif logsp is None:
        L += ["y", "y", f"{damp} {len(per)}", " ".join(str(p) for p in per)]
    else:
        L += ["y", "n", "n", f"{damp} {logsp[0]} {logsp[1]} {logsp[2]}"]
    L += [str(M), str(R)]
    if psv:
        L.append("x.col")
        if logsp is not None:
            L.append("y" if pavd else "n")
            if pavd:
                L.append("x_pavd.col")
    for k, (m2, r2) in enumerate(more):
        L += ["y", str(m2), str(r2)]
        if psv:
            L.append(f"x{k}.col")
            if logsp is not None:
                L.append("n")
    L.append("n")
    return "\n".join(L) + "\n"


def build_gmrv():
    b = P("base")
    for M in (-1, 0, 9.5, 10):
        add("gm_rv_drvr", f"mag_{tag(M)}", gmrv_ctl(b, M, 20.0, per=(0.1, 1.0)), b)
    for R in (0.0, 1e-3, 1e5):
        add("gm_rv_drvr", f"dist_{tag(R)}", gmrv_ctl(b, 5.0, R, per=(0.1, 1.0)), b)
    add("gm_rv_drvr", "dist_neg", gmrv_ctl(b, 5.0, -20.0, per=(0.5,)), b)
    add("gm_rv_drvr", "m9_r0_noosc", gmrv_ctl(b, 9.5, 0.0, psv=False), b)
    add("gm_rv_drvr", "m_m1_r1e5_noosc", gmrv_ctl(b, -1.0, 1e5, psv=False), b)
    for per in (1e-4, 1e-3, 1e4, 1e6, 0.0, -1.0):
        add("gm_rv_drvr", f"per_{tag(per)}", gmrv_ctl(b, 5.0, 20.0, per=(per,)), b)
    for damp in (0.0, 1.0, 0.999, 2.0, -0.05):
        add("gm_rv_drvr", f"damp_{tag(damp)}", gmrv_ctl(b, 5.0, 20.0, per=(0.2, 2.0), damp=damp), b)
    add("gm_rv_drvr", "per_logsp_extreme", gmrv_ctl(b, 5.0, 20.0, logsp=(1e-4, 1e4, 3), pavd=True), b)
    add("gm_rv_drvr", "per_logsp_nper1", gmrv_ctl(b, 5.0, 20.0, logsp=(0.5, 2.0, 1), pavd=True), b)
    add("gm_rv_drvr", "per_logsp_rev", gmrv_ctl(b, 5.0, 20.0, logsp=(10.0, 0.1, 3), pavd=True), b)
    add("gm_rv_drvr", "per_logsp_equal", gmrv_ctl(b, 5.0, 20.0, logsp=(1.0, 1.0, 3), pavd=True), b)
    add("gm_rv_drvr", "two_mr", gmrv_ctl(b, 5.0, 20.0, per=(0.5,), more=[(-1.0, 1e-3), (9.5, 1e5)]), b)
    for lab in PHYS:
        if lab.startswith("td_"):
            continue
        add("gm_rv_drvr", f"p_{lab}", gmrv_ctl(P(lab), 5.0, 20.0, per=(0.2,)), P(lab))
    for lab in ("stress_lo", "stress_hi", "kappa_1", "q_tiny", "q_huge", "gs_m3", "amp_zeros", "rv_osc0", "rv_osc5",
                "rv_eps_loose", "rv_eps_tight"):
        add("gm_rv_drvr", f"p_{lab}_m9_r1e3", gmrv_ctl(P(lab), 9.5, 1000.0, per=(0.2, 5.0)), P(lab))
        add("gm_rv_drvr", f"p_{lab}_m0_r1", gmrv_ctl(P(lab), 0.0, 1.0, per=(0.05, 5.0)), P(lab))


# ----------------------------------------------------------------------------- fas_drvr
def fas_ctl(params, freqs=None, flog=None, psv=None, M=5.0, R=20.0, more=()):
    """psv: None, (damp, [periods]) individual, or (damp, perlow, perhigh, nper) log-spaced."""
    L = ["extreme case", params, "x.sum"]
    if freqs is not None:
        L += ["y", str(len(freqs))] + [str(f) for f in freqs]
    else:
        L += ["n", f"{flog[0]} {flog[1]} {flog[2]}"]
    if psv is None:
        L.append("n")
    elif isinstance(psv[1], (list, tuple)):
        L += ["y", "y", f"{psv[0]} {len(psv[1])}"] + [str(p) for p in psv[1]]
    else:
        L += ["y", "n", f"{psv[0]} {psv[1]} {psv[2]} {psv[3]}"]
    L += [str(R), str(M), "x.col"]
    for k, (r2, m2) in enumerate(more):
        L += ["y", str(r2), str(m2), f"x{k}.col"]
    L.append("n")
    return "\n".join(L) + "\n"


def build_fas():
    b = P("base")
    base_f = [0.1, 1.0, 10.0]
    for M in (-1, 0, 9.5, 10):
        add("fas_drvr", f"mag_{tag(M)}", fas_ctl(b, base_f, psv=(0.05, [0.5]), M=M), b)
    for R in (0.0, 1e-3, 1e5, -5.0):
        add("fas_drvr", f"dist_{tag(R)}", fas_ctl(b, base_f, psv=(0.05, [0.5]), R=R), b)
    for fr in ([0.0], [1e-6], [1e-3], [-1.0], [1e3], [1e6], [1e10], [1e30], [0.0, 1e-30, 1e30]):
        add("fas_drvr", "freq_" + "_".join(tag(f"{x:g}") for x in fr), fas_ctl(b, fr, psv=None), b)
    for fl in ((1e-3, 1e3, 5), (1e-6, 1e6, 4), (1.0, 1.0, 3), (1.0, 10.0, 1), (1.0, 10.0, 2), (10.0, 1.0, 3), (-1.0, 10.0, 3),
               (1.0, -10.0, 3), (1.0, 10.0, 0), (1e-3, 1e-3, 2)):
        add("fas_drvr", "flog_" + "_".join(tag(f"{x:g}") for x in fl), fas_ctl(b, flog=fl, psv=None), b)
    for per in (1e-4, 1e4, 0.0, -1.0, 1e-30, 1e30):
        add("fas_drvr", f"per_{tag(f'{per:g}')}", fas_ctl(b, base_f, psv=(0.05, [per])), b)
    for d in (0.0, 1.0, 0.999, 5.0, -0.1):
        add("fas_drvr", f"damp_{tag(d)}", fas_ctl(b, base_f, psv=(d, [0.1, 2.0])), b)
    add("fas_drvr", "per_logsp_extreme", fas_ctl(b, base_f, psv=(0.05, 1e-4, 1e4, 4)), b)
    add("fas_drvr", "per_logsp_nper1", fas_ctl(b, base_f, psv=(0.05, 0.5, 2.0, 1)), b)
    add("fas_drvr", "per_logsp_nper0", fas_ctl(b, base_f, psv=(0.05, 0.5, 2.0, 0)), b)
    add("fas_drvr", "per_ind_nper0", fas_ctl(b, base_f, psv=(0.05, [])), b)
    add("fas_drvr", "nfreq0", fas_ctl(b, [], psv=None), b)
    add("fas_drvr", "two_mr", fas_ctl(b, base_f, psv=(0.05, [0.5]), more=[(0.0, -1.0), (1e5, 9.5)]), b)
    for lab in PHYS:
        if lab.startswith("td_") or lab.startswith("rv_"):
            continue
        add("fas_drvr", f"p_{lab}", fas_ctl(P(lab), [0.01, 1.0, 30.0], psv=(0.05, [0.5])), P(lab))


# ----------------------------------------------------------------------------- tmrsk_loop_rv_drvr
def loop_ctl(params, per_log=None, per_ind=None, mags=None, dists=None, k0=None, stress=None, case_h4=0, mech=1,
             case1="3.75  8.0\n 0.0 -1.706666667 0.303407407\n 7.50  0.0", order="SKTMR", damp=0.05, subset="Y", pgx="Y"):
    L = ["!! Control file for program tmrsk_loop_rv_drvr", "!! Revision date of the control file:", "   03/03/23",
         "!! Name of Summary File:", "x.sum", "!! Comment:", "<comment>", "!! Name of file with SMSIM input parameters:", params,
         "!! Name of Output Column File:", "x.col", "!! Write a subset of usual output information:", subset,
         "!! Character tag:", "tmrs", "!! Fractional damping:", str(damp), "!! Order of loops:", order,
         "!! log-spaced periods (0) or individual periods (1):"]
    if per_log is not None:
        L += ["0", "!! compute pgv and pga also if log-spaced? (Y/N):", pgx, "!! periods:", " ".join(str(x) for x in per_log)]
    else:
        L += ["1", "!! compute pgv and pga also if log-spaced? (Y/N):", pgx, "!! periods:",
              f"{len(per_ind)} " + " ".join(str(x) for x in per_ind)]
    mags = mags or ("i", [5.0])
    L += ["!! magnitudes: individual (1) or linearly spaced (0):"]
    if mags[0] == "i":
        L += ["1", "!! magnitudes:", f"{len(mags[1])} " + " ".join(str(x) for x in mags[1])]
    else:
        L += ["0", "!! magnitudes:", " ".join(str(x) for x in mags[1])]
    k0 = k0 or ("p",)
    L += ["!! k0 from params (-1), log (0), individual (1):"]
    if k0[0] == "p":
        L += ["-1", "!! k0 line:", "1"]
    elif k0[0] == "i":
        L += ["1", "!! k0 line:", f"{len(k0[1])} " + " ".join(str(x) for x in k0[1])]
    else:
        L += ["0", "!! k0 line:", " ".join(str(x) for x in k0[1])]
    dists = dists or ("i", [20.0])
    L += ["!! log-spaced distances (0) or individual (1):"]
    if dists[0] == "i":
        L += ["1", "!! distances:", f"{len(dists[1])} " + " ".join(str(x) for x in dists[1])]
    else:
        L += ["0", "!! distances:", " ".join(str(x) for x in dists[1])]
    L += ["!! case h4rjb2rrup:", str(case_h4), "!! mech:", str(mech), "!! case 1 parameters:", case1]
    stress = stress or ("p",)
    L += ["!! stress from params (-1), log (0), individual (1):"]
    if stress[0] == "p":
        L += ["-1", "!! stress line:", "2 100.0 200.0"]
    elif stress[0] == "i":
        L += ["1", "!! stress line:", f"{len(stress[1])} " + " ".join(str(x) for x in stress[1])]
    else:
        L += ["0", "!! stress line:", " ".join(str(x) for x in stress[1])]
    return "\n".join(L) + "\n\nStop\n"


def build_loop():
    b = P("base")
    prog = "tmrsk_loop_rv_drvr"
    for M in (-1.0, 0.0, 9.5, 10.0):
        add(prog, f"mag_{tag(M)}", loop_ctl(b, per_ind=[-1.0, 0.0, 0.2], mags=("i", [M]), dists=("i", [20.0])), b)
    for R in (0.0, 1e-3, 1e5):
        add(prog, f"dist_{tag(R)}", loop_ctl(b, per_ind=[-1.0, 0.0, 0.2], dists=("i", [R])), b)
    for case in (0, 1, 2):
        for h0 in ("0", "std"):
            c1 = "3.75  0.0\n 0.0 0.0 0.0\n 7.50  0.0" if h0 == "0" else "3.75  8.0\n 0.0 -1.7 0.3\n 7.50  0.0"
            add(prog, f"h4_case{case}_{h0}", loop_ctl(b, per_ind=[0.2], mags=("i", [3.0, 5.0, 9.5]), dists=("i", [0.0, 10.0]),
                                                      case_h4=case, case1=c1), b)
    add(prog, "h4_case3", loop_ctl(b, per_ind=[0.2], case_h4=3), b)
    add(prog, "h4_neg", loop_ctl(b, per_ind=[0.2], case_h4=1, case1="3.75 -50.0\n 0.0 0.0 0.0\n 7.50 -50.0"), b)
    add(prog, "h4_mech3", loop_ctl(b, per_ind=[0.2], case_h4=2, mech=3, mags=("i", [5.0, 7.0])), b)
    for per in (1e-4, 1e4, -3.0, -2.0):
        add(prog, f"per_{tag(per)}", loop_ctl(b, per_ind=[per]), b)
    for d in (0.0, 1.0, 0.999):
        add(prog, f"damp_{tag(d)}", loop_ctl(b, per_ind=[0.2, 2.0], damp=d), b)
    add(prog, "per_log_extreme", loop_ctl(b, per_log=(3, 1e-4, 1e4), pgx="Y"), b)
    add(prog, "per_log_nper1", loop_ctl(b, per_log=(1, 0.5, 2.0), pgx="N"), b)
    add(prog, "stress_ind_extreme", loop_ctl(b, per_ind=[0.2], stress=("i", [1e-3, 1e5])), b)
    add(prog, "stress_log_extreme", loop_ctl(b, per_ind=[0.2], stress=("l", [3, 1e-3, 1e5])), b)
    add(prog, "stress_zero", loop_ctl(b, per_ind=[0.2], stress=("i", [0.0, -5.0])), b)
    add(prog, "k0_ind_extreme", loop_ctl(b, per_ind=[0.2], k0=("i", [0.0, 1.0, -0.01])), b)
    add(prog, "k0_log_extreme", loop_ctl(b, per_ind=[0.2], k0=("l", [3, 1e-3, 1.0])), b)
    add(prog, "mags_lin_ext", loop_ctl(b, per_ind=[0.2], mags=("l", [-1.0, 5.5, 10.0])), b)
    add(prog, "dists_log_ext", loop_ctl(b, per_ind=[0.2], dists=("l", [3, 1e-3, 1e5])), b)
    add(prog, "dists_log_equal", loop_ctl(b, per_ind=[0.2], dists=("l", [3, 10.0, 10.0])), b)
    add(prog, "mags_lin_n1", loop_ctl(b, per_ind=[0.2], mags=("l", [5.0, 1.0, 5.0])), b)
    for order in ("KTMRS", "SKMRT"):
        add(prog, f"order_{order}_ext", loop_ctl(b, per_ind=[0.2], order=order, mags=("i", [-1.0, 9.5]),
                                                 dists=("i", [0.0, 1e5]), stress=("i", [1e-3, 1e5])), b)
    for lab in ("stress_lo", "stress_hi", "kappa_0", "kappa_1", "q_tiny", "q_huge", "q_zero", "qs_eta0", "qs_eta2", "gs_0", "gs_m3",
                "rho_lo", "beta_lo", "amp_zeros", "amp_single", "fff_huge", "fff_none", "rv_zup0", "rv_eps_loose", "rv_eps_tight",
                "rv_osc0", "rv_osc1", "rv_osc2", "rv_osc3", "rv_osc5", "rv_osc6", "rv_cut1", "rv_cut0", "fmax_tiny", "fcut_above_hcut",
                "shape_pf0", "src13", "gopt4_h0"):
        add(prog, f"p_{lab}", loop_ctl(P(lab), per_ind=[-1.0, 0.0, 0.2]), P(lab))
    add(prog, "full_output_ext", loop_ctl(b, per_ind=[1e-4, 1e4], subset="N", mags=("i", [0.0]), dists=("i", [1e-3])), b)


def main():
    write_params()
    build_ats()
    build_gmrv()
    build_fas()
    build_loop()
    ctl = HERE / "ctl"
    rows = []
    for prog, name, text, params in CASES:
        d = ctl / prog
        d.mkdir(parents=True, exist_ok=True)
        (d / f"{name}.ctl").write_bytes(text.encode())
        rows.append(f"{prog}\t{name}\t{','.join(params)}")
    (HERE / "manifest.tsv").write_bytes(("\n".join(rows) + "\n").encode())
    print(len(CASES), "cases")


if __name__ == "__main__":
    main()
