"""Write units_cases.tsv: the unit-level extreme-argument cases for extreme_units_td.exe and extreme_units_rv.exe.

Each line is  id<TAB>exe<TAB>arguments (space separated). build_units.sh runs every line in its own process (so that
SAVE variables and COMMON start fresh and a case that does not terminate does not stop the others), and
test_extreme_units.py reads the same file to call the Python routine with the same arguments.
"""
import itertools
from pathlib import Path

import make_extreme_cases as mk

HERE = Path(__file__).resolve().parent
CASES = []


def add(case_id, exe, *args):
    CASES.append((case_id, exe, [("%r" % a if isinstance(a, float) else str(a)) for a in args]))


def tag(x):
    return str(x).replace("-", "m").replace(".", "p").replace("+", "")


FREQS = [0.0, 1e-6, 1e-3, 0.01, 1.0, 25.0, 1e3, 1e6, 1e30, -1.0]
TD_LABELS = [k for k in mk.PHYS if k.startswith("td_")]
RV_LABELS = [k for k in mk.PHYS if k.startswith("rv_")]
PHYS_LABELS = [k for k in mk.PHYS if not k.startswith(("td_", "rv_"))]


def build():
    # ---- spect_amp and its factors
    for M, R in itertools.product((-1.0, 0.0, 9.5, 10.0), (0.0, 1e-3, 1.0, 1e5, -5.0)):
        add(f"spect_base_M{tag(M)}_R{tag(R)}", "td", "spect", "base", M, R, 1.0, 0.05, len(FREQS), *FREQS)
    for lab in ["base"] + PHYS_LABELS:
        add(f"spect_{lab}", "td", "spect", lab, 5.0, 20.0, 1.0, 0.05, len(FREQS), *FREQS)
        add(f"spect_{lab}_M9_R1e3", "td", "spect", lab, 9.5, 1000.0, 1.0, 0.05, len(FREQS), *FREQS)
    for fosc, damp in [(1e-4, 0.05), (1e4, 0.05), (1.0, 0.0), (1.0, 1.0), (1e-4, 0.0), (1e4, 1.0), (0.0, 0.05), (1.0, 5.0), (1.0, -0.1)]:
        add(f"spect_osc_f{tag(fosc)}_d{tag(damp)}", "td", "spect", "base", 5.0, 20.0, fosc, damp, len(FREQS), *FREQS)
    # ---- acc_ts (one series: grid, summary statistics and samples)
    for lab in TD_LABELS:
        add(f"acc_{lab}", "td", "acc", lab, 5.0, 20.0)
    for lab in ["base", "stress_lo", "stress_hi", "kappa_1", "q_tiny", "q_huge", "gs_m3", "amp_ones", "amp_single", "fcut_above_hcut",
                "hcut_f1_gt_f2", "fcut_n0", "fcut_big", "shape_pf0", "src13", "fff_none", "qs_eta2", "rho_hi", "beta_hi"]:
        add(f"acc_{lab}", "td", "acc", lab, 5.0, 20.0)
    for M, R in [(-1.0, 20.0), (0.0, 1.0), (9.5, 20.0), (10.0, 0.0), (5.0, 1e-3), (5.0, 1e3), (-1.0, 0.0), (9.5, 1e5)]:
        add(f"acc_base_M{tag(M)}_R{tag(R)}", "td", "acc", "td_dt_med", M, R)
    # ---- ran1 and gasdev
    for seed in (0.0, 1.0, 2147483646.0, 2147483647.0, 123.0, -5.0, 1e10, -1e10, 7.9, 3.0e9, 16807.0, 2147483583.0):
        for iran in (0, 1):
            add(f"rng_s{tag(seed)}_i{iran}", "td", "rng", seed, iran, 40)
    # ---- gm_rv / get_motion
    for lab in ["base"] + RV_LABELS:
        add(f"gmrv_{lab}_pga", "rv", "gmrv", lab, 5.0, 20.0, 1, 2, 0.0, 0.05)
        add(f"gmrv_{lab}_osc", "rv", "gmrv", lab, 5.0, 20.0, 2, 0, 0.2, 0.05)
    for M, R in itertools.product((-1.0, 0.0, 9.5, 10.0), (0.0, 1e-3, 1e3, 1e5)):
        add(f"gmrv_base_M{tag(M)}_R{tag(R)}_pgd", "rv", "gmrv", "base", M, R, 1, 0, 0.0, 0.05)
        add(f"gmrv_base_M{tag(M)}_R{tag(R)}_osc", "rv", "gmrv", "base", M, R, 2, 0, 1.0, 0.05)
    for per, damp in itertools.product((1e-4, 1e4), (0.0, 1.0)):
        add(f"gmrv_base_osc_T{tag(per)}_d{tag(damp)}", "rv", "gmrv", "base", 5.0, 20.0, 2, 0, per, damp)
    for per, damp in itertools.product((1e-4, 1e4, 0.0), (0.0, 1.0, 0.05)):
        add(f"gmrv_rv_osc2_T{tag(per)}_d{tag(damp)}", "rv", "gmrv", "rv_osc2", 5.0, 20.0, 2, 0, per, damp)
        add(f"gmrv_rv_osc1_T{tag(per)}_d{tag(damp)}", "rv", "gmrv", "rv_osc1", 5.0, 20.0, 2, 0, per, damp)
    for lab in ["base", "rv_osc0", "rv_osc3", "rv_osc5"]:
        for ia, idva in ((3, 0), (4, 0), (1, 3), (5, 0)):
            add(f"gmrv_{lab}_ia{ia}_idva{idva}", "rv", "gmrv", lab, 5.0, 20.0, ia, idva, 1.0, 0.05)
    for lab in ["stress_lo", "stress_hi", "kappa_0", "kappa_1", "q_tiny", "q_huge", "q_zero", "qs_eta0", "qs_eta2", "gs_0", "gs_m3",
                "rho_lo", "beta_lo", "amp_zeros", "amp_single", "amp_ones", "fff_huge", "fmax_tiny", "fcut_above_hcut", "shape_pf0",
                "src13", "gopt4_h0", "hcut_zero", "wsrc_0", "dur_zero", "gs_rref0", "stress_0", "rho_0", "beta_0"]:
        add(f"gmrv_{lab}_pga", "rv", "gmrv", lab, 5.0, 20.0, 1, 2, 0.0, 0.05)
        add(f"gmrv_{lab}_osc", "rv", "gmrv", lab, 5.0, 20.0, 2, 0, 0.2, 0.05)
    # ---- peak factors and integrals
    anzs = [0.0, 0.5, 1.0, 1.33, 1e-3, 20.0, 1e3, 1e6, 1e10, 1e30, -1.0]
    qs = [0.0, 1e-6, 0.2, 0.5, 1.0, 1.5, 100.0, -0.5]
    for a, q in itertools.product(anzs, qs):
        add(f"pf_a{tag(a)}_q{tag(q)}", "rv", "pf", a, q, 1e-5)
    for tol in (1e-3, 1e-9, 0.0, 1.0, 10.0, -1.0, 1e-12):
        add(f"pf_tol{tag(tol)}", "rv", "pf", 20.0, 0.2, tol)
    for pf, q, a in itertools.product((0.0, 1e-6, 0.5, 6.0, 100.0, -1.0, 1e30), (0.0, 0.5, 1.0, 100.0), (0.0, 1.33, 1e3, 1e10)):
        add(f"pdf_p{tag(pf)}_q{tag(q)}_a{tag(a)}", "rv", "pdf", pf, q, a)
    ans = [0.0, 0.5, 1.0, 1.002, 100.0, 1e5, 1e10, 1e30, -1.0]
    xis = [0.0, 1e-6, 0.5, 0.999, 1.0, 1.5, -1.0]
    for a, xi in itertools.product(ans, xis):
        add(f"cl68_a{tag(a)}_x{tag(xi)}", "rv", "cl68", a, xi, 10.0)
    for zup in (0.0, 1.0, 100.0, 1e3, 0.05, -1.0):
        add(f"cl68_zup{tag(zup)}", "rv", "cl68", 50.0, 0.9, zup)
    for fm, ak, amc in itertools.product((0.0, 1e-3, 25.0, 1e6), (0.0, 1e-3, 1.0, -0.05), (1e-3, 0.0, 1.0, 1e3, -1.0)):
        add(f"fup_f{tag(fm)}_k{tag(ak)}_c{tag(amc)}", "rv", "fup", fm, ak, amc)
    # ---- list-directed output of non-finite values, locate, get_npw2, rs_calc (rdrvaa) on degenerate arguments
    add("ldreal_special", "td", "ldreal", "Infinity", "-Infinity", "NaN", 0.0, 1.0, 1e-3, 1e30, -1e30, 1e10)
    nan, inf = "NaN", "Infinity"
    tables = {"asc": [1.0, 2.0, 3.0, 4.0], "desc": [4.0, 3.0, 2.0, 1.0], "unsorted": [3.0, 1.0, 4.0, 2.0], "nan_mid": [1.0, nan, 3.0, 4.0],
              "nan_first": [nan, 2.0, 3.0, 4.0], "nan_last": [1.0, 2.0, 3.0, nan], "equal": [2.0, 2.0, 2.0, 2.0], "one": [5.0]}
    for tn, tb in tables.items():
        for xv in (0.0, 1.0, 2.5, 4.0, 5.0, nan, inf, -inf if False else "-Infinity", 3.0):
            add(f"locate_{tn}_x{tag(xv)}", "td", "locate", len(tb), *tb, xv)
    for npts in (0, -1, -100, 1, 2, 3, 1000, 131072, 131073, -131073):
        for sg in (1.0, -1.0, 0.0):
            add(f"npw2_n{tag(npts)}_s{tag(sg)}", "td", "npw2", npts, sg)
    acc = [0.0, 1.0, -2.0, 3.0, -1.0, 0.5, 0.0, 2.0]
    for om, dm, dtv in [(6.28, 0.05, 0.01), (0.0, 0.05, 0.01), (6.28, 1.0, 0.01), (6.28, 1.5, 0.01), (6.28, 0.0, 0.01), (6.28, 0.05, 0.0),
                        (-6.28, 0.05, 0.01), (1e-4, 0.05, 0.01), (1e4, 0.05, 0.01), (6.28, -0.05, 0.01), (6.28, 0.999999, 0.01), (1e30, 0.05, 0.01)]:
        add(f"rs_o{tag(om)}_d{tag(dm)}_t{tag(dtv)}", "td", "rs", om, dm, dtv, len(acc), *acc)
    add("rs_nan_acc", "td", "rs", 6.28, 0.05, 0.01, 4, 1.0, nan, 2.0, 1.0)
    add("rs_nan_first", "td", "rs", 6.28, 0.05, 0.01, 4, nan, 1.0, 2.0, 1.0)
    add("rs_one_sample", "td", "rs", 6.28, 0.05, 0.01, 1, 1.0)
    # ---- Boore-Thompson tables
    for pd, M, R, dmp in itertools.product((1e-6, 1.0, 1e6, 0.0), (3.0, 5.0, 8.0, 10.0), (0.0, 1.0, 100.0, 1e5), (0.0, 0.05, 1.0)):
        add(f"drms_p{tag(pd)}_M{tag(M)}_R{tag(R)}_d{tag(dmp)}", "rv", "drms", "base", pd, M, R, dmp)
    for M, R in itertools.product((-1.0, 3.0, 5.0, 8.0, 8.5, 10.0), (0.0, 1e-3, 1.0, 100.0, 1262.0, 1e5)):
        add(f"tdrv_M{tag(M)}_R{tag(R)}", "rv", "tdrv", "base", M, R)


def main():
    mk.main()  # the params files
    build()
    text = "".join(f"{i}\t{e}\t{' '.join(a)}\n" for i, e, a in CASES)
    (HERE / "units_cases.tsv").write_bytes(text.encode())
    print(len(CASES), "unit cases")


if __name__ == "__main__":
    main()
