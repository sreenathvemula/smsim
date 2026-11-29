"""Write the control files for the original a_ts_drvr (a_ts_drvr_ctl/<case>.ctl). Params files are given
by their bare names. build_a_ts_drvr.sh copies each one into the run folder (ena.params from
../data/smsim_inputs/run_ena, the others from ../data/variants). The control files do not hold a path."""
from pathlib import Path

HERE = Path(__file__).resolve().parent
ENA = "ena.params"
V = lambda n: f"{n}.params"

# case: (params file, M, R, nsims_total nsims_start nsims2save)
CASES = {
    "ena_m5": (ENA, 5.0, 20.0, "3 1 3"),
    "ena_m6": (ENA, 6.0, 20.0, "3 1 3"),
    "box_m5": (V("td_box"), 5.0, 20.0, "3 1 3"),
    "box_lowcut_m6": (V("td_box_lowcut"), 6.0, 50.0, "2 1 1"),
    "exp_lowcut_m5": (V("td_exp_lowcut"), 5.0, 20.0, "3 1 3"),
    "uniform_m5": (V("td_uniform"), 5.0, 20.0, "3 1 3"),
    "dt01_m6_skip": (V("td_dt01"), 6.0, 20.0, "5 2 2"),
    # gsprd options 1 and 2 with r_ref = 2: gsprd_freq overwrites r1_dmb_gsprd (1) and r_ref (2) in COMMON, so simulation 1 differs
    # from simulations 2 ... (smsim.fast tests this against Fortran)
    "gsprd1_m6": (V("co_gsprd1_rref2"), 6.0, 20.0, "4 1 4"),
    "gsprd2_m6": (V("co_gsprd2_rref2"), 6.0, 20.0, "4 1 4"),
}


def main():
    out = HERE / "a_ts_drvr_ctl"
    out.mkdir(exist_ok=True)
    for name, (params, m, r, ns) in CASES.items():
        text = (f"!Control file for program a_ts_drvr\n!Comment:\n test a_ts_drvr {name}\n"
                f"!Name of Summary File:\n a_ts_drvr.sum\n!Name of File with Input Parameters:\n {params}\n"
                f"!Stem name for smc files.\n {name}_\n! M, R:\n {m} {r}\n"
                f"!Total number of simulations, number of first simulation to save, number to save:\n {ns}\n")
        (out / f"{name}.ctl").write_text(text)


if __name__ == "__main__":
    main()
