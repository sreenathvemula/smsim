"""Write the control files (and small input files) for the loop-driver tests.

Run once; the output goes to loops_ctl/<program>/*.ctl and loops_ctl/inputs/. Each control file is read by the
original Fortran program (build_*.sh) and by the Python example (tests/test_*.py).

Each field of a Fortran control file is preceded by at least one comment line (skipcmnt skips one line
unconditionally), so every field here gets a "!" line first.
"""

import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
CTL = HERE / "loops_ctl"
ENA = "ena.params"
M2 = "3.75  0.0\n 0.0 0.0 0.0\n 7.50  0.0"  # case-1 parameters of "no pseudodepth" (m1 h1, c1 c2 c3, m2 h2)
M1QUAD = "3.75 8.0\n 0.0 -1.706666667   0.303407407\n 7.5 0.0"  # quadratic joining h1 = 8 km smoothly


def field(comment, *lines):
    out = [f"!! {comment}"]
    out += [str(ln) for ln in lines]
    return out


def write(path, lines):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


def tmrsk_rv(name, date="03/03/23", sumname=None, msg="<comment>", params=ENA, col=None, less="Y", tag="tmrs",
             damp="0.05", order="SKTMR", iperflag=1, pvpg="Y", per="5 0.01, 0.1, 0.2, 1.0, 2.0", imagflag=1,
             mag="2 5.0 6.5", ik0flag=1, k0="2 0.01 0.04", idistflag=1, r="2 10.0 50.0", case=2, mech=1,
             case1=M2, istressflag=1, stress="2 100.0 200.0", outdir="tmrsk_rv", extra_tail=None):
    L = ["!! Control file for program tmrsk_loop_rv_drvr", "!! Revision date of the control file:"]
    L += [f"   {date}"]
    L += field("Name of Summary File:", sumname or f"{name}.sum")
    L += field("Comment:", msg)
    L += field("Name of file with SMSIM input parameters:", params)
    L += field("Name of Output Column File:", col or f"{name}.col")
    L += field("Write a subset of usual output information:", less)
    L += field("Character tag:", tag)
    L += field("Fractional damping:", damp)
    L += field("Order of loops:", order)
    L += field("log-spaced periods (0) or individual periods (1):", iperflag)
    L += field("compute pgv and pga also if log-spaced? (Y/N):", pvpg)
    L += field("periods:", per)
    L += field("magnitudes: individual (1) or linearly spaced (0):", imagflag)
    L += field("magnitudes:", mag)
    L += field("k0 from params (-1), log (0), individual (1):", ik0flag)
    L += field("k0 line:", k0)
    L += field("log-spaced distances (0) or individual (1):", idistflag)
    L += field("distances:", r)
    L += field("case h4rjb2rrup:", case)
    L += field("mech:", mech)
    L += field("case 1 parameters:", case1)
    L += field("stress from params (-1), log (0), individual (1):", istressflag)
    L += field("stress line:", stress)
    L += ["", "Stop"]
    write(CTL / outdir / f"{name}.ctl", L)


def tskfromloop(name, date="03/02/23", sumname=None, msg="<comment>", params=ENA, col=None, less="Y", tag="tmrs",
                damp="0.05", mrfile="MandRexampleFile.txt", order="KST", iperflag=1, pvpg="Y",
                per="3 0.1 0.2 1.0", ik0flag=1, k0="2 0.01 0.04", case=2, mech=1, case1=M2, istressflag=1,
                stress="2 100.0 200.0", outdir="tsk"):
    L = ["!! Control file for program TSKfromLoop.MRfromFile.rv_drvr", "!! Revision date of the control file:"]
    L += [f"   {date}"]
    L += field("Name of Summary File:", sumname or f"{name}.sum")
    L += field("Comment:", msg)
    L += field("Name of file with SMSIM input parameters:", params)
    L += field("Name of Output Column File:", col or f"{name}.col")
    L += field("Write a subset of usual output information:", less)
    L += field("Character tag:", tag)
    L += field("Fractional damping:", damp)
    L += field("M and R file:", mrfile)
    L += field("Order of loops:", order)
    L += field("log-spaced periods (0) or individual periods (1):", iperflag)
    L += field("compute pgv and pga also if log-spaced? (Y/N):", pvpg)
    L += field("periods:", per)
    L += field("k0 from params (-1), log (0), individual (1):", ik0flag)
    L += field("k0 line:", k0)
    L += field("case h4rjb2rrup:", case)
    L += field("mech:", mech)
    L += field("case 1 parameters:", case1)
    L += field("stress from params (-1), log (0), individual (1):", istressflag)
    L += field("stress line:", stress)
    L += ["", "Stop"]
    write(CTL / outdir / f"{name}.ctl", L)


def sea22(name, date="03/03/23", sumname=None, msg="<comment>", params="stafford.optimal_model.params", col=None,
          samples="Sea_Q0_na_nb_ng_samples.csv", nsamples=3, less="Y", tag="tmrs", damp="0.05", order="STKMR",
          iperflag=1, pvpg="N", per="2 0.1 1.0", imagflag=1, mag="2 5.0 6.5", ik0flag=-1, k0="7 0.0025 0.16",
          idistflag=1, r="2 10.0 50.0", case=2, mech=1, case1=M2, istressflag=-1, stress="4 1.0 1000.0",
          outdir="sea22"):
    L = ["!! Control file for program tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params",
         "!! Revision date of the control file:", f"   {date}"]
    L += field("Name of Summary File:", sumname or f"{name}.sum")
    L += field("Comment:", msg)
    L += field("Name of file with SMSIM input parameters:", params)
    L += field("Name of Output Column File:", col or f"{name}.col")
    L += field("Name of sample file:", samples)
    L += field("nsamples:", nsamples)
    L += field("Write a subset of usual output information:", less)
    L += field("Character tag:", tag)
    L += field("Fractional damping:", damp)
    L += field("Order of loops:", order)
    L += field("log-spaced periods (0) or individual periods (1):", iperflag)
    L += field("compute pgv and pga also if log-spaced? (Y/N):", pvpg)
    L += field("periods:", per)
    L += field("magnitudes: individual (1) or linearly spaced (0):", imagflag)
    L += field("magnitudes:", mag)
    L += field("k0 from params (-1), log (0), individual (1):", ik0flag)
    L += field("k0 line:", k0)
    L += field("log-spaced distances (0) or individual (1):", idistflag)
    L += field("distances:", r)
    L += field("case h4rjb2rrup:", case)
    L += field("case 1 parameters:", case1)
    L += field("stress from params (-1), log (0), individual (1):", istressflag)
    L += field("stress line:", stress)
    L += ["", "Stop"]
    write(CTL / outdir / f"{name}.ctl", L)


def tmrsk_td(name, date="03/03/23", sumname=None, msg="td test", params="ena_td5.params", col=None, less="Y", tag="tmrs",
             damp="0.05", iperflag=1, per="2 0.2 1.0", imagflag=1, mag="1 5.5", ik0flag=1, k0="2 0.01 0.04",
             idistflag=1, r="2 10.0 40.0", case=2, mech=1, case1=M2, istressflag=1, stress="2 100.0 200.0",
             outdir="tmrsk_td"):
    L = ["!! Control file for program tmrsk_loop_td_drvr", "!! Revision date of the control file:", f"   {date}"]
    L += field("Name of Summary File:", sumname or f"{name}.sum")
    L += field("Comment:", msg)
    L += field("Name of file with SMSIM input parameters:", params)
    L += field("Name of Output Column File:", col or f"{name}.col")
    L += field("Write a subset of usual output information:", less)
    L += field("Character tag (first character is skipped by the Fortran read):", tag)
    L += field("Fractional damping:", damp)
    L += field("log-spaced periods (0) or individual periods (1):", iperflag)
    L += field("periods:", per)
    L += field("magnitudes: individual (1) or linearly spaced (0):", imagflag)
    L += field("magnitudes:", mag)
    L += field("k0 from params (-1), log (0), individual (1):", ik0flag)
    L += field("k0 line:", k0)
    L += field("log-spaced distances (0) or individual (1):", idistflag)
    L += field("distances:", r)
    L += field("case h4rjb2rrup:", case)
    L += field("mech:", mech)
    L += field("case 1 parameters:", case1)
    L += field("stress from params (-1), log (0), individual (1):", istressflag)
    L += field("stress line:", stress)
    L += ["", "Stop"]
    write(CTL / outdir / f"{name}.ctl", L)


def fmrsk_fas(name, date="01/24/21", sumname=None, msg="<comment>", params="ofr.params", col=None, tag=" fmrs",
              freqflag="Y", ilog=1, pred="5 0.01, 0.1, 0.2, 1.0, 2.0", imagflag=1, mag="2 5.0 6.5", ik0flag=1,
              k0="2 0.01 0.04", idistflag=1, r="2 10.0 50.0", case=2, case1=M2, istressflag=1,
              stress="2 100.0 200.0", outdir="fmrsk_fas"):
    L = ["!! Control file for program fmrsk_loop_fas_drvr", "!! Revision date of the control file:", f"   {date}"]
    L += field("Name of Summary File:", sumname or f"{name}.sum")
    L += field("Comment:", msg)
    L += field("Name of file with SMSIM input parameters:", params)
    L += field("Name of Output Column File:", col or f"{name}.col")
    L += field("Character tag (first character skipped by the Fortran read):", tag)
    L += field("Are the predictor variables frequencies? (Y/N):", freqflag)
    L += field("log-spaced predictor variables (0) or individual (1):", ilog)
    L += field("predictor variables:", pred)
    L += field("magnitudes: individual (1) or linearly spaced (0):", imagflag)
    L += field("magnitudes:", mag)
    L += field("k0 from params (-1), log (0), individual (1):", ik0flag)
    L += field("k0 line:", k0)
    L += field("log-spaced distances (0) or individual (1):", idistflag)
    L += field("distances:", r)
    L += field("case h4rjb2rrup:", case)
    L += field("case 1 parameters:", case1)
    L += field("stress from params (-1), log (0), individual (1):", istressflag)
    L += field("stress line:", stress)
    L += ["", "Stop"]
    write(CTL / outdir / f"{name}.ctl", L)


SMSIM = Path(__file__).resolve().parents[1] / "data" / "smsim_inputs"  # copies of Boore's example inputs (vendor_inputs.sh)
def copy_inputs():
    """Copy the params and pars files of SMSIM into loops_ctl/inputs. Some params files name the pars files
    with a folder prefix (smsim, with backslashes) that does not exist here, so the prefix is dropped."""
    (CTL / "inputs").mkdir(parents=True, exist_ok=True)
    srcs = [SMSIM / "run_ena" / "ena.params"] + sorted((SMSIM / "params_and_pars_files").glob("*.params"))
    srcs += sorted((SMSIM / "params_and_pars_files").glob("*.pars"))
    for f in srcs:
        text = f.read_text(errors="replace").replace("\\smsim\\", "")
        (CTL / "inputs" / f.name).write_text(text)
    # time-domain variants of ena.params with few simulations (the file has 800), and with uniform noise
    ena = (CTL / "inputs" / "ena.params").read_text()
    assert "123.0 800 0" in ena
    (CTL / "inputs" / "ena_td5.params").write_text(ena.replace("123.0 800 0", "123.0 5 0"))
    (CTL / "inputs" / "ena_td_unif.params").write_text(ena.replace("123.0 800 0", "123.0 3 1"))
    for src, dst in (("wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params", "wna_td3.params"),
                     ("ofr.params", "ofr_td3.params"), ("stafford.optimal_model.params", "stafford_td3.params"),
                     ("stafford.convenience_model.params", "staffordc_td3.params")):
        text = (CTL / "inputs" / src).read_text()
        assert "123.0 800 0" in text
        (CTL / "inputs" / dst).write_text(text.replace("123.0 800 0", "123.0 3 0"))


def main():
    copy_inputs()
    # --- inputs shared by all cases
    write(CTL / "inputs" / "MandRexampleFile.txt",
          ["  M    R", "5.0 10.0", "6.5  30.0"])
    write(CTL / "inputs" / "Sea_Q0_na_nb_ng_samples.csv",
          ["Q0,eta_a,eta_b,eta_g", "300.0, 0.30, 0.05, 6.0", "250.0,0.45,0.10,5.5", "420.0, 0.20, 0.02, 6.5",
           "380.0, 0.35, 0.08, 6.1"])

    # --- tmrsk_loop_rv_drvr: one case per loop order and per branch of the control file
    d = "tmrsk_rv"
    tmrsk_rv("sktmr_less", per="2 0.2 1.0", r="2 10.0 50.0", imagflag=1, mag="2 5.0 6.5")
    tmrsk_rv("perosc_all", per="6 -1.0 0.0 0.2 1.0 -2.0 -3.0", r="1 20.0", mag="1 6.0", ik0flag=-1, k0="1",
             istressflag=-1)
    tmrsk_rv("perosc_all_full", per="6 -1.0 0.0 0.2 1.0 -2.0 -3.0", r="1 20.0", mag="1 6.0", ik0flag=-1, k0="1",
             istressflag=-1, less="N")
    tmrsk_rv("sktrm_full", order="SKTRM", less="N", iperflag=0, per="2 0.1 1.0", pvpg="Y", imagflag=0,
             mag="5.0 1.0 6.0", ik0flag=-1, idistflag=0, r="2 5.0 50.0", case=1, case1=M1QUAD,
             istressflag=0, stress="2 50.0 200.0")
    tmrsk_rv("stkmr_params_stress", order="STKMR", iperflag=0, per="2 0.1 1.0", pvpg="N", ik0flag=0,
             k0="2 0.01 0.04", case=0, istressflag=-1, mag="2 5.5 6.0", tag="abcdefg")
    tmrsk_rv("skmrt_rs", order="SKMRT", case=2, mech=3, per="2 0.2 1.0", tag="ab", istressflag=1,
             stress="2 80.0 150.0")
    tmrsk_rv("ktmrs", order="KTMRS", less="N", per="2 0.2 0.5", case=1, case1="6.0 5.0 0.5 0.1 0.01 7.0 1.0",
             stress="2 80.0 160.0", mag="2 6.0 6.8")
    tmrsk_rv("badorder", order="XYZ")
    tmrsk_rv("badperosc", per="2 0.2 -5.0", mag="1 6.0", ik0flag=-1, k0="1", istressflag=-1, r="1 20.0")
    tmrsk_rv("baddate", date="01/01/01")
    tmrsk_rv("noparams", params="does_not_exist.params")
    tmrsk_rv("sumname_is_params", sumname=ENA)
    tmrsk_rv("colname_is_params", col=ENA, mag="1 6.0", per="1 0.5", ik0flag=-1, k0="1", istressflag=-1,
             r="1 20.0")
    # other params files (finite-fault, gsprd options, Q models, osc_crrctn and so on)
    tmrsk_rv("wna_params", params="wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params",
             per="4 -1.0 0.0 0.2 1.0", mag="2 5.0 6.5", ik0flag=-1, k0="1", istressflag=-1)
    tmrsk_rv("wna_xfff", params="wna.scf.xfff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params",
             per="3 0.2 1.0 3.0", mag="1 6.0", ik0flag=-1, k0="1", istressflag=-1, case=0)
    tmrsk_rv("stafford_optimal", params="stafford.optimal_model.params", per="3 -1.0 0.2 1.0", mag="2 5.0 6.5",
             ik0flag=-1, k0="1", istressflag=-1, case=2)
    tmrsk_rv("stafford_convenience", params="stafford.convenience_model.params", per="3 0.0 0.2 1.0",
             mag="1 6.0", ik0flag=-1, k0="1", istressflag=-1, case=1, case1=M1QUAD)
    tmrsk_rv("ena_k006", params="ena.scf.bt15scr_fff.bs11_atten.bt15_dp.dmb_3kps_amps_aoi_00.k0.006.bt15e_drms.params",
             per="3 -1.0 0.2 1.0", mag="2 5.0 6.5", ik0flag=-1, k0="1", istressflag=-1, case=2)
    tmrsk_rv("ofr", params="ofr.params", per="3 -1.0 0.2 1.0", mag="1 6.0", ik0flag=-1, k0="1", istressflag=-1)

    # --- TSKfromLoop.MRfromFile.rv_drvr
    for order in ("KST", "KTS", "SKT", "STK", "TKS", "TSK"):
        tskfromloop(f"tsk_{order.lower()}", order=order, per="2 0.2 1.0")
    tskfromloop("tsk_perosc", per="5 -1.0 0.0 0.5 -2.0 -3.0", ik0flag=-1, k0="1", istressflag=-1)
    tskfromloop("tsk_log_params", order="TSK", iperflag=0, per="2 0.1 1.0", pvpg="Y", ik0flag=-1, k0="1",
                istressflag=-1, case=1, case1=M1QUAD, less="N", tag="tagtag")
    tskfromloop("tsk_log_stress", order="SKT", iperflag=0, per="2 0.1 1.0", pvpg="N", ik0flag=0, k0="2 0.01 0.04",
                istressflag=0, stress="2 50.0 200.0", case=0)
    tskfromloop("tsk_badorder", order="ABC")
    tskfromloop("tsk_baddate", date="03/03/23")
    tskfromloop("tsk_nomrfile", mrfile="no_such_mr_file.txt")

    # --- the Sea22 sample driver
    sea22("sea_stkmr")
    sea22("sea_sktmr_full", order="SKTMR", less="N", per="3 -1.0 0.2 1.0", ik0flag=1, k0="1 0.02",
          istressflag=-1, tag="tg", nsamples=2)
    sea22("sea_sktrm", order="SKTRM", per="3 0.0 0.2 -2.0", ik0flag=0, k0="2 0.01 0.02", istressflag=-1, nsamples=2)
    sea22("sea_skmrt", order="SKMRT", per="2 0.2 -3.0", istressflag=-1, nsamples=2, case=1, case1=M1QUAD)
    sea22("sea_ktmrs", order="KTMRS", per="2 -1.0 0.2", istressflag=-1, nsamples=2, less="N", case=0)
    sea22("sea_badorder", order="QQQ")
    sea22("sea_nosamples", samples="missing_samples.csv")
    sea22("sea_logperiods", iperflag=0, per="2 0.1 1.0", pvpg="Y", imagflag=0, mag="5.0 1.5 6.5",
          idistflag=0, r="2 10.0 50.0", nsamples=1)

    # --- tmrsk_loop_td_drvr (one M, two R, nsims from the params file, so keep it small)
    tmrsk_td("td_basic")
    tmrsk_td("td_full", less="N", iperflag=0, per="2 0.1 1.0", imagflag=0, mag="5.5 1.0 5.5", ik0flag=-1, k0="1",
             idistflag=0, r="1 20.0 20.0", case=1, case1=M1QUAD, istressflag=0, stress="2 50.0 200.0", tag=" tag12345")
    tmrsk_td("td_nper0", per="0", ik0flag=0, k0="1 0.02 0.02", istressflag=-1, case=0, r="1 15.0")
    tmrsk_td("td_perneg", per="2 0.2 -1.0")
    tmrsk_td("td_badperlog", iperflag=0, per="2 0.0 1.0")
    tmrsk_td("td_baddate", date="03/02/23")
    tmrsk_td("td_uniform", params="ena_td_unif.params", per="1 0.5", r="1 20.0", ik0flag=-1, k0="1",
             istressflag=-1, less="N")
    tmrsk_td("td_nopars", params="no_such.params")
    tmrsk_td("td_wna", params="wna_td3.params", per="2 0.3 2.0", r="2 15.0 60.0", ik0flag=-1, k0="1",
             istressflag=-1, less="N", case=1, case1=M1QUAD)
    tmrsk_td("td_ofr", params="ofr_td3.params", per="1 0.5", r="1 25.0", ik0flag=-1, k0="1", istressflag=1,
             stress="1 120.0", case=0)
    tmrsk_td("td_stafford", params="stafford_td3.params", per="2 0.3 1.0", mag="2 5.0 6.0", r="1 20.0",
             ik0flag=-1, k0="1", istressflag=-1, less="N")
    tmrsk_td("td_staffordc", params="staffordc_td3.params", per="1 0.5", mag="1 6.0", r="1 20.0",
             ik0flag=-1, k0="1", istressflag=-1)
    tmrsk_td("td_longper", per="3 5.0 12.0 150.0", mag="1 6.0", r="1 20.0", ik0flag=-1, k0="1",
             istressflag=-1, less="N")
    tmrsk_td("td_sumname_is_params", sumname="ena_td5.params", per="1 0.5", r="1 20.0", ik0flag=-1, k0="1",
             istressflag=-1, col="ena_td5.params")

    # --- fmrsk_loop_fas_drvr
    fmrsk_fas("fas_freq_ind")
    fmrsk_fas("fas_period_ind", freqflag="N", pred="4 0.05 0.5 1.0 10.0", params=ENA, ik0flag=-1, k0="1",
              istressflag=-1, case=0)
    fmrsk_fas("fas_freq_log", ilog=0, pred="4 0.1 10.0", mag="2 5.0 7.0", ik0flag=0, k0="2 0.01 0.04",
              istressflag=0, stress="2 50.0 200.0", case=1, case1=M1QUAD, tag="  a")
    fmrsk_fas("fas_period_log", freqflag="N", ilog=0, pred="4 0.1 10.0", imagflag=0, mag="5.0 1.0 6.0",
              idistflag=0, r="2 5.0 50.0", params="stafford.optimal_model.params", ik0flag=-1, k0="1",
              istressflag=-1)
    fmrsk_fas("fas_zero", pred="3 0.0 1.0 2.0", ik0flag=-1, k0="1", istressflag=-1, params=ENA)
    fmrsk_fas("fas_neg_freq", pred="3 1.0 -1.0 2.0")
    fmrsk_fas("fas_zero_period", freqflag="N", pred="3 1.0 0.0 2.0")
    fmrsk_fas("fas_baddate", date="03/03/23")
    fmrsk_fas("fas_wna", params="wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params",
              mag="1 6.0", ik0flag=-1, k0="1", istressflag=-1)


if __name__ == "__main__":
    main()
