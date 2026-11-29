"""Write the params files and the case list for test_spect.for.

Run by build_all.sh. Each variant is ena.params with a few data lines replaced, so that every option
branch of spect_scale, spect_shape, spect_amp, rmod_calc, gsprd, q and the filters is exercised.
Output: ../data/variants/<label>.params and test_spect.cases ("label location" per line, where
location is smsim:<path under SMSIM_DIR> or data:<path under reference/data>).
Line numbers refer to run_ena/ena.params (1-based, data lines only are replaced).
"""

import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
SMSIM = Path(__file__).resolve().parents[1] / "data" / "smsim_inputs"  # copies of Boore's example inputs (vendor_inputs.sh)
SHAPE, STRESS, SCALING, FFF, GOPT, DMB, NSEG, SEG1, SEG2 = 57, 71, 93, 167, 186, 198, 211, 212, 213
Q, AMPFM, FCUT, HCUT = 236, 299, 301, 305

STOCK = {
    "ena": "smsim:run_ena/ena.params",
    "ofr": "smsim:params_and_pars_files/ofr.params",
    "stafford_opt": "smsim:params_and_pars_files/stafford.optimal_model.params",
    "stafford_conv": "smsim:params_and_pars_files/stafford.convenience_model.params",
    "wna_acr": "smsim:params_and_pars_files/wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params",
    "wna_xfff": "smsim:params_and_pars_files/wna.scf.xfff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params",
}

DMB_HINGE = "40.0 -1.0 -1.5 -0.5 1.0 4.0"
VARIANTS = {
    "src2_joyner": {SHAPE: "2 2.0 1.0 0.0 0.0", STRESS: "1 100.0 0.2 7.0 4.0 0.0"},
    "src3": {SHAPE: "3 2.0 1.0 0.0 0.0"},
    "src4": {SHAPE: "4 2.0 1.0 0.0 0.0"},
    "src5": {SHAPE: "5 2.0 1.0 0.0 0.0"},
    "src6": {SHAPE: "6 2.0 1.0 0.0 0.0"},
    "src7": {SHAPE: "7 2.0 1.0 0.0 0.0"},
    "src8": {SHAPE: "8 2.0 1.0 0.0 0.0"},
    "src9": {SHAPE: "9 2.0 1.0 0.0 0.0"},
    "src10": {SHAPE: "10 2.0 1.0 0.0 0.0"},
    "src11": {SHAPE: "11 4.0 0.25 4.0 0.25", SCALING: "1.0 -0.4 0.0 0.0 0.0 0.0"},
    "src12": {SHAPE: "12 2.0 1.0 2.0 1.0", SCALING: "2.41 -0.533 0.0 2.52 -0.637 0.0"},
    "src13": {SHAPE: "13 2.0 1.0 0.0 0.0"},
    "stress2": {STRESS: "2 26900.0 -5.057 0.652 0.0 0.0"},
    "stress3": {STRESS: "3 3.0 0.4 0.0 0.0 0.0"},
    "stress4": {STRESS: "4 0.0 0.0 0.0 0.0 0.0"},
    "src11_stress3": {SHAPE: "11 4.0 0.25 4.0 0.25", SCALING: "1.0 -0.4 0.0 0.0 0.0 0.0",
                      STRESS: "3 4.5 0.4 0.0 0.0 0.0"},
    "fff_n1": {FFF: "1 1 -1.72 0.43 0.0 0.0 0.0"},
    "fff_n2_iflag2": {FFF: "2 2 -1.72 0.43 -0.405 0.235 0.0"},
    "fff_n999": {FFF: "1 999 -1.72 0.43 -0.405 0.235 3.0"},
    "gsprd1": {GOPT: "1"},
    "gsprd2": {GOPT: "2", DMB: DMB_HINGE},
    "gsprd3": {GOPT: "3"},
    "gsprd4": {GOPT: "4", DMB: "8.0 0.0 0.0 0.0 0.0 0.0"},
    "gsprd5": {GOPT: "5", DMB: "8.0 0.0 0.0 0.0 0.0 0.0"},
    "gsprd6": {GOPT: "6", NSEG: "0", SEG1: "-1.1611 50.0 -0.5 2.0", SEG2: None},
    "gsprd7": {GOPT: "7", NSEG: "0", SEG1: "-1.1611 50.0 -0.5", SEG2: None},
    "q_transition": {Q: "1.0 410 0.5 2.0 8.0 1.0 600 0.3 3.5"},
    "q_eta": {Q: "-2.0 205.4 0.6884 0.1354 5.1278 0.0 0.0 0.0 3.5"},
    "fm_kappa_mag": {AMPFM: "25.0 0.03 0.005 6.0"},
    "lowcut": {FCUT: "0.05 8"},
    "hcut1": {HCUT: "1 25.0 50.0 1.0"},
    "hcut2": {HCUT: "2 25.0 50.0 2.0"},
}


def main():
    out = DATA / "variants"
    out.mkdir(parents=True, exist_ok=True)
    base = (SMSIM / "run_ena" / "ena.params").read_text().splitlines()
    cases = [(k, v) for k, v in STOCK.items()]
    for label, edits in VARIANTS.items():
        lines = list(base)
        for ln, new in edits.items():
            lines[ln - 1] = new
        text = "\n".join(l for i, l in enumerate(lines, 1) if edits.get(i, "") is not None) + "\n"
        (out / f"{label}.params").write_text(text)
        cases.append((label, f"data:variants/{label}.params"))
    (HERE / "test_spect.cases").write_text("".join(f"{k} {v}\n" for k, v in cases))


if __name__ == "__main__":
    main()
