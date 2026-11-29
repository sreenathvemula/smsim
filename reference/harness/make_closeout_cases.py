"""Params variants for test_closeout (written to ../data/variants/co_*.params), made from run_ena/ena.params.
Line numbers are 1-based lines of ena.params (see make_spect_cases.py): 71 stress model, 186 gsprd option,
198 DMB hinge line, 210 r_ref, 236 Q line."""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
SMSIM = Path(__file__).resolve().parents[1] / "data" / "smsim_inputs"  # copies of Boore's example inputs (vendor_inputs.sh)
VARIANTS = {
    "co_stress5": {71: "5 171.9 0.0 6.5 4.0 0.0"},  # no CASE for istress_model 5
    "co_gsprd2_rref2": {186: "2", 198: "40.0 -1.0 -1.5 -0.5 1.0 4.0", 210: "2.0"},
    "co_gsprd1_rref2": {186: "1", 210: "2.0"},
    "co_q_transition": {236: "1.0 410 0.5 2.0 8.0 1.0 600 0.3 3.5"},
    # messages and stops of get_params (line 2 holds the params file date, 326 and 330 the pars file names)
    "co_date_old": {2: "   01/01/20"},
    "co_nlines7": {167: "1 7 -1.8276 0.43 -0.5126 0.235 2.0"},
    "co_nslope2": {301: "0.0 2"},
    "co_nslope6": {301: "0.0 6"},
    "co_nslope12": {301: "0.0 12"},
    "co_hcut3": {305: "3 25.0 50.0 1.0"},
    # STOP statements of the spectrum and time-domain routines
    "co_numsource99": {57: "99 2.0 1.0 0.0 0.0"},
    "co_src12_lowstress": {57: "12 2.0 1.0 2.0 1.0", 93: "2.41 -0.533 0.0 2.52 -0.637 0.0", 71: "1 0.01 0.0 6.5 4.0 0.0"},
    "co_box_dt100": {332: "0 0.05 0.2 0.05 2.12 1.0", 337: "1.3 100.0 50.0 123.0 800 0"},
    "co_exp_tw_lt_dt": {332: "1 0.05 0.2 0.05 2.12 0.1", 337: "1.3 5.0 50.0 123.0 800 0"},
    "co_wna_missing": {326: "         no_wna_here.pars"},
    "co_ena_missing": {330: "         no_ena_here.pars"},
}
base = (SMSIM / "run_ena" / "ena.params").read_text().splitlines()
out = DATA / "variants"
out.mkdir(parents=True, exist_ok=True)
for label, edits in VARIANTS.items():
    lines = list(base)
    for ln, new in edits.items():
        lines[ln - 1] = new
    (out / f"{label}.params").write_text("\n".join(lines) + "\n")
