"""Write the params variants and the case list for test_rv.for (random-vibration gm_rv driver).

Run before `bash build_all.sh test_rv` (build_all.sh does not call it):
    python make_rv_cases.py
Each variant is a stock params file whose pars-file names are relative to reference/harness, the working folder of
the Fortran drivers (get_params opens them relative to the working folder otherwise: ../data/smsim_inputs/run_ena/...) and, for the ENA variants, osc_crrctn set to 0..5 so that every
oscillator-duration option is exercised. Output: ../data/variants/rv_<label>.params and
test_rv.cases ("label location" per line, location data:<path under reference/data>).
"""

import os
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
SMSIM = Path(__file__).resolve().parents[1] / "data" / "smsim_inputs"  # copies of Boore's example inputs (vendor_inputs.sh)
PARS = {"wna": "bt15_wna_acr_trms4osc.dk_rms2pk.pars", "ena": "bt15_ena_scr_trms4osc.dk_rms2pk.pars"}

RV_LINE = re.compile(r"^(\s*)([0-9.eE+-]+)(\s+)([0-9.eE+-]+)(\s+)([0-9.eE+-]+)(\s+)(\d+)\s*$")


def absolutise(text, folder):
    """Name each pars file with a path relative to reference/harness (folder is a folder of ../data/smsim_inputs)."""
    rel = f"../data/smsim_inputs/{folder.name}"
    for key, name in PARS.items():
        text = re.sub(rf"^(\s*)(?:\\smsim\\)?{re.escape(name)}\s*$", lambda m: f"{m.group(1)}{rel}/{name}", text, flags=re.M)
    return text


def with_rv(text, osc=None, eps=None, zup=None):
    """Replace the 'zup eps_int amp_cutoff osc_crrctn' data line (the line after the RV PARAMS comment)."""
    lines = text.split("\n")
    for i, ln in enumerate(lines):
        if ln.startswith("!RV PARAMS"):
            j = i + 1
            while lines[j].startswith("!"):
                j += 1
            m = RV_LINE.match(lines[j])
            assert m, lines[j]
            z, e, a, o = m.group(2), m.group(4), m.group(6), m.group(8)
            lines[j] = f"    {zup or z} {eps or e}  {a} {osc if osc is not None else o}"
            break
    return "\n".join(lines)


def main():
    out = DATA / "variants"
    out.mkdir(parents=True, exist_ok=True)
    cases = []
    ena = absolutise((SMSIM / "run_ena" / "ena.params").read_text(), SMSIM / "run_ena")
    for osc in range(6):
        (out / f"rv_ena_osc{osc}.params").write_text(with_rv(ena, osc=osc))
        cases.append((f"ena_osc{osc}", f"data:variants/rv_ena_osc{osc}.params"))
    (out / "rv_ena_eps3.params").write_text(with_rv(ena, osc=4, eps="0.001", zup="6.0"))
    cases.append(("ena_eps3", "data:variants/rv_ena_eps3.params"))
    folder = SMSIM / "params_and_pars_files"
    for label, name in [
        ("stafford_opt", "stafford.optimal_model.params"),
        ("wna_acr", "wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params"),
        ("ofr", "ofr.params"),
    ]:
        txt = absolutise((folder / name).read_text(), folder)
        (out / f"rv_{label}.params").write_text(txt)
        cases.append((label, f"data:variants/rv_{label}.params"))
    (HERE / "test_rv.cases").write_text("".join(f"{a} {b}\n" for a, b in cases), newline="\n")


if __name__ == "__main__":
    main()
