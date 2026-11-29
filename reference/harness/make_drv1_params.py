"""Write the params files used by the drivers1 end-to-end tests (FAS_DRVR, fas_td_drvr, gm_td_drvr,
tbl_rv_drvr) into ../data/drv1_params/. Every file names the Trms4osc pars files as Boore's params files do, without
a folder (the run folder holds copies of the pars files, see drv1_run.sh) and has a short time-domain timing line (dt 0.01, 3 simulations),
so that the same file serves the random-vibration and the time-domain programs.

  ena.params       run_ena/ena.params
  ena_n1.params    one simulation (standard deviations and sem are zero)
  ena_src3.params  numsource 3 (Atkinson 1993): the printed source line has no stress
  ena_src11.params numsource 11 (two-corner): the printed source line has stress, fa, fb
  fas_drvr.params  copy of ena.params, the default name FAS_DRVR uses for a blank answer
  wna.params       WNA acr params file: other geometric spreading, Q, f_ff and kappa, osc_crrctn 3
"""

import os
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
INPUTS = DATA / "smsim_inputs"  # copies of Boore's example inputs, made by vendor_inputs.sh
TIMING = re.compile(r"^\s*[\d.]+\s+[\d.]+\s+[\d.]+\s+[-\d.]+\s+\d+\s+\d\s*$")


def put(path, text):
    path.write_bytes(text.encode())  # LF line ends on every platform


def prepare(text, timing="    1.0 0.01 5.0 123.0 3 0"):
    lines = text.splitlines()
    out = []
    for ln in lines:
        s = ln.strip()
        if s.endswith(".pars") and not s.startswith("!"):
            ln = "         " + Path(s.replace("\\", "/")).name
        out.append(ln)
    idx = [i for i, ln in enumerate(out) if not ln.lstrip().startswith("!") and TIMING.match(ln)]
    out[idx[-1]] = timing
    return out


def main():
    outdir = DATA / "drv1_params"
    outdir.mkdir(parents=True, exist_ok=True)
    base = prepare((INPUTS / "run_ena" / "ena.params").read_text())
    put(outdir / "ena.params", "\n".join(base) + "\n")
    put(outdir / "fas_drvr.params", "\n".join(base) + "\n")
    n1 = prepare((INPUTS / "run_ena" / "ena.params").read_text(), "    1.0 0.01 5.0 123.0 1 0")
    put(outdir / "ena_n1.params", "\n".join(n1) + "\n")
    src_idx = [i for i, ln in enumerate(base) if re.match(r"^\s*1 2\.0 1\.0 0\.0 0\.0\s*$", ln)]
    assert len(src_idx) == 1, src_idx
    for name, line in (("ena_src3", "     3 2.0 1.0 0.0 0.0"), ("ena_src11", "    11 2.0 0.5 2.0 0.5")):
        lines = list(base)
        lines[src_idx[0]] = line
        put(outdir / f"{name}.params", "\n".join(lines) + "\n")
    wna = (INPUTS / "params_and_pars_files" /
           "wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params").read_text()
    put(outdir / "wna.params", "\n".join(prepare(wna)) + "\n")


if __name__ == "__main__":
    main()
