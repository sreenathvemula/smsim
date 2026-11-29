"""Write the ena.params variants and case lists for the time-domain drivers
(test_td_npts.for and test_ats_stages.for). Run it before build_all.sh test_td_npts test_ats_stages.

Each variant is run_ena/ena.params with the window line (1-based line 332), the low-cut line (301)
or the timing line (337) replaced, so that both windows, the uniform-noise branch, the low-cut
padding of get_npts_for_td_calcs and a coarser dt are exercised.
"""

import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data"
SMSIM = Path(__file__).resolve().parents[1] / "data" / "smsim_inputs"  # copies of Boore's example inputs (vendor_inputs.sh)
WIND, FCUT, TIMING = 332, 301, 337
EXPW = "1 0.05 0.2 0.05 2.12 1.0"
BOXW = "0 0.05 0.2 0.05 2.12 1.0"
VARIANTS = {
    "td_box": {WIND: BOXW},
    "td_box_lowcut": {WIND: BOXW, FCUT: "0.05 8"},
    "td_exp_lowcut": {FCUT: "0.05 8"},
    "td_uniform": {TIMING: "1.3 0.001 50.0 123.0 800 1"},
    "td_dt01": {TIMING: "1.0 0.01 5.0 77.0 800 0", WIND: "1 0.05 0.1 0.01 2.0 1.5"},
}


def main():
    out = DATA / "variants"
    out.mkdir(parents=True, exist_ok=True)
    base = (SMSIM / "run_ena" / "ena.params").read_text().splitlines()
    for label, edits in VARIANTS.items():
        lines = list(base)
        for ln, new in edits.items():
            lines[ln - 1] = new
        (out / f"{label}.params").write_text("\n".join(lines) + "\n")
    npts = [("ena", "data:ena_abs_pars.params")] + [(k, f"data:variants/{k}.params") for k in VARIANTS]
    (HERE / "test_td_npts.cases").write_text("".join(f"{k} {v}\n" for k, v in npts))
    # stage driver: label = <tag>_<magnitude>; R = 20 km in the driver
    stages = [("ena_5.0", "data:ena_abs_pars.params"), ("ena_6.0", "data:ena_abs_pars.params"),
              ("box_5.0", "data:variants/td_box.params"), ("uniform_5.0", "data:variants/td_uniform.params"),
              ("lowcut_5.0", "data:variants/td_exp_lowcut.params"), ("dt01_5.0", "data:variants/td_dt01.params")]
    (HERE / "test_ats_stages.cases").write_text("".join(f"{k} {v}\n" for k, v in stages))


if __name__ == "__main__":
    main()
