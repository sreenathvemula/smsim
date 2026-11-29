"""Write the params variant for test_gm_add_noise_td.for: ena.params with a coarse dt and three simulations.

The timing line (1-based line 337) becomes "dur_fctr dt tshift seed nsims iran_type" = 1.0 0.02 2.0 55.0 3 0.
Run it before build_gm_add_noise_td.sh (the script does).
"""
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
SMSIM = Path(__file__).resolve().parents[1] / "data" / "smsim_inputs"  # copies of Boore's example inputs (vendor_inputs.sh)
out = HERE.parent / "data" / "variants"
out.mkdir(parents=True, exist_ok=True)
lines = (SMSIM / "run_ena" / "ena.params").read_text().splitlines()
lines[337 - 1] = "1.0 0.02 2.0 55.0 3 0"
(out / "gan_ena.params").write_text("\n".join(lines) + "\n")
