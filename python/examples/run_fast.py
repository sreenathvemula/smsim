"""Run one of the example programs with the fast numerics (smsim.fast).

    python run_fast.py <program> [arguments of the program]

for example `python run_fast.py a_ts_drvr a_ts_drvr.ctl` or `python run_fast.py gm_rv_drvr < control.txt`. <program> is the
name of a script in this folder: a_ts_drvr, fas_drvr, fas_td_drvr, gm_td_drvr, gm_add_noise_td, tbl_rv_drvr, gm_rv_drvr,
tmrsk_loop_rv_drvr, tmrsk_loop_td_drvr, fmrsk_loop_fas_drvr, TSKfromLoop_MRfromFile_rv_drvr,
tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params, ratios_of_loop_program_output, reff or crustal_amps_interpolate.
The program, its inputs, its output files and its screen text are those of the script. The numerics, the reading of the inputs
and the writing of the output files are replaced by the functions of smsim.fast (smsim.fast.drivers.use_fast).
"""

import importlib
import inspect
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from smsim.fast.drivers import use_fast  # noqa: E402


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    name = sys.argv[1]
    mod = importlib.import_module(name)
    sys.argv = [name] + sys.argv[2:]
    with use_fast(mod):
        params = list(inspect.signature(mod.main).parameters.values())
        if not params:
            mod.main()  # reads sys.argv itself (a_ts_drvr, gm_add_noise_td)
        elif params[0].default is None:
            mod.main(sys.argv[1:])  # argparse style: reff, crustal_amps_interpolate
        else:
            mod.main(sys.argv)  # main(argv) with argv[0] the program name


if __name__ == "__main__":
    main()
