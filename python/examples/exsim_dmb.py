"""Python equivalent of EXSIM_DMB (D. M. Boore's version of the finite-fault stochastic simulation EXSIM).

Usage (from the folder that holds the params file and the files it names, as for the Fortran program)

    python exsim_dmb.py [params_file] [--outdir DIR]

With no params_file the program prompts for the name on standard input, as the Fortran program does
(Enter alone means exsim_dmb.params, and a name that does not exist is asked for again). The params
file is the 08/16/24 version of exsim_dmb.params. The files written, named after the output stem of the
params file, are listed in exsim.simulate.run_exsim: <stem>_parameters.out, _h_f0.out,
_hypo_info_dur_75_05.out, _distances_psa.out and, if requested in the params file, _times_sNNN.out,
_acc_sNNN.out, _husid_sNNN.out and _psa_fs_sNNN.out for each site.

The files agree token by token with the Fortran program apart from the date and elapsed-time values.
Differences from the Fortran program: with a params_file argument the prompt is not shown.
"""

import argparse
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from exsim.params import read_params  # noqa: E402
from exsim.simulate import run_exsim  # noqa: E402


def ask_params_name(lines):
    """Prompt as the Fortran program does until the named params file exists; returns its name."""
    while True:
        print(" Enter name of input parameter file (Enter = exsim_dmb.params): ")
        line = next(lines, "")
        name = line.rstrip("\r\n")[:200].strip()
        if name[:4].strip() == "":
            name = "exsim_dmb.params"
        if os.path.exists(name):
            return name
        print(" ******* FILE " + name + " DOES NOT EXIST ******* ")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("params_file", nargs="?", help="params file (default: ask on standard input)")
    ap.add_argument("--outdir", default=".", help="folder for the output files (default: the current folder)")
    args = ap.parse_args(argv)
    name = args.params_file or ask_params_name(iter(sys.stdin))
    p = read_params(name, read_amps=False)  # run_exsim reads the amplification files after its first screen line
    run_exsim(p, outdir=args.outdir)


if __name__ == "__main__":
    main()
