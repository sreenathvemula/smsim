"""Fast Python equivalent of EXSIM_DMB: the same params file and output files as exsim_dmb.py, computed in float64.

Usage (from the folder that holds the params file and the files it names, as for the Fortran program)

    python exsim_dmb_fast.py [params_file] [--outdir DIR] [--threads N] [--max-gb G] [--no-numba]

With no params_file the program prompts for the name on standard input, as the Fortran program does.
--threads N sets the workers of the Fourier transforms and the numba threads of the response spectra (default 1, 0 = all
cores). The files agree with the Fortran program to the last printed digit or one unit more (see exsim/fast/README_fast.md).
Use exsim_dmb.py when the output must equal the Fortran text digit for digit.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from exsim.fast import run_exsim_fast  # noqa: E402
from exsim.params import read_params  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exsim_dmb import ask_params_name  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("params_file", nargs="?", help="params file (default: ask on standard input)")
    ap.add_argument("--outdir", default=".", help="folder for the output files (default: the current folder)")
    ap.add_argument("--threads", type=int, default=1, help="threads (default 1, 0 = all cores)")
    ap.add_argument("--max-gb", type=float, default=0.75, help="limit of the working arrays in GB (default 0.75)")
    ap.add_argument("--no-numba", action="store_true", help="response spectra with scipy lfilter instead of numba")
    args = ap.parse_args(argv)
    name = args.params_file or ask_params_name(iter(sys.stdin))
    p = read_params(name, read_amps=False)
    run_exsim_fast(p, outdir=args.outdir, threads=args.threads, max_bytes=int(args.max_gb * 2 ** 30),
                   use_numba=not args.no_numba)


if __name__ == "__main__":
    main()
