"""Python equivalent of the SMSIM program reff (effective distance of a finite fault).

Usage (from the folder that holds the control file, as for the Fortran program)

    python reff.py [reff.ctl] [--outdir DIR]

The control file has the format of control_files/reff.ctl (version 02/17/09). The program writes
<stem>_parameters.out and <stem>_distances.out, where <stem> is the output file stem named in the
control file. The distances file has one line per site with the Joyner-Boore distance d_jb, the
closest distance to the fault plane d_cd2f and the effective distance reff, all in km.

Differences from the Fortran program: the control file name is an argument (the Fortran program
prompts for it, Enter taking reff.ctl), and a root that is not bracketed in zbrent raises
RuntimeError where Fortran pauses and waits for input.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.reff import run_reff  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("ctl", nargs="?", default="reff.ctl", help="control file (default reff.ctl)")
    ap.add_argument("--outdir", default=".", help="folder for the output files")
    args = ap.parse_args(argv)
    if not Path(args.ctl).exists():
        print(" ******* FILE DOES NOT EXIST ******* ")
        return 1
    run_reff(args.ctl, args.outdir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
