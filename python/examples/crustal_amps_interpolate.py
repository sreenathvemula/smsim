"""Python equivalent of the SMSIM program crustal_amps_interpolate.

Usage (from the folder that holds the control file and the amplification table)

    python crustal_amps_interpolate.py [crustal_amps_interpolate.ctl]

The control file has the format of control_files/crustal_amps_interpolate.ctl (date 02/10/15). The
program interpolates the tabulated amplification at log-spaced or listed frequencies, with one of
four interpolation types, and writes f, log10 f, the amplification and the amplification scaled by
sqrt(vel_out dens_out / (vel_in dens_in)) to the output file named in the control file.

Differences from the Fortran program: the control file name is an argument (Fortran prompts for it,
Enter taking crustal_amps_interpolate.ctl). Where Fortran stops, a ValueError is raised.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.crustal_amps import run_crustal_amps_interpolate  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("ctl", nargs="?", default="crustal_amps_interpolate.ctl",
                    help="control file (default crustal_amps_interpolate.ctl)")
    args = ap.parse_args(argv)
    if not Path(args.ctl).exists():
        print(" ******* CONTROL FILE " + args.ctl + " DOES NOT EXIST ******* ")
        return 1
    run_crustal_amps_interpolate(args.ctl)
    return 0


if __name__ == "__main__":
    sys.exit(main())
