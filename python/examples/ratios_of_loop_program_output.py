"""Python equivalent of ratios_of_loop_program_output.for: ratios of two column files written by the same loop
program (tmrsk_loop_rv_drvr, tmrsk_loop_td_drvr or fmrsk_loop_fas_drvr).

    python ratios_of_loop_program_output.py [control_file]    # default ratios_of_loop_program_output.ctl

The control file (revision date 03/03/16) names the summary and output files, the relative accuracy of periods
(and, in the same test, of Rjb and Rps) for two records to match, the program that wrote the files
(1 tmrsk_loop_rv_drvr, 2 tmrsk_loop_td_drvr, 3 fmrsk_loop_fas_drvr), the lines to skip, the columns to read and
the column holding the ground-motion intensity measure for each file, and the two column files. Every pair of
records gives one output line with both files' values and the ratios f1/f2 and f2/f1 and their squares. The
program stops at the first pair whose periods, magnitudes, Rjb or Rps differ. The work is in smsim/ratios.py.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from smsim.fortran_io import StopRun  # noqa: E402,F401
from smsim.ratios import FortranRuntimeError, main, run  # noqa: E402,F401

if __name__ == "__main__":
    main(sys.argv)
