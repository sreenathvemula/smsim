"""Write ats_grid_dbg.for: a copy of the original a_ts_drvr.for that writes the values of
Get_Npts_for_TD_Calcs and the source scaling to grid.txt and stops (the original is only read).

Usage: make_ats_grid_dbg.py <out.for>
"""
import os
import sys
from pathlib import Path

SRC = str(Path(os.environ.get("SMSIM_FORTRAN_DIR") or Path(__file__).resolve().parents[4] / "05_boore_software" / "smsim") / "source_code" / "a_ts_drvr.for")
src = open(SRC).read()
old = "call Get_Npts_for_TD_Calcs(nstart, nstop, npw2, te, ntaper)  ! included in td_subs"
assert src.count(old) == 1
new = old + """
      open(unit=77, file='grid.txt', status='replace')
      write(77,'(a,4(1x,i11))') 'ints', nstart, nstop, npw2, ntaper
      write(77,'(a,7(1x,es17.9e3))') 'reals', te, dursource_calc,
     :   durpath_calc, fa, fb, am0, stress
      close(77)
      stop"""
open(sys.argv[1], "w").write(src.replace(old, new))
