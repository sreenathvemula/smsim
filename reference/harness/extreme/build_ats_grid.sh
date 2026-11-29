#!/bin/bash
# Instrumented a_ts_drvr (make_ats_grid_dbg.py) that writes nstart, nstop, npw2, te, the source durations, fa, fb, am0 and
# stress for the extreme a_ts_drvr cases listed below, to ../../data/extreme/a_ts_grid/<case>.txt. Fast: no series is made.
# Usage: bash build_ats_grid.sh
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
SMSIM="$(smsim_dir)"
SCRATCH="${TMPDIR:-/tmp}/ats_grid"
rm -rf "$SCRATCH"; mkdir -p "$SCRATCH" "$HERE/../../data/extreme/a_ts_grid"
"$PYTHON" "$HERE/make_ats_grid_dbg.py" "$HERE/build/ats_grid_dbg.for"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o "$HERE/build/ats_grid_dbg.exe" "$HERE/build/ats_grid_dbg.for"
for case in mag_m1_dt1e-4_r1 mag_0_dt1e-4_r1 mag_9p5_dt1e-4_r1 mag_10_dt1e-4_r1; do
  mkdir -p "$SCRATCH/$case"; cp "$HERE/ctl/a_ts_drvr/$case.ctl" "$SCRATCH/$case/x.ctl"; cp "$HERE/params/x_td_dt_tiny.params" "$SCRATCH/$case/"
  (cd "$SCRATCH/$case" && echo x.ctl | "$HERE/build/ats_grid_dbg.exe" > /dev/null)
  cp "$SCRATCH/$case/grid.txt" "$HERE/../../data/extreme/a_ts_grid/$case.txt"
done
