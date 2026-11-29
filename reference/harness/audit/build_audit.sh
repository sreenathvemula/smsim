#!/bin/bash
# Compile the original SMSIM driver programs used by the fast-code audit (the sources are only read).
# Usage: bash build_audit.sh   (needs SMSIM_FORTRAN_DIR or the default layout, and gfortran; see ../env.sh)
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
SMSIM="$(smsim_dir)"
mkdir -p "$HERE/build"
for pair in a_ts_drvr:a_ts_drvr.for gm_rv_drvr:gm_rv_drvr.for gm_td_drvr:gm_td_drvr.for tbl_rv_drvr:tbl_rv_drvr.for \
            tmrsk_loop_rv_drvr:tmrsk_loop_rv_drvr.for tmrsk_loop_td_drvr:tmrsk_loop_td_drvr.for \
            tsk_loop_rv:TSKfromLoop.MRfromFile.rv_drvr.for sea22_loop_rv:tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for \
            fas_drvr:FAS_DRVR.FOR fas_td_drvr:fas_td_drvr.for fmrsk_loop_fas_drvr:fmrsk_loop_fas_drvr.for; do
  exe="${pair%%:*}"; src="${pair#*:}"
  gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o "$HERE/build/$exe.exe" "$SMSIM/source_code/$src"
  echo "built $exe"
done
