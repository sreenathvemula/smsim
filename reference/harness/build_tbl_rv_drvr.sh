#!/bin/bash
# Compile the original tbl_rv_drvr.for and run it on each control file of tbl_rv_drvr_ctl/*.ctl.
# Each run happens in ../data/tbl_rv_drvr_fortran/<name>/ with the params files and the control file
# (copied there as tbl_rv_drvr.ctl, the default name). Standard input is <name>.stdin if that file exists,
# else one empty line (the default control file name).
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
mkdir -p "$HERE/build"
"$PYTHON" "$HERE/make_drv1_params.py"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" \
  -o "$HERE/build/tbl_rv_drvr.exe" "$SMSIM/source_code/tbl_rv_drvr.for"
if [ $# -gt 0 ]; then names=("$@"); else names=(); for c in "$HERE"/tbl_rv_drvr_ctl/*.ctl; do names+=("$(basename "$c" .ctl)"); done; fi
for name in "${names[@]}"; do
  out="$HERE/../data/tbl_rv_drvr_fortran/$name"
  rm -rf "$out"; mkdir -p "$out"
  cp "$HERE"/../data/drv1_params/*.params "$HERE"/../data/smsim_inputs/run_ena/*.pars "$out/"
  cp "$HERE/tbl_rv_drvr_ctl/$name.ctl" "$out/tbl_rv_drvr.ctl"
  if [ -f "$HERE/tbl_rv_drvr_ctl/$name.stdin" ]; then cp "$HERE/tbl_rv_drvr_ctl/$name.stdin" "$out/stdin.txt"; else printf '\n' > "$out/stdin.txt"; fi
  (cd "$out" && "$HERE/build/tbl_rv_drvr.exe" < stdin.txt > screen.txt 2>&1) || echo "run $name exited with an error (see screen.txt)"
  rm -f "$out"/*.pars   # the tests copy the pars files from ../data/smsim_inputs/run_ena
done
