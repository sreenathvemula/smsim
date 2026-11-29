#!/bin/bash
# Compile the original a_ts_drvr.for with gfortran and run it on each control file in a_ts_drvr_ctl/,
# leaving the summary and smc files in ../data/ats_fortran/<case>/. The original sources are only read.
# Usage: bash build_a_ts_drvr.sh [case ...]
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
mkdir -p "$HERE/build"
"$PYTHON" "$HERE/make_a_ts_ctl.py"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" \
  -o "$HERE/build/a_ts_drvr.exe" "$SMSIM/source_code/a_ts_drvr.for"
if [ $# -gt 0 ]; then cases=("$@"); else cases=(); for c in "$HERE"/a_ts_drvr_ctl/*.ctl; do cases+=("$(basename "$c" .ctl)"); done; fi
for name in "${cases[@]}"; do
  out="$HERE/../data/ats_fortran/$name"
  rm -rf "$out"; mkdir -p "$out"
  cp "$HERE/a_ts_drvr_ctl/$name.ctl" "$out/a_ts_drvr.ctl"
  # the params file named in the control file (the line after the comment line "!Name of File with Input Parameters:")
  pf="$(awk '/^!Name of File with Input Parameters/{getline; gsub(/^ +| +$|\r/,""); print; exit}' "$HERE/a_ts_drvr_ctl/$name.ctl")"
  if [ "$pf" = "ena.params" ]; then cp "$HERE/../data/smsim_inputs/run_ena/ena.params" "$out/"; else cp "$HERE/../data/variants/$pf" "$out/"; fi
  (cd "$out" && echo "a_ts_drvr.ctl" | "$HERE/build/a_ts_drvr.exe" > screen.txt)
done
