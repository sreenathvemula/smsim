#!/bin/bash
# Build an original SMSIM driver with gfortran and run it on each control file of a folder.
# Usage: bash drv1_run.sh <source file name> <exe name> <ctl folder name> [ctl names...]
# The control files hold the answers the program reads from standard input. Each run happens in
# ../data/<exe name>_fortran/<ctl name>/, which first receives a copy of ../data/drv1_params/*.params and of the two
# pars files (so that every file is named relative to the working folder; the pars copies are removed after the run). Originals are only read.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
src="$1"; exe="$2"; ctldir="$3"; shift 3
mkdir -p "$HERE/build"
"$PYTHON" "$HERE/make_drv1_params.py"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" \
  -o "$HERE/build/$exe.exe" "$SMSIM/source_code/$src"
if [ $# -gt 0 ]; then names=("$@"); else names=(); for c in "$HERE/$ctldir"/*.ctl; do names+=("$(basename "$c" .ctl)"); done; fi
for name in "${names[@]}"; do
  out="$HERE/../data/${exe}_fortran/$name"
  rm -rf "$out"; mkdir -p "$out"
  cp "$HERE"/../data/drv1_params/*.params "$HERE"/../data/smsim_inputs/run_ena/*.pars "$out/"
  (cd "$out" && "$HERE/build/$exe.exe" < "$HERE/$ctldir/$name.ctl" > screen.txt 2>&1) || echo "run $name exited with an error (see screen.txt)"
  rm -f "$out"/*.pars   # the tests copy the pars files from ../data/smsim_inputs/run_ena
done
