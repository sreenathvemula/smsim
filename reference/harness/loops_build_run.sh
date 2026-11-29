#!/bin/bash
# Shared helper for the loop-driver tests (build_tmrsk_rv.sh and the others call it).
# Usage: bash loops_build_run.sh <source_file_name> <exe_name> <case_dir_name>
#   Compiles the original Fortran program <source_file_name> from the SMSIM source folder (never edited)
#   and runs it once per control file loops_ctl/<case_dir_name>/*.ctl.
#   Each run happens in ../data/loops/<case_dir_name>/<ctl name>/, which first receives a copy of
#   everything in loops_ctl/inputs/ (params files, pars files, M-R files, sample files) and of the
#   control file. The control file name is the one answer the program reads from standard input.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
SRC="$1"; EXE="$2"; CASES="$3"
mkdir -p "$HERE/build"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" \
  -o "$HERE/build/$EXE.exe" "$SMSIM/source_code/$SRC"
for ctl in "$HERE/loops_ctl/$CASES"/*.ctl; do
  name="$(basename "$ctl" .ctl)"
  out="$HERE/../data/loops/$CASES/$name"
  rm -rf "$out"; mkdir -p "$out"
  cp "$HERE"/loops_ctl/inputs/* "$out"/
  cp "$ctl" "$out/$name.ctl"
  (cd "$out" && echo "$name.ctl" | "$HERE/build/$EXE.exe" > screen.txt 2>&1) || echo "exit status $? for $name"
done
