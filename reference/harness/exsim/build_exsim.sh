#!/bin/bash
# Compile the EXSIM Fortran drivers of this folder (test_exsim_*.for) into build/.
# Usage: bash build_exsim.sh [driver ...]    (names without .for; default: all)
# The original sources are only read: the module my_subs of exsim_dmb.for is copied verbatim
# (from its MODULE line to END MODULE) in front of each driver, and the driver includes the
# subprograms file exsim_dmb_included_subprograms.for itself. The combined sources and the
# executables go to build/. run_exsim.sh runs them and writes ../../data/exsim/.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
EX="$(exsim_dir)"
SM="$(smsim_dir)/source_code"
mkdir -p "$HERE/build" "$HERE/../../data/exsim"
cd "$HERE/build"
n=$(grep -n -i "^ *MODULE my_subs" "$EX/exsim_dmb.for" | head -1 | cut -d: -f1)
sed -n "${n},/END MODULE my_subs/p" "$EX/exsim_dmb.for" > exsim_module.for
if [ $# -gt 0 ]; then
  drivers=("$@")
else
  drivers=()
  for f in "$HERE"/test_exsim_*.for; do drivers+=("$(basename "$f" .for)"); done
fi
for d in "${drivers[@]}"; do
  echo "== $d"
  cat exsim_module.for "$HERE/$d.for" > "${d}_full.for"
  gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$EX" -I"$SM" -o "$d.exe" "${d}_full.for"
done
