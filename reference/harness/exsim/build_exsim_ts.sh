#!/bin/bash
# Build and run the time-series drivers test_ts_*.for (module my_subs of the original is copied in front,
# the original sources are only read). Output goes to ../../data/exsim/ (ts_*.txt).
# Usage: bash build_exsim_ts.sh [driver ...]    (names without .for; default: all test_ts_*.for)
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
EX="$(exsim_dir)"
SM="$(smsim_dir)/source_code"
mkdir -p "$HERE/build" "$HERE/../../data/exsim"
cd "$HERE/build"
n=$(grep -n -i "^ *MODULE my_subs" "$EX/exsim_dmb.for" | head -1 | cut -d: -f1)
sed -n "${n},/END MODULE my_subs/p" "$EX/exsim_dmb.for" > exsim_module_ts.for
if [ $# -gt 0 ]; then drivers=("$@"); else drivers=(); for f in "$HERE"/test_ts_*.for; do drivers+=("$(basename "$f" .for)"); done; fi
for d in "${drivers[@]}"; do
  echo "== $d"
  cat exsim_module_ts.for "$HERE/$d.for" > "${d}_full.for"
  gfortran -O0 -ffixed-line-length-none -ffree-line-length-none -std=legacy -w -I"$EX" -I"$SM" -o "$d.exe" "${d}_full.for"
  (cd "$HERE/../../data/exsim" && "$HERE/build/$d.exe")
done
