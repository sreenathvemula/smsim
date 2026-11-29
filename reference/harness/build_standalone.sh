#!/bin/bash
# Build and run the drivers and programs of the miscellaneous-routines port:
#   test_standalone_util, test_standalone_pzbad   routines of smsim_util_subs.for and DATETIME.FOR
#   test_reff_subs                                subprograms of reff.for and reff_included_subprograms.for
#   reff.exe                                      reff.for (prompt format changed for gfortran) on the cases of make_reff_cases.py
#   crustal_amps_interpolate.exe                  the original program on the cases of make_reff_cases.py
#   test_crustal_amps_fn                          crustal_amps_interpolate_function.for
# Usage: bash build_standalone.sh
# The originals in source_code are only read. Derived copies go to build/.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
DATA="$HERE/../data"
BUILD="$HERE/build"
SMSIM="$(smsim_dir)"
SRC="$SMSIM/source_code"
export PATH="$GF_BIN:$PATH"
export SMSIM_FORTRAN_DIR="$SMSIM"
mkdir -p "$BUILD" "$DATA"
PY="$PYTHON"
"$PY" "$HERE/make_standalone_cases.py"
"$PY" "$HERE/make_reff_cases.py"
cd "$HERE"
FLAGS=(-O0 -ffixed-line-length-none -std=legacy -w -I"$SRC" -I"$BUILD")

# Derived sources: reff.for without its main program, and locate alone (the original
# crustal_amps_interpolate.for needs a locate that is not in the files it includes).
tail -n +203 "$SRC/reff.for" > "$BUILD/reff_subprograms_only.for"
# gfortran rejects the Microsoft edit descriptor (a\) of the prompt in reff.for. The copy below
# changes only that format to (a), which affects the screen prompt and nothing in the output files.
sed 's/(a\\)/(a)/' "$SRC/reff.for" > "$BUILD/reff_buildable.for"
sed -n '157,191p' "$SRC/reff_included_subprograms.for" > "$BUILD/locate_only.for"

for d in test_standalone_util test_standalone_pzbad test_reff_subs; do
  echo "== $d"
  gfortran "${FLAGS[@]}" -o "$BUILD/$d.exe" "$HERE/$d.for"
  "$BUILD/$d.exe" > /dev/null || true
done

echo "== reff.exe"
gfortran "${FLAGS[@]}" -o "$BUILD/reff.exe" "$BUILD/reff_buildable.for"
cd "$DATA/reff_runs"
rm -f reff_*.out
while read -r name expect; do
  echo "c_$name.ctl" | "$BUILD/reff.exe" > "stdout_$name.txt" 2>&1 || echo "  (exit status $? for $name)"
done < "$DATA/reff_cases.list"

echo "== crustal_amps_interpolate.exe"
gfortran "${FLAGS[@]}" -o "$BUILD/crustal_amps_interpolate.exe" "$SRC/crustal_amps_interpolate.for" "$BUILD/locate_only.for"
cd "$DATA/crustal_amps_runs"
rm -f out_*.txt
while read -r name expect; do
  echo "c_$name.ctl" | "$BUILD/crustal_amps_interpolate.exe" > "stdout_$name.txt" 2>&1 || echo "  (exit status $? for $name)"
done < "$DATA/crustal_amps_cases.list"

echo "== test_crustal_amps_fn"
cd "$HERE"
gfortran "${FLAGS[@]}" -o "$BUILD/test_crustal_amps_fn.exe" "$HERE/test_crustal_amps_fn.for"
"$BUILD/test_crustal_amps_fn.exe" > /dev/null
