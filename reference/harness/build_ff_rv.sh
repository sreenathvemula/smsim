#!/bin/bash
# Build and run the drivers for ff_subprograms.for, rv_subs.for, the sort2 NSTACK branch and DATETIME.FOR.
#   test_ff_subs.for        includes the original ff_subprograms.for (cases main, d3df, zb_iter, zb_stop, findh_nan)
#   test_sort2_nstack.for   includes a copy of sort2 in which only NSTACK = 50 is changed to a small value
#   test_datetime.for       the Lahey intrinsics DATE and TIME are not in gfortran: see the file
# rv_subs.for needs no driver: it is byte for byte the first 900 lines of smsim_subs_for_rv_programs.for
# (checked by tests/test_ff_rv_identity.py).
# Usage: bash build_ff_rv.sh
# The originals in source_code are only read. Derived copies go to build/.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
DATA="$HERE/../data/ff_rv"
BUILD="$HERE/build"
SMSIM="$(smsim_dir)"
SRC="$SMSIM/source_code"
export SMSIM_FORTRAN_DIR="$SMSIM"
mkdir -p "$BUILD" "$DATA"
cd "$HERE"
FLAGS=(-O0 -ffixed-line-length-none -std=legacy -w -I"$SRC" -I"$BUILD")

# ff_subprograms.for calls locate but does not contain it: use the lines of locate in
# reff_included_subprograms.for (identical to the one in td_subs_from_make_file.for)
sed -n '157,191p' "$SRC/reff_included_subprograms.for" > "$BUILD/ff_locate_only.for"

echo "== test_ff_subs"
gfortran "${FLAGS[@]}" -o "$BUILD/test_ff_subs.exe" test_ff_subs.for
for c in main d3df zb_iter zb_stop findh_nan; do
  "$BUILD/test_ff_subs.exe" $c > "$DATA/$c.out" 2>&1 < /dev/null || true
done

echo "== test_sort2_nstack, test_datetime"
# sort2: one executable per NSTACK, each with a copy of sort2 where only the NSTACK constant is changed
rm -f "$DATA"/sort2_*
for ns in 2 3 4 5 6 8 10 12 14; do
  mkdir -p "$BUILD/ns$ns"
  sed -n '/SUBROUTINE sort2/,/^      END/p' "$SRC/smsim_util_subs.for" \
    | sed "s/PARAMETER (M=7,NSTACK=50)/PARAMETER (M=7,NSTACK=$ns)/" > "$BUILD/ns$ns/sort2_only.for"
  grep -q "NSTACK=$ns)" "$BUILD/ns$ns/sort2_only.for"
  gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$BUILD/ns$ns" -o "$BUILD/test_sort2_ns$ns.exe" test_sort2_nstack.for
  for case in "20 1" "100 1" "300 1" "300 2" "1000 1" "1000 2" "1000 3" "1000 4" "5000 1" "5000 2"; do
    set -- $case
    "$BUILD/test_sort2_ns$ns.exe" $1 $2 "$DATA/sort2_ns${ns}_$1_$2.txt" > "$DATA/sort2_ns${ns}_$1_$2.out" 2>&1 < /dev/null || true
  done
done

# DATETIME.FOR with stand-ins for the Lahey DATE and TIME (see test_datetime.for)
gfortran "${FLAGS[@]}" -o "$BUILD/test_datetime.exe" test_datetime.for
for inst in "20260314 091507" "19991231 235959" "20000102 000000" "20261128 120001"; do
  set -- $inst
  "$BUILD/test_datetime.exe" $1 $2
done
