#!/bin/bash
# gm_add_noise_td.for is a subroutine with no caller and it is out of date: it calls `filter` with the
# pre-2017 argument list and `rscalc_interp_acc`, which no source file defines. This script builds a PATCHED COPY
# of it in build/ (the original is never edited) and links it with test_gm_add_noise_td.for, which supplies
# (a) rscalc_interp_acc, a shim that calls rs_calc with no straight-line interpolation and d0 = v0 = 0, as gm_td
# does since 2018, and (b) filter_old, which builds the filter type the pre-2017 filter chose and calls the
# current `filter`. The only edit to the copy is renaming the call of filter to filter_old:
#     call filter(acc, npts_out, dt, flc, nroll_lc,   ->   call filter_old(acc, npts_out, dt, flc, nroll_lc,
# Then it runs one process per case (labels in CASES) and writes ../data/gm_add_noise_td_<label>.txt.
# Also builds and runs test_gm_add_noise_td_units.for (routines that gm_add_noise_td calls).
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
export SMSIM_FORTRAN_DIR="$SMSIM"
mkdir -p "$HERE/build" "$HERE/../data"
"$PYTHON" "$HERE/make_gm_add_noise_td_cases.py"
sed 's/call filter(acc, npts_out, dt, flc, nroll_lc,/call filter_old(acc, npts_out, dt, flc, nroll_lc,/' \
  "$SMSIM/source_code/gm_add_noise_td.for" > "$HERE/build/gm_add_noise_td_patched.for"
diff --strip-trailing-cr "$SMSIM/source_code/gm_add_noise_td.for" "$HERE/build/gm_add_noise_td_patched.for" > "$HERE/build/gm_add_noise_td_patch.diff" || true
cd "$HERE"
FLAGS=(-O0 -ffixed-line-length-none -std=legacy -w "-I$SMSIM/source_code" "-I$HERE/build")
gfortran "${FLAGS[@]}" -o build/test_gm_add_noise_td_units.exe test_gm_add_noise_td_units.for
build/test_gm_add_noise_td_units.exe > /dev/null
gfortran "${FLAGS[@]}" -o build/test_gm_add_noise_td.exe test_gm_add_noise_td.for
CASES="base noise_mean1 meanm1 lc_a hc_a band_a lc_c hc_c band_c notch_a notch_c wa wwssn"
for c in $CASES; do
  build/test_gm_add_noise_td.exe "$c" ../data/variants/gan_ena.params > /dev/null
done
