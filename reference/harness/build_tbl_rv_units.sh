#!/bin/bash
# Compile and run the unit driver test_tbl_rv_units.for (bjfv1v2f, cubic, spinsf); output in ../data/.
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
mkdir -p "$HERE/build"
cd "$HERE"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o build/test_tbl_rv_units.exe test_tbl_rv_units.for && build/test_tbl_rv_units.exe
