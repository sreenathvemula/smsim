#!/bin/bash
# Compile and run test_drv1_util.for (trim_c, upstr, time_diff, skipcmnt, get_lun); output in ../data/drv1_util.txt.
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
mkdir -p "$HERE/build"
cd "$HERE"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o build/test_drv1_util.exe test_drv1_util.for && build/test_drv1_util.exe
