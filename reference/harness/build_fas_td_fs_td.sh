#!/bin/bash
# Compile and run test_fas_td_fs_td.for (fs_td called as fas_td_drvr calls it); output in ../data/.
# The three Fourier-spectra column files fs_td writes go to ../data/fas_td_fs_td_<k>.col.
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
mkdir -p "$HERE/build"
cd "$HERE"
"$PYTHON" make_drv1_params.py
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o build/test_fas_td_fs_td.exe test_fas_td_fs_td.for && \
  printf '../data/fas_td_fs_td_1.col\n../data/fas_td_fs_td_2.col\n../data/fas_td_fs_td_3.col\n' | build/test_fas_td_fs_td.exe
