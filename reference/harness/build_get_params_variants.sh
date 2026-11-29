#!/bin/bash
# Run the original get_params on every params variant (td and rv mode) and dump the COMMON values it sets to
# ../data/get_params_<label>.txt (the same layout as the seven stock cases). A variant for which get_params stops
# (missing pars file in rv mode, or a deliberate error case) leaves no file.
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
cd "$HERE"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o build/test_get_params.exe test_get_params.for || exit 1
for f in ../data/variants/*.params; do
  b="$(basename "$f" .params)"
  case "$b" in co_date_old|co_nlines7|co_hcut3|co_wna_missing|co_ena_missing|co_numsource99|co_src12_lowstress) continue;; esac
  # The driver changes to the working folder wd, then opens the params file and writes the dump (REFERENCE_DATA_DIR),
  # so both are given relative to wd. wd holds the pars files named without a folder: the copy of run_ena. The rv_*
  # variants name their pars files relative to this folder: wd is this folder.
  case "$b" in
    rv_*) wd="."; full="../data/variants/$b.params"; export REFERENCE_DATA_DIR="../data" ;;
    *)    wd="../data/smsim_inputs/run_ena"; full="../../variants/$b.params"; export REFERENCE_DATA_DIR="../.." ;;
  esac
  rm -f "../data/get_params_v_${b}_td.txt" "../data/get_params_v_${b}_rv.txt"
  build/test_get_params.exe "v_${b}_td" "$full" T "$wd" > /dev/null 2>&1
  build/test_get_params.exe "v_${b}_rv" "$full" F "$wd" > /dev/null 2>&1
done
ls ../data/get_params_v_* | wc -l
