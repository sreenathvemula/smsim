#!/bin/bash
# Compile the original gm_rv_drvr.for with gfortran and run it on each control file in
# gm_rv_drvr_ctl/, leaving the output files in ../data/gmrv_fortran/<control name>/.
# The control files hold the answers the program reads from standard input. The original sources are
# only read (include path). Usage: bash build_gm_rv_drvr.sh
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
mkdir -p "$HERE/build"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" \
  -o "$HERE/build/gm_rv_drvr.exe" "$SMSIM/source_code/gm_rv_drvr.for"
# ena_abs_pars.params names the pars files relative to reference/harness. Here the run folder holds copies of them,
# so the test params file names them without a folder, as Boore's ena.params does.
sed 's#../data/smsim_inputs/run_ena/##' "$HERE/../data/ena_abs_pars.params" > "$HERE/build/ena.v2.test.params"
for ctl in "$HERE"/gm_rv_drvr_ctl/*.ctl; do
  name="$(basename "$ctl" .ctl)"
  out="$HERE/../data/gmrv_fortran/$name"
  rm -rf "$out"; mkdir -p "$out"
  cp "$HERE/build/ena.v2.test.params" "$HERE"/../data/smsim_inputs/run_ena/*.pars "$out/"
  # long_names: a params file name of 93 characters, so that the default column file name has 108 characters
  if [ "$name" = long_names ]; then cp "$HERE/build/ena.v2.test.params" "$out/$(sed -n 2p "$ctl" | tr -d '\r')"; fi
  (cd "$out" && "$HERE/build/gm_rv_drvr.exe" < "$ctl" > screen.txt)
  rm -f "$out"/*.pars   # the tests copy the pars files from ../data/smsim_inputs/run_ena
done
