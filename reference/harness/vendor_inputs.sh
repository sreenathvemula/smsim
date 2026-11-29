#!/bin/bash
# Copy the example input files of Boore's SMSIM (run_ena/ena.params, its two Trms4osc pars files, and everything in
# params_and_pars_files/) into ../data/smsim_inputs/. The harness scripts, the Fortran drivers and the tests name these
# copies by relative paths, so that no file name in the repository depends on where SMSIM is installed.
# Usage: bash vendor_inputs.sh
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
D="$HERE/../data/smsim_inputs"
mkdir -p "$D/run_ena" "$D/params_and_pars_files"
cp "$SMSIM/run_ena/ena.params" "$SMSIM"/run_ena/*.pars "$D/run_ena/"
cp "$SMSIM"/params_and_pars_files/* "$D/params_and_pars_files/"
ls -R "$D"
