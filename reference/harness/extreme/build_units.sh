#!/bin/bash
# Compile extreme_units_td.for and extreme_units_rv.for (they include the original SMSIM sources, which are only read),
# run every case of units_cases.tsv in its own process (30 s limit), and merge the outputs into
# ../../data/extreme/units.json. Usage: bash build_units.sh
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
SMSIM="$(smsim_dir)"
export SCRATCH="${TMPDIR:-/tmp}/extreme_units"
# The unit programs run in $SCRATCH/work, which holds copies of the params files and of the two pars files, so that
# every file name is relative (EXTREME_PARAMS is the folder of the params files: the working folder).
export EXTREME_PARAMS="."
mkdir -p "$HERE/build"
"$PYTHON" "$HERE/make_units_cases.py"
for k in td rv; do
  gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o "$HERE/build/extreme_units_$k.exe" "$HERE/extreme_units_$k.for"
done
rm -rf "$SCRATCH"; mkdir -p "$SCRATCH/units" "$SCRATCH/work"
cp "$HERE"/params/*.params "$HERE"/../../data/smsim_inputs/run_ena/*.pars "$SCRATCH/work/"
tr -d '\r' < "$HERE/units_cases.tsv" | tr '\t' ' ' | xargs -P 8 -L 1 bash "$HERE/run_unit.sh" || true
"$PYTHON" "$HERE/merge_units.py" "$SCRATCH/units" "$HERE/../../data/extreme/units.json"
