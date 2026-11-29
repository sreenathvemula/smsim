#!/bin/bash
# Compile the original programs with gfortran and run every case of manifest.tsv (made by make_extreme_cases.py).
# Output: ../../data/extreme/<program>/<case>/ (screen.txt = stdout and stderr, exit.txt = exit status, output files).
# The runs happen in a local scratch folder (parallel mkdir and cp on a synced drive are unreliable) and are
# then copied. The original sources are only read.
# Usage: bash build_extreme.sh [program ...]   (default: all programs)
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
SMSIM="$(smsim_dir)"
SCRATCH="${TMPDIR:-/tmp}/extreme_runs"
export SCRATCH
mkdir -p "$HERE/build"
"$PYTHON" "$HERE/make_extreme_cases.py"
declare -A SRC=([a_ts_drvr]=a_ts_drvr.for [gm_rv_drvr]=gm_rv_drvr.for [fas_drvr]=FAS_DRVR.FOR [tmrsk_loop_rv_drvr]=tmrsk_loop_rv_drvr.for)
if [ $# -gt 0 ]; then progs=("$@"); else progs=(a_ts_drvr gm_rv_drvr fas_drvr tmrsk_loop_rv_drvr); fi
for p in "${progs[@]}"; do
  gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o "$HERE/build/$p.exe" "$SMSIM/source_code/${SRC[$p]}"
  rm -rf "$SCRATCH/$p"; mkdir -p "$SCRATCH/$p"
  # manifest lines are tab separated; make them space separated for xargs
  grep "^$p" "$HERE/manifest.tsv" | tr -d '\r' | tr '\t' ' ' | xargs -P 8 -L 1 bash "$HERE/run_one.sh" || true
  rm -rf "$HERE/../../data/extreme/$p"; mkdir -p "$HERE/../../data/extreme"
  cp -r "$SCRATCH/$p" "$HERE/../../data/extreme/$p"
done
