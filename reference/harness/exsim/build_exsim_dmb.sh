#!/bin/bash
# Build the original EXSIM_DMB (exsim_dmb.for) with gfortran and run it on the small variants.
# Usage: bash build_exsim_dmb.sh [label ...]    (default: every label of exsim_dmb_run.cases)
# - build/exsim_dmb_orig.exe: the original source with only the module my_subs moved in front of the
#   main program (gfortran needs the module first). Boore's exe is NOT used for the variants.
# - build/exsim_dmb_stage.exe: the same plus the stage dumps of make_exsim_stage_src.py. It is run for the
#   labels in STAGE_LABELS, and its output files are checked to be identical to those of the original.
# Each run happens in ../../data/exsim/run_fortran/<label>/ (a copy of ../../data/exsim/run_variants/),
# with the params file name on standard input; screen output in screen.txt, stages in stages.txt.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
EX="$(exsim_dir)"
SM="$(smsim_dir)/source_code"
PY="$PYTHON"
STAGE_LABELS="base papa_on scale_1 scale_3 wind_box dyn_off rise_1 hypo_fixed slip_random lowfreq_avg1 lowfreq_avg2 sites_flag3_move"
DATA="$HERE/../../data/exsim"
mkdir -p "$HERE/build" "$DATA/run_fortran"
$PY "$HERE/make_exsim_dmb_cases.py"
cd "$HERE/build"
n=$(grep -n -i "^ *MODULE my_subs" "$EX/exsim_dmb.for" | head -1 | cut -d: -f1)
# the lines before the MODULE line (one comment line) stay with the program
(sed -n "$((n-1)),\$p" "$EX/exsim_dmb.for"; sed -n "1,$((n-2))p" "$EX/exsim_dmb.for") > exsim_dmb_reordered.for
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$EX" -I"$SM" -o exsim_dmb_orig.exe exsim_dmb_reordered.for
$PY "$HERE/make_exsim_stage_src.py" exsim_dmb_stage.for
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$EX" -I"$SM" -o exsim_dmb_stage.exe exsim_dmb_stage.for
if [ $# -gt 0 ]; then labels=("$@"); else mapfile -t labels < "$HERE/exsim_dmb_run.cases"; fi
for label in "${labels[@]}"; do
  out="$DATA/run_fortran/$label"
  rm -rf "$out"; mkdir -p "$out"
  cp "$DATA"/run_variants/*.txt "$DATA/run_variants/$label.params" "$out/"
  exe=exsim_dmb_orig.exe
  (cd "$out" && echo "$label.params" | "$HERE/build/$exe" > screen.txt 2>&1) || echo "run $label exited with an error (see screen.txt)"
  if [[ " $STAGE_LABELS " == *" $label "* ]]; then
    st="$DATA/run_fortran/${label}__stage"
    rm -rf "$st"; mkdir -p "$st"
    cp "$DATA"/run_variants/*.txt "$DATA/run_variants/$label.params" "$st/"
    (cd "$st" && echo "$label.params" | "$HERE/build/exsim_dmb_stage.exe" > screen.txt 2>&1) || echo "stage run $label exited with an error"
    for f in "$out"/run_*; do
      case "$f" in *_parameters.out) continue;; esac  # holds the elapsed times
      cmp -s "$f" "$st/$(basename "$f")" || echo "WARNING: stage build changed $(basename "$f") of $label"
    done
    mv "$st/stages.txt" "$out/stages.txt"; rm -rf "$st"
  fi
done
