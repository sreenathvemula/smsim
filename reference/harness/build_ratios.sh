#!/bin/bash
# Builds the originals of tmrsk_loop_rv_drvr, tmrsk_loop_td_drvr, fmrsk_loop_fas_drvr and
# ratios_of_loop_program_output (never edited), runs the loop programs on ratios_ctl/loops/*.ctl to make the
# column files (data/ratios/inputs), then runs ratios_of_loop_program_output on ratios_ctl/*.ctl.
# Each ratios run happens in data/ratios/<case>/ with a copy of data/ratios/inputs/* and of the control file.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
B="$HERE/build"; D="$HERE/../data/ratios"
mkdir -p "$B"
"$PYTHON" "$HERE/make_ratios_ctl.py"
for p in tmrsk_loop_rv_drvr tmrsk_loop_td_drvr fmrsk_loop_fas_drvr ratios_of_loop_program_output; do
  gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o "$B/ratios_$p.exe" "$SMSIM/source_code/$p.for"
done
rm -rf "$D"; mkdir -p "$D/inputs" "$D/loopwork"
cp "$HERE"/loops_ctl/inputs/* "$D/loopwork/"
while read name prog; do
  case $prog in rv) exe=tmrsk_loop_rv_drvr;; td) exe=tmrsk_loop_td_drvr;; fas) exe=fmrsk_loop_fas_drvr;; esac
  cp "$HERE/ratios_ctl/loops/$name.ctl" "$D/loopwork/"
  (cd "$D/loopwork" && echo "$name.ctl" | "$B/ratios_$exe.exe" > "$name.screen" 2>&1) || echo "exit status $? for $name"
  cp "$D/loopwork/$name.col" "$D/inputs/"
done < "$HERE/ratios_ctl/loops/programs.txt"
tail -n +2 "$D/inputs/rv_less_b.col" > "$D/inputs/hm_skip2.col"
cp "$HERE"/ratios_ctl/handmade/* "$D/inputs/"
for ctl in "$HERE"/ratios_ctl/*.ctl; do
  name="$(basename "$ctl" .ctl)"
  out="$D/$name"
  rm -rf "$out"; mkdir -p "$out"
  cp "$D"/inputs/* "$out"/
  cp "$ctl" "$out/$name.ctl"
  (cd "$out" && echo "$name.ctl" | "$B/ratios_ratios_of_loop_program_output.exe" > screen.txt 2>&1) || echo "exit status $? for $name"
done
# unit driver for the list-directed read and SKIP
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o "$B/ratios_listread.exe" "$HERE/test_ratios_listread.for"
mkdir -p "$D/listread_work"; cp "$HERE/ratios_ctl/listread_in.txt" "$D/listread_work/"
(cd "$D/listread_work" && "$B/ratios_listread.exe") && cp "$D/listread_work/listread.txt" "$D/listread.txt"
