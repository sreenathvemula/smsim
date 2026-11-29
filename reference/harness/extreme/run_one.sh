#!/bin/bash
# Run one Fortran case in a local scratch folder: run_one.sh <program> <case> <params,files> <scratch root>
# (called by build_extreme.sh; the scratch folder is local because parallel mkdir and cp on a synced drive are unreliable)
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
prog="$1"; name="$2"; params="$3"; scratch="${SCRATCH:?}"
out="$scratch/$prog/$name"
rm -rf "$out"; mkdir -p "$out"
cp "$HERE/ctl/$prog/$name.ctl" "$out/x.ctl"
IFS=',' read -ra PF <<< "$params"
for f in "${PF[@]}"; do cp "$HERE/params/$f" "$out/"; done
cp "$HERE"/../../data/smsim_inputs/run_ena/*.pars "$out/"   # the params files name the pars files without a folder
cd "$out"
case "$prog" in
  a_ts_drvr|tmrsk_loop_rv_drvr) echo "x.ctl" | timeout 90 "$HERE/build/$prog.exe" > screen.txt 2>&1 ;;
  *) timeout 90 "$HERE/build/$prog.exe" < x.ctl > screen.txt 2>&1 ;;
esac
echo $? > exit.txt
rm -f "$out"/*.pars   # the tests copy the pars files from reference/data/smsim_inputs/run_ena
