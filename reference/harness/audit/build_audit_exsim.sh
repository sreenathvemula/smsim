#!/bin/bash
# Compile the original EXSIM_DMB for the fast-code audit (the sources are only read). The module my_subs is moved in front of the
# main program in a copy, as build_exsim_dmb.sh does. Usage: bash build_audit_exsim.sh
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
EX="$(exsim_dir)"
SM="$(smsim_dir)/source_code"
mkdir -p "$HERE/build"
cd "$HERE/build"
n=$(grep -n -i "^ *MODULE my_subs" "$EX/exsim_dmb.for" | head -1 | cut -d: -f1)
(sed -n "$((n-1)),\$p" "$EX/exsim_dmb.for"; sed -n "1,$((n-2))p" "$EX/exsim_dmb.for") > exsim_dmb_reordered.for
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$EX" -I"$SM" -o exsim_dmb_audit.exe exsim_dmb_reordered.for
echo built exsim_dmb_audit.exe
