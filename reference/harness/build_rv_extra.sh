#!/bin/bash
# Build and run test_rv_extra: the dur4n mode against a copy of smsim_subs_for_rv_programs.for with
# iflag = 1 (made in build/dur4n_src; the original is never edited), the other modes against the original.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
export SMSIM_FORTRAN_DIR="$SMSIM"
mkdir -p "$HERE/build/dur4n_src" "$HERE/../data"
sed -e 's/^\(      iflag = \)0\( *! Use to skip the calculations\)/\11\2/' "$SMSIM/source_code/smsim_subs_for_rv_programs.for" \
  > "$HERE/build/dur4n_src/smsim_subs_for_rv_programs.for"
grep -c "iflag = 1  ! Use to skip" "$HERE/build/dur4n_src/smsim_subs_for_rv_programs.for"
cd "$HERE"
FLAGS="-O0 -ffixed-line-length-none -std=legacy -w"
gfortran $FLAGS -I"$HERE/build/dur4n_src" -I"$SMSIM/source_code" -o build/test_rv_dur4n.exe test_rv_extra.for
gfortran $FLAGS -I"$SMSIM/source_code" -o build/test_rv_extra.exe test_rv_extra.for
ENA="../data/ena_abs_pars.params"
V="../data/variants"
build/test_rv_dur4n.exe ena_osc4 "$V/rv_ena_osc4.params" dur4n > "../data/rv_extra_ena_osc4_dur4n.out"
build/test_rv_dur4n.exe ena_osc1 "$V/rv_ena_osc1.params" dur4n > "../data/rv_extra_ena_osc1_dur4n.out"
build/test_rv_extra.exe ena_osc1 "$V/rv_ena_osc1.params" stale > "../data/rv_extra_ena_osc1_stale.out"
build/test_rv_extra.exe ena_osc1 "$V/rv_ena_osc1.params" fresh > "../data/rv_extra_ena_osc1_fresh.out"
build/test_rv_extra.exe ena_osc1 "$V/rv_ena_osc1.params" iaorins3 > "../data/rv_extra_ena_osc1_iaorins3.out"
build/test_rv_extra.exe ena_osc4 "$V/rv_ena_osc4.params" amom > "../data/rv_extra_ena_osc4_amom.out"
build/test_rv_extra.exe ena_osc4 "$V/rv_ena_osc4.params" edge > "../data/rv_extra_ena_osc4_edge.out"
build/test_rv_extra.exe ena_osc5 "$V/rv_ena_osc5.params" iaorins3 > "../data/rv_extra_ena_osc5_iaorins3.out"
# get_fup with the override prompt (commented out in the Fortran): a copy with lines 872 to 884 uncommented
mkdir -p build/fup_src
sed -e '872,884s/^!//' "$SMSIM/source_code/smsim_subs_for_rv_programs.for" > build/fup_src/smsim_subs_for_rv_programs.for
gfortran $FLAGS -I"$HERE/build/fup_src" -I"$SMSIM/source_code" -o build/test_rv_fup.exe test_rv_extra.for
printf '
' | build/test_rv_fup.exe fup_no "$V/rv_ena_osc1.params" fup > "../data/rv_extra_fup_no.out"
printf 'y
12.5
' | build/test_rv_fup.exe fup_yes "$V/rv_ena_osc1.params" fup > "../data/rv_extra_fup_yes.out"
printf 'Y
  7.25
' | build/test_rv_fup.exe fup_Y "$V/rv_ena_osc1.params" fup > "../data/rv_extra_fup_Y.out"
ls ../data/rv_extra_*
