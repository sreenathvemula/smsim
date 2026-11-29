#!/bin/bash
# Build and run test_closeout (misc, q, stress, stressfresh, gsprd modes) and the instrumented spinsf-branch driver.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
export SMSIM_FORTRAN_DIR="$SMSIM"
cd "$HERE"
"$PYTHON" make_closeout_cases.py
mkdir -p build
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o build/test_closeout.exe test_closeout.for
# The drivers run in this folder (reference/harness): inputs are named relative to it.
V="../data/variants"
ENA="../data/smsim_inputs/run_ena/ena.params"
build/test_closeout.exe misc x x
build/test_closeout.exe argwarn x x > ../data/closeout_argwarn.out
build/test_closeout.exe smsimfas "$ENA" x
build/test_closeout.exe smc x x > ../data/closeout_smc_screen.txt
build/test_closeout.exe rngclock x x
build/test_closeout.exe q "$ENA" "$V/co_q_transition.params"
build/test_closeout.exe stress "$ENA" "$V/co_stress5.params"
build/test_closeout.exe stressfresh x "$V/co_stress5.params"
build/test_closeout.exe gsprd "$V/co_gsprd2_rref2.params" x
cp ../data/closeout_gsprd.txt ../data/closeout_gsprd2.txt
build/test_closeout.exe gsprd "$V/co_gsprd1_rref2.params" x
mv ../data/closeout_gsprd.txt ../data/closeout_gsprd1.txt
# iaorins = 5 (WWSSN-SP with spinsf) is commented out in spect_amp: compile a copy with those lines active.
mkdir -p build/spin_src
sed -e '1702,1709s/^!//' "$SMSIM/source_code/td_subs_from_make_file.for" > build/spin_src/td_subs_from_make_file.for
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$HERE/build/spin_src" -I"$SMSIM/source_code" -o build/test_closeout_spin.exe test_closeout.for
build/test_closeout.exe iaorins5 "$ENA" x
mv ../data/closeout_iaorins5.txt ../data/closeout_iaorins5_as_shipped.txt
build/test_closeout_spin.exe iaorins5 "$ENA" x
mv ../data/closeout_iaorins5.txt ../data/closeout_iaorins5_spinsf.txt
ls ../data/closeout_*

# messages and stops of get_params (standard output of each run)
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o build/test_params_msgs.exe test_params_msgs.for
mkdir -p ../data/params_msgs
for c in co_date_old co_nlines7 co_nslope2 co_nslope6 co_nslope12 co_hcut3; do
  build/test_params_msgs.exe "$V/$c.params" T > "../data/params_msgs/$c.out"
done
for c in co_wna_missing co_ena_missing; do
  (cd ../data/smsim_inputs/run_ena && "$HERE/build/test_params_msgs.exe" "../../variants/$c.params" F > "../../params_msgs/$c.out")
done

# STOP statements: one process per case, standard output kept
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o build/test_stops.exe test_stops.for
mkdir -p ../data/stops
run_stop() { build/test_stops.exe "$1" "$2" > "../data/stops/$1.out" 2>&1 || true; }
run_stop numsource_scale "$V/co_numsource99.params"
run_stop numsource_shape "$ENA"
run_stop source12_lowstress "$V/co_src12_lowstress.params"
for c in hcut_bad rmod_nlines rmod_iflag h4_case gsprd0 gsprd8 polint_den0 qromb_steps qmidpnt_steps odeint_steps odeint_hmin error; do
  run_stop $c "$ENA"
done
run_stop npts "$V/co_box_dt100.params"
cp ../data/stops/npts.out ../data/stops/npts_durex.out
run_stop npts "$V/co_exp_tw_lt_dt.params"
mv ../data/stops/npts.out ../data/stops/npts_tw.out
rm -f ../data/stops/npts.out
