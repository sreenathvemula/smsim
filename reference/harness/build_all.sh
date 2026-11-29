#!/bin/bash
# Compile every test_*.for driver in this folder with gfortran, run it, and leave its output in
# ../data. Usage: bash build_all.sh [driver_name ...]   (names without .for; default = all)
# The original SMSIM sources are only read (include path), never modified.
set -e

HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
DATA="$HERE/../data"
BUILD="$HERE/build"
SMSIM="$(smsim_dir)"

export PATH="$GF_BIN:$PATH"   # gfortran needs libgfortran-5.dll when it runs the exe
export SMSIM_FORTRAN_DIR="$SMSIM"
mkdir -p "$BUILD" "$DATA"

# Copies of Boore's example inputs in ../data/smsim_inputs. The drivers run in this folder, so the files are named ../data/...
bash "$HERE/vendor_inputs.sh" > /dev/null
# Copy of ena.params with the pars-file names relative to this folder, for drivers that call get_params with
# tdflag = .false. (the pars files are then opened as named, relative to the working folder). Despite its file name
# (kept from the first version, which held absolute paths) it holds only relative paths.
INP="../data/smsim_inputs"
sed -e "s#^ *bt15_wna_acr_trms4osc.dk_rms2pk.pars#$INP/run_ena/bt15_wna_acr_trms4osc.dk_rms2pk.pars#" \
    -e "s#^ *bt15_ena_scr_trms4osc.dk_rms2pk.pars#$INP/run_ena/bt15_ena_scr_trms4osc.dk_rms2pk.pars#" \
    "$DATA/smsim_inputs/run_ena/ena.params" > "$DATA/ena_abs_pars.params"
export ENA_ABS_PARAMS="../data/ena_abs_pars.params"

if [ $# -gt 0 ]; then
  drivers=("$@")
else
  drivers=()
  # Drivers that need arguments or standard input have their own build script (see README.md) and are not run here.
  SKIP=" test_closeout test_write_params test_params_msgs test_stops test_rv_extra test_fas_td_fs_td test_gm_add_noise_td test_gm_add_noise_td_units test_ff_subs test_sort2_nstack test_datetime test_drv1_util test_tbl_rv_units test_ratios_listread test_reff_subs test_crustal_amps_fn test_standalone_util test_standalone_pzbad "
  for f in "$HERE"/test_*.for; do
    d="$(basename "$f" .for)"
    case "$SKIP" in *" $d "*) ;; *) drivers+=("$d") ;; esac
  done
fi

# Params-file variants and case list for test_spect.
"$PYTHON" "$HERE/make_spect_cases.py"

cd "$HERE"   # drivers write to ../data relative to this folder
for d in "${drivers[@]}"; do
  echo "== $d"
  gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" \
    -o "$BUILD/$d.exe" "$HERE/$d.for"
  if [ -f "$HERE/$d.cases" ]; then
    # One process per case ("label location" lines): the driver has SAVE state (q).
    while read -r label loc; do
      loc="${loc%$'\r'}"
      case "$loc" in
        smsim:*) file="../data/smsim_inputs/${loc#smsim:}" ;;
        data:*)  file="../data/${loc#data:}" ;;
      esac
      "$BUILD/$d.exe" "$label" "$file"
    done < "$HERE/$d.cases"
  else
    "$BUILD/$d.exe" < /dev/null
  fi
done
