#!/bin/bash
# Build and run test_write_params for every case in test_write_params.cases, with tdflag T and F.
# A case whose tdflag = F run cannot open its pars files (Fortran stops) leaves no _rv file and is skipped.
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
SMSIM="$(smsim_dir)"
export SMSIM_FORTRAN_DIR="$SMSIM"
mkdir -p "$HERE/build" "$HERE/../data/write_params"
"$PYTHON" "$HERE/make_write_params_cases.py"
cd "$HERE"
gfortran -O0 -ffixed-line-length-none -std=legacy -w -I"$SMSIM/source_code" -o build/test_write_params.exe test_write_params.for || exit 1
while IFS="|" read -r label file wd; do
  wd="${wd%$'\r'}"
  rm -f "../data/write_params/${label}_td.txt" "../data/write_params/${label}_rv.txt"
  build/test_write_params.exe "$label" "$file" T "$wd" > /dev/null 2>&1
  build/test_write_params.exe "$label" "$file" F "$wd" > /dev/null 2>&1
done < test_write_params.cases
find ../data/write_params -size 0 -delete
ls ../data/write_params | wc -l
