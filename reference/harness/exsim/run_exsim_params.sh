#!/bin/bash
# Run test_exsim_params.exe on every variant of test_exsim_params.cases (see make_exsim_params_cases.py).
# For each label it leaves in reference/data/exsim/params/: <label>_values.txt, <label>_parameters.out
# (absent when the Fortran program stops before writing them), <label>_stdout.txt (the screen output)
# and <label>_status.txt (the exit code).
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
"$PYTHON" "$HERE/make_exsim_params_cases.py"
bash "$HERE/build_exsim.sh" test_exsim_params
DATA="$HERE/../../data/exsim"
mkdir -p "$DATA/params"
rm -f "$DATA/params/"*
cd "$DATA/variants"
while read -r label; do
  label="${label%$'\r'}"
  [ -z "$label" ] && continue
  "$HERE/build/test_exsim_params.exe" "$label.params" "$DATA/params/$label" > "$DATA/params/${label}_stdout.txt" 2> "$DATA/params/${label}_stderr.txt"
  echo $? > "$DATA/params/${label}_status.txt"
done < "$HERE/test_exsim_params.cases"
ls "$DATA/params" | wc -l
