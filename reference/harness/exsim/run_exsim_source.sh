#!/bin/bash
# Run test_exsim_source.exe on the params variants that change the source, path and site terms, and leave
# reference/data/exsim/source/<label>_source.txt. The variants come from make_exsim_params_cases.py.
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
"$PYTHON" "$HERE/make_exsim_params_cases.py"
bash "$HERE/build_exsim.sh" test_exsim_source
DATA="$HERE/../../data/exsim"
mkdir -p "$DATA/source"
rm -f "$DATA/source/"*
cd "$DATA/variants"
for label in base kappa_zero_fmax kappa_and_fmax kappa_dkappa no_diminution lowcut_none lowcut_4 q_two_corners \
             q_equal_transition amps_site3 amps_crustal_one gsprd_one_seg gsprd_mag_dep amps_name_30_chars \
             single_subfault wc_strike_slip; do
  "$HERE/build/test_exsim_source.exe" "$label.params" "$DATA/source/$label" > /dev/null 2>&1
done
ls "$DATA/source" | wc -l
