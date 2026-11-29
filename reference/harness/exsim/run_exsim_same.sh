#!/bin/bash
# Build and run test_exsim_same.for (made by make_exsim_same.py): one process per case.
# Leaves reference/data/exsim/same_<case>.txt (numbers) and same_<case>.out (screen output).
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
"$PYTHON" "$HERE/make_exsim_same.py"
bash "$HERE/build_exsim.sh" test_exsim_same
cd "$HERE"
for c in main d3df zb_iter zb_stop findh_nan extra; do
  "$HERE/build/test_exsim_same.exe" $c > "$HERE/../../data/exsim/same_$c.out" 2>&1 < /dev/null || true
done
ls "$HERE/../../data/exsim" | grep -c same_
