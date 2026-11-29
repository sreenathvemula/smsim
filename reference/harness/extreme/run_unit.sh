#!/bin/bash
# Run one unit case: run_unit.sh <id> <td|rv> <arguments...>  (called by build_units.sh; SCRATCH and EXTREME_PARAMS are set)
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/../env.sh"
id="$1"; exe="$2"; shift 2
cd "$SCRATCH/work"
timeout 30 "$HERE/build/extreme_units_$exe.exe" "$@" > "$SCRATCH/units/$id.out" 2>&1
echo $? > "$SCRATCH/units/$id.exit"
