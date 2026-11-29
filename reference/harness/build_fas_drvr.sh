#!/bin/bash
# Compile the original FAS_DRVR.FOR and run it on fas_drvr_ctl/*.ctl; output in ../data/fas_drvr_fortran/<name>/.
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
bash "$(dirname "$0")/drv1_run.sh" FAS_DRVR.FOR fas_drvr fas_drvr_ctl "$@"
