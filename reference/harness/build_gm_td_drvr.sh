#!/bin/bash
# Compile the original gm_td_drvr.for and run it on gm_td_drvr_ctl/*.ctl; output in ../data/gm_td_drvr_fortran/<name>/.
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
bash "$(dirname "$0")/drv1_run.sh" gm_td_drvr.for gm_td_drvr gm_td_drvr_ctl "$@"
