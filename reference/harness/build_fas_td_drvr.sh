#!/bin/bash
# Compile the original fas_td_drvr.for and run it on fas_td_drvr_ctl/*.ctl; output in ../data/fas_td_drvr_fortran/<name>/.
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
bash "$(dirname "$0")/drv1_run.sh" fas_td_drvr.for fas_td_drvr fas_td_drvr_ctl "$@"
