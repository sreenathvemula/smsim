#!/bin/bash
# Build and run the original fmrsk_loop_fas_drvr.for on loops_ctl/fmrsk_fas/*.ctl
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
bash "$(dirname "$0")/loops_build_run.sh" fmrsk_loop_fas_drvr.for fmrsk_loop_fas_drvr fmrsk_fas
