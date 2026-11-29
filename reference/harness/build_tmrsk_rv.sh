#!/bin/bash
# Build and run the original tmrsk_loop_rv_drvr.for on loops_ctl/tmrsk_rv/*.ctl
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
bash "$(dirname "$0")/loops_build_run.sh" tmrsk_loop_rv_drvr.for tmrsk_loop_rv_drvr tmrsk_rv
