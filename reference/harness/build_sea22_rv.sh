#!/bin/bash
# Build and run the original tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for on loops_ctl/sea22/*.ctl
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
bash "$(dirname "$0")/loops_build_run.sh" tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params.for tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params sea22
