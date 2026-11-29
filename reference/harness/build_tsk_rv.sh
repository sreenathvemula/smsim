#!/bin/bash
# Build and run the original TSKfromLoop.MRfromFile.rv_drvr.for on loops_ctl/tsk/*.ctl
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/env.sh"
bash "$(dirname "$0")/loops_build_run.sh" TSKfromLoop.MRfromFile.rv_drvr.for TSKfromLoop.MRfromFile.rv_drvr tsk
