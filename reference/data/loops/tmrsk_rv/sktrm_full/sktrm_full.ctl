!! Control file for program tmrsk_loop_rv_drvr
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
sktrm_full.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
ena.params
!! Name of Output Column File:
sktrm_full.col
!! Write a subset of usual output information:
N
!! Character tag:
tmrs
!! Fractional damping:
0.05
!! Order of loops:
SKTRM
!! log-spaced periods (0) or individual periods (1):
0
!! compute pgv and pga also if log-spaced? (Y/N):
Y
!! periods:
2 0.1 1.0
!! magnitudes: individual (1) or linearly spaced (0):
0
!! magnitudes:
5.0 1.0 6.0
!! k0 from params (-1), log (0), individual (1):
-1
!! k0 line:
2 0.01 0.04
!! log-spaced distances (0) or individual (1):
0
!! distances:
2 5.0 50.0
!! case h4rjb2rrup:
1
!! mech:
1
!! case 1 parameters:
3.75 8.0
 0.0 -1.706666667   0.303407407
 7.5 0.0
!! stress from params (-1), log (0), individual (1):
0
!! stress line:
2 50.0 200.0

Stop
