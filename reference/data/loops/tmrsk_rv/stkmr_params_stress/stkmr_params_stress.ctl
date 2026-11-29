!! Control file for program tmrsk_loop_rv_drvr
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
stkmr_params_stress.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
ena.params
!! Name of Output Column File:
stkmr_params_stress.col
!! Write a subset of usual output information:
Y
!! Character tag:
abcdefg
!! Fractional damping:
0.05
!! Order of loops:
STKMR
!! log-spaced periods (0) or individual periods (1):
0
!! compute pgv and pga also if log-spaced? (Y/N):
N
!! periods:
2 0.1 1.0
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
2 5.5 6.0
!! k0 from params (-1), log (0), individual (1):
0
!! k0 line:
2 0.01 0.04
!! log-spaced distances (0) or individual (1):
1
!! distances:
2 10.0 50.0
!! case h4rjb2rrup:
0
!! mech:
1
!! case 1 parameters:
3.75  0.0
 0.0 0.0 0.0
 7.50  0.0
!! stress from params (-1), log (0), individual (1):
-1
!! stress line:
2 100.0 200.0

Stop
