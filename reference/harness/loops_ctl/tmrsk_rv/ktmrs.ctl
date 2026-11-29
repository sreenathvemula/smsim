!! Control file for program tmrsk_loop_rv_drvr
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
ktmrs.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
ena.params
!! Name of Output Column File:
ktmrs.col
!! Write a subset of usual output information:
N
!! Character tag:
tmrs
!! Fractional damping:
0.05
!! Order of loops:
KTMRS
!! log-spaced periods (0) or individual periods (1):
1
!! compute pgv and pga also if log-spaced? (Y/N):
Y
!! periods:
2 0.2 0.5
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
2 6.0 6.8
!! k0 from params (-1), log (0), individual (1):
1
!! k0 line:
2 0.01 0.04
!! log-spaced distances (0) or individual (1):
1
!! distances:
2 10.0 50.0
!! case h4rjb2rrup:
1
!! mech:
1
!! case 1 parameters:
6.0 5.0 0.5 0.1 0.01 7.0 1.0
!! stress from params (-1), log (0), individual (1):
1
!! stress line:
2 80.0 160.0

Stop
