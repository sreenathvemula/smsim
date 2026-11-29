!! Control file for program tmrsk_loop_rv_drvr
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
case.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
case.params
!! Name of Output Column File:
case.col
!! Write a subset of usual output information:
N
!! Character tag:
tmrs
!! Fractional damping:
0.01
!! Order of loops:
KTMRS
!! log-spaced periods (0) or individual periods (1):
1
!! compute pgv and pga also if log-spaced? (Y/N):
Y
!! periods:
4 -1.0 0.0 0.117 0.127
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
2 4.5 6.6
!! k0 from params (-1), log (0), individual (1):
0
!! k0 line:
1 0.01 0.02135
!! log-spaced distances (0) or individual (1):
1
!! distances:
2 37.1 58.4
!! case h4rjb2rrup:
2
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
