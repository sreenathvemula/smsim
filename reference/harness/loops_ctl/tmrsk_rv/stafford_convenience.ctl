!! Control file for program tmrsk_loop_rv_drvr
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
stafford_convenience.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
stafford.convenience_model.params
!! Name of Output Column File:
stafford_convenience.col
!! Write a subset of usual output information:
Y
!! Character tag:
tmrs
!! Fractional damping:
0.05
!! Order of loops:
SKTMR
!! log-spaced periods (0) or individual periods (1):
1
!! compute pgv and pga also if log-spaced? (Y/N):
Y
!! periods:
3 0.0 0.2 1.0
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
1 6.0
!! k0 from params (-1), log (0), individual (1):
-1
!! k0 line:
1
!! log-spaced distances (0) or individual (1):
1
!! distances:
2 10.0 50.0
!! case h4rjb2rrup:
1
!! mech:
1
!! case 1 parameters:
3.75 8.0
 0.0 -1.706666667   0.303407407
 7.5 0.0
!! stress from params (-1), log (0), individual (1):
-1
!! stress line:
2 100.0 200.0

Stop
