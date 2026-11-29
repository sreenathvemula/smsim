!! Control file for program tmrsk_loop_td_drvr
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
td_badperlog.sum
!! Comment:
td test
!! Name of file with SMSIM input parameters:
ena_td5.params
!! Name of Output Column File:
td_badperlog.col
!! Write a subset of usual output information:
Y
!! Character tag (first character is skipped by the Fortran read):
tmrs
!! Fractional damping:
0.05
!! log-spaced periods (0) or individual periods (1):
0
!! periods:
2 0.0 1.0
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
1 5.5
!! k0 from params (-1), log (0), individual (1):
1
!! k0 line:
2 0.01 0.04
!! log-spaced distances (0) or individual (1):
1
!! distances:
2 10.0 40.0
!! case h4rjb2rrup:
2
!! mech:
1
!! case 1 parameters:
3.75  0.0
 0.0 0.0 0.0
 7.50  0.0
!! stress from params (-1), log (0), individual (1):
1
!! stress line:
2 100.0 200.0

Stop
