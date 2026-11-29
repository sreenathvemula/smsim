!! Control file for program fmrsk_loop_fas_drvr
!! Revision date of the control file:
   01/24/21
!! Name of Summary File:
fas_freq_ind.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
ofr.params
!! Name of Output Column File:
fas_freq_ind.col
!! Character tag (first character skipped by the Fortran read):
 fmrs
!! Are the predictor variables frequencies? (Y/N):
Y
!! log-spaced predictor variables (0) or individual (1):
1
!! predictor variables:
5 0.01, 0.1, 0.2, 1.0, 2.0
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
2 5.0 6.5
!! k0 from params (-1), log (0), individual (1):
1
!! k0 line:
2 0.01 0.04
!! log-spaced distances (0) or individual (1):
1
!! distances:
2 10.0 50.0
!! case h4rjb2rrup:
2
!! case 1 parameters:
3.75  0.0
 0.0 0.0 0.0
 7.50  0.0
!! stress from params (-1), log (0), individual (1):
1
!! stress line:
2 100.0 200.0

Stop
