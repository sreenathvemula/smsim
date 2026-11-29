!! Control file for program tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params
!! Revision date of the control file:
   03/03/23
!! Name of Summary File:
sea_sktmr_full.sum
!! Comment:
<comment>
!! Name of file with SMSIM input parameters:
stafford.optimal_model.params
!! Name of Output Column File:
sea_sktmr_full.col
!! Name of sample file:
Sea_Q0_na_nb_ng_samples.csv
!! nsamples:
2
!! Write a subset of usual output information:
N
!! Character tag:
tg
!! Fractional damping:
0.05
!! Order of loops:
SKTMR
!! log-spaced periods (0) or individual periods (1):
1
!! compute pgv and pga also if log-spaced? (Y/N):
N
!! periods:
3 -1.0 0.2 1.0
!! magnitudes: individual (1) or linearly spaced (0):
1
!! magnitudes:
2 5.0 6.5
!! k0 from params (-1), log (0), individual (1):
1
!! k0 line:
1 0.02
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
-1
!! stress line:
4 1.0 1000.0

Stop
