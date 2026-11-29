! Control file for program tbl_rv_drvr
! Revision of program involving a change in the control file on this date:
   08/24/10
!
!Name of Summary File:
 illtype.sum
!Comment:
 illegal i_type_rs = 3 keeps the previous unit factor
!Name of File with Input Parameters:
 ena_src11.params
!Name of Tag to Add to Output File (up to 60 characters):
 illegal_
!V1 V2 
 310.0 1500.0
!mag_start, dmag, nmag
 4.5 1.0 4
!rlow, rhigh, ndist (log spaced):
 2.0 300.0 4
!Units (0=cgs; 1=g):
 0
!Type of Response Spectrum (0=Sd; 1=PSV; 2=PSA):
 3
!damp, nper 
 0.05 2
!per, h (<0 = pgv; 0.0 = pga)
  0.5   1.0
  10.0   2.0
