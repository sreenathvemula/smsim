!Control file for program reff
! Revision of program involving a change in the control file on this date:
   02/17/09
!MW, Stress 
  7.0 140.0
!lat and lon of upper edge of fault
  0.0 0.0  
!strike,dip, depth of fault
  0.0 90.0 0.0
!fault type (S=strikeslip; R=reverse; N=normal; U=undifferentiated)
! (Only used if Wells and Coppersmith is used to obtain FL and FW).
  R
!fault length and width, dl, dw, stress_ref
  29.4 9.0 1.5 1.5 70.0 ! used for WC scaling
|gsprd: r_ref, nsegs, (rlow, a_s, b_s, m_s)
    1.0
    4
      1.0 -1.0 0.0 6.0
      30.0 -0.5 0.1 6.0
      80.0 0.3 0.0 6.0
      200.0 -1.5 0.0 6.0
!q: fr1, Qr1, s1, ft1, ft2, fr2, qr2, s2, c_q
   1.0 1000.0 0.0 1.4242 1.4242 1.0 893.0 0.32 3.7
!fq
   10.0
!Output file names stem
  reff_gsprd_4seg
!Number of Sites, coord flag (1=lat,long; 2=R,Az; 3=N,E)
   4 3
!Coordinates of each site
 14.7 2.5
 14.7 160.0
 31.9 0.0
 189.4 0.0
!Move the sites to the midpoint and end of the surface projection 
!of the upper edge of the fault if isitecoordflag = 3 and 
 N

!second block
   1 3
 1.0 1.0
