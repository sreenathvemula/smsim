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
    3
      1.0 -1.3 0.0 6.5
      70.0 0.2 0.0 6.5
      140.0 -0.5 0.0 6.5
!q: fr1, Qr1, s1, ft1, ft2, fr2, qr2, s2, c_q
   1.0 1000.0 0.0 1.4242 1.4242 1.0 893.0 0.32 3.7
!fq
   10.0
!Output file names stem
  reff_many_sites
!Number of Sites, coord flag (1=lat,long; 2=R,Az; 3=N,E)
   20 2
!Coordinates of each site
 1.0 45.0
 1.333521432163324 45.0
 1.7782794100389228 45.0
 2.371373705661655 45.0
 3.1622776601683795 45.0
 4.216965034285822 45.0
 5.623413251903491 45.0
 7.498942093324558 45.0
 10.0 45.0
 13.33521432163324 45.0
 17.78279410038923 45.0
 23.71373705661655 45.0
 31.622776601683793 45.0
 42.169650342858226 45.0
 56.23413251903491 45.0
 74.98942093324558 45.0
 100.0 45.0
 133.3521432163324 45.0
 177.82794100389228 45.0
 237.13737056616552 45.0
!Move the sites to the midpoint and end of the surface projection 
!of the upper edge of the fault if isitecoordflag = 3 and 
 N

!second block
   1 3
 1.0 1.0
