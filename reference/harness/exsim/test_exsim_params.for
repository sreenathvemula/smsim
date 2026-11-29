! Driver for getInputParameters, getAmps and writePar of exsim_dmb.for.
! Usage (run in the folder that holds the files named in the params file, as the Fortran program does):
!   test_exsim_params.exe params_file output_prefix
! Writes <prefix>_values.txt (every value getInputParameters and getAmps return, 'name values' lines,
! REAL as es17.9e3) and <prefix>_parameters.out (writePar, called as the main program does).
! The variable declarations repeat those of the main program, because several values travel through
! the COMMON blocks of common_blocks.fi.
      program test_exsim_params
      USE my_subs
      real, allocatable, dimension(:,:) :: slipWeights
      real freq_out(10), rlow(10), a_s(10), b_s(10), m_s(10)
      real rpathdur(6), pathdur(6)
      real h, amag, r_ref
      dimension siteLocation(3000,2)
      character f_stem*120, fault_type*10, pf*500, pre*500
      logical specify_length, specify_width, move_site,
     :        write_site_files, isitecoordflag_reset, RandomHypocenters
      include 'common_blocks.fi'
      nu_Read_Params = 99
      nu_Write_Params = 98
      call get_command_argument(1, pf)
      call get_command_argument(2, pre)
      pi=4.0*atan(1.0)
      twopi = 2.0 * pi
      open(unit=nu_Read_Params, file=trim(pf), status='unknown')
      CALL GETINPUTPARAMETERS(nu_Read_Params,rho,beta,prtitn,rtp,fs,
     :     r_ref, nsprd_segs, rlow, a_s, b_s, m_s,fr1, qr1, s1q, ft1,
     :     ft2, fr2, qr2, s2q, c_q,
     :     qt1, stq, ndur_hinges, rpathdur, pathdur,
     :     durslope, fmax, akappa_0, dkappadmag, amagkref, akappa,
     :     flocut, nslope, iwind, taper, eps_w, eta_w, f_tb2te,
     :     f_te_xtnd, tpadl, tpadt, dt, iseed, nsims, amag, stress,
     :     FaultLat,FaultLon,FaultStrike,FaultDip,h,fault_type,
     :     FaultLength,FaultWidth,dl,dw,stress_ref,nl,nw,nsubs,
     :     specify_length, specify_width,vrup_beta,
     :     hyp_loc_fl, hyp_loc_fw, n_hypocenters, RandomHypocenters,
     :     i0_in, j0_in,
     :     i_rise_time, iDynamicFlag, pulsingPercent,
     :     iflagscalefactor, islipweight, slipWeights,
     :     iPapaFlag,PapaGama,PapaNu,PapaT0,PapaPeak,
     :     f_crustal_amps, f_site_amps,
     :     iflagfas_avg,iflagpsa_avg_over_sims,iflagpsa_avg_over_hypos,
     :     write_site_files, f_stem,
     :     damp, nfreq,freq1,freq2, nfout, freq_out,
     :     isitecoordflag, move_site, isitecoordflag_reset,
     :     numberOfSites, siteLocation)
      close(nu_Read_Params)
      CALL GETAMPS(nu_Read_Params,
     :   f_crustal_amps,
     :   n_crustal_amps, freq_crustal_amps, amp_crustal_amps,
     :   f_site_amps,
     :   n_site_amps, freq_site_amps, amp_site_amps)

      open(unit=20, file=trim(pre)//'_values.txt', status='replace')
      call dmpr('rho', rho)
      call dmpr('beta', beta)
      call dmpr('prtitn', prtitn)
      call dmpr('rtp', rtp)
      call dmpr('fs', fs)
      call dmpr('r_ref', r_ref)
      call dmpi('nsprd_segs', nsprd_segs)
      call dmpra('rlow', rlow, nsprd_segs)
      call dmpra('a_s', a_s, nsprd_segs)
      call dmpra('b_s', b_s, nsprd_segs)
      call dmpra('m_s', m_s, nsprd_segs)
      call dmpr('fr1', fr1)
      call dmpr('qr1', qr1)
      call dmpr('s1q', s1q)
      call dmpr('ft1', ft1)
      call dmpr('ft2', ft2)
      call dmpr('fr2', fr2)
      call dmpr('qr2', qr2)
      call dmpr('s2q', s2q)
      call dmpr('c_q', c_q)
      call dmpr('qt1', qt1)
      call dmpr('stq', stq)
      call dmpi('ndur_hinges', ndur_hinges)
      call dmpra('rpathdur', rpathdur, ndur_hinges)
      call dmpra('pathdur', pathdur, ndur_hinges)
      call dmpr('durslope', durslope)
      call dmpr('fmax', fmax)
      call dmpr('akappa_0', akappa_0)
      call dmpr('dkappadmag', dkappadmag)
      call dmpr('amagkref', amagkref)
      call dmpr('akappa', akappa)
      call dmpr('flocut', flocut)
      call dmpi('nslope', nslope)
      call dmpi('iwind', iwind)
      call dmpr('taper', taper)
      call dmpr('eps_w', eps_w)
      call dmpr('eta_w', eta_w)
      call dmpr('f_tb2te', f_tb2te)
      call dmpr('f_te_xtnd', f_te_xtnd)
      call dmpr('tpadl', tpadl)
      call dmpr('tpadt', tpadt)
      call dmpr('dt', dt)
      call dmpi('iseed', iseed)
      call dmpi('nsims', nsims)
      call dmpr('amag', amag)
      call dmpr('stress', stress)
      call dmpr('FaultLat', FaultLat)
      call dmpr('FaultLon', FaultLon)
      call dmpr('FaultStrike', FaultStrike)
      call dmpr('FaultDip', FaultDip)
      call dmpr('h', h)
      call dmps('fault_type', fault_type)
      call dmpr('FaultLength', FaultLength)
      call dmpr('FaultWidth', FaultWidth)
      call dmpr('dl', dl)
      call dmpr('dw', dw)
      call dmpr('stress_ref', stress_ref)
      call dmpi('nl', nl)
      call dmpi('nw', nw)
      call dmpi('nsubs', nsubs)
      call dmpl('specify_length', specify_length)
      call dmpl('specify_width', specify_width)
      call dmpr('vrup_beta', vrup_beta)
      call dmpr('hyp_loc_fl', hyp_loc_fl)
      call dmpr('hyp_loc_fw', hyp_loc_fw)
      call dmpi('n_hypocenters', n_hypocenters)
      call dmpl('RandomHypocenters', RandomHypocenters)
      call dmpi('i0_in', i0_in)
      call dmpi('j0_in', j0_in)
      call dmpi('i_rise_time', i_rise_time)
      call dmpi('iDynamicFlag', iDynamicFlag)
      call dmpr('pulsingPercent', pulsingPercent)
      call dmpi('iflagscalefactor', iflagscalefactor)
      call dmpi('islipweight', islipweight)
      do i = 1, nl
        write(20,'(a,i4,100000(1x,es17.9e3))') 'slipWeights', i,
     :        (slipWeights(i,j), j=1,nw)
      end do
      call dmpi('iPapaFlag', iPapaFlag)
      call dmpr('PapaGama', PapaGama)
      call dmpr('PapaNu', PapaNu)
      call dmpr('PapaT0', PapaT0)
      call dmpr('PapaPeak', PapaPeak)
      call dmps('f_crustal_amps', f_crustal_amps)
      call dmps('f_site_amps', f_site_amps)
      call dmpi('iflagfas_avg', iflagfas_avg)
      call dmpi('iflagpsa_avg_over_sims', iflagpsa_avg_over_sims)
      call dmpi('iflagpsa_avg_over_hypos', iflagpsa_avg_over_hypos)
      call dmpl('write_site_files', write_site_files)
      call dmps('f_stem', f_stem)
      call dmpr('damp', damp)
      call dmpi('nfreq', nfreq)
      call dmpr('freq1', freq1)
      call dmpr('freq2', freq2)
      call dmpi('nfout', nfout)
      call dmpra('freq_out', freq_out, nfout)
      call dmpi('isitecoordflag', isitecoordflag)
      call dmpl('move_site', move_site)
      call dmpl('isitecoordflag_reset', isitecoordflag_reset)
      call dmpi('numberOfSites', numberOfSites)
      do i = 1, numberOfSites
        write(20,'(a,i5,2(1x,es17.9e3))') 'siteLocation', i,
     :        siteLocation(i,1), siteLocation(i,2)
      end do
      call dmpi('n_crustal_amps', n_crustal_amps)
      call dmpra('freq_crustal_amps', freq_crustal_amps, n_crustal_amps)
      call dmpra('amp_crustal_amps', amp_crustal_amps, n_crustal_amps)
      call dmpi('n_site_amps', n_site_amps)
      call dmpra('freq_site_amps', freq_site_amps, n_site_amps)
      call dmpra('amp_site_amps', amp_site_amps, n_site_amps)
      close(20)

      open (nu_Write_Params,file=trim(pre)//'_parameters.out',
     :      status='unknown')
      CALL WRITEPAR(nu_Write_Params,
     :  FaultStrike,FaultDip,h, FaultLat, FaultLon,
     :  siteLocation,numberOfSites, move_site,
     :  fault_type, FaultLength, FaultWidth,nl,nw,dl,dw,
     :  specify_length, specify_width, stress_ref,
     :  vrup_beta,
     :  hyp_loc_fl, hyp_loc_fw, i0_in,j0_in,n_hypocenters,
     :  nsims,
     :  amag,
     :  stress,
     :  pulsingPercent,iDynamicFlag, i_rise_time,
     :  iPapaFlag,PapaGama,PapaNu,PapaT0,PapaPeak,
     :  iflagscalefactor,
     :  iflagfas_avg, iflagpsa_avg_over_hypos, iflagpsa_avg_over_sims,
     :  tpadl, tpadt,
     :  r_ref, nsprd_segs, rlow, a_s, b_s, m_s,
     :  rpathdur, pathdur, durslope, ndur_hinges
     :                   )
      close(nu_Write_Params)
      stop
      end

      subroutine dmpr(name, x)
      character name*(*)
      real x
      write(20,'(a,1x,es17.9e3)') name, x
      end
      subroutine dmpi(name, k)
      character name*(*)
      integer k
      write(20,'(a,1x,i12)') name, k
      end
      subroutine dmpl(name, l)
      character name*(*)
      logical l
      write(20,'(a,1x,l1)') name, l
      end
      subroutine dmps(name, s)
      character name*(*), s*(*)
      write(20,'(a,1x,a)') name, trim(s)
      end
      subroutine dmpra(name, x, n)
      character name*(*)
      real x(*)
      integer n
      write(20,'(a,100000(1x,es17.9e3))') name, (x(i), i=1,n)
      end

      include 'exsim_dmb_included_subprograms.for'
