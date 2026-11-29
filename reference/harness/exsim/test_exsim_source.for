! Driver for sourceSpectra, amplf, q_func, gsprd_f and the spectral constant of computeStochasticWave, with the
! values that getInputParameters and getAmps return for a params file.
! Usage (run in the folder of the files named in the params file): test_exsim_source.exe params_file output_prefix
! Writes <prefix>_source.txt. The variable declarations repeat those of the main program, because
! sourceSpectra takes its parameters from the COMMON blocks of common_blocks.fi.
      program test_exsim_source
      USE my_subs
      real, allocatable, dimension(:,:) :: slipWeights
      real freq_out(10), rlow(10), a_s(10), b_s(10), m_s(10)
      real rpathdur(6), pathdur(6)
      real h, amag, r_ref
      dimension siteLocation(3000,2)
      character f_stem*120, fault_type*10, pf*500, pre*500
      logical specify_length, specify_width, move_site,
     :        write_site_files, isitecoordflag_reset, RandomHypocenters
      real f, dist, sf, am0, f0
      real fv(80), dv(4), f0v(2), sfv(2), c4v(2), fc4v(2), am0v(2)
      include 'common_blocks.fi'
      nu_Read_Params = 99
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
      dummy = gsprd_f_setup(r_ref,nsprd_segs,rlow,
     :                  a_s,b_s,m_s,
     :                  amag)

      open(unit=20, file=trim(pre)//'_source.txt', status='replace')
      const=prtitn*rtp*fs*(1.e-20)/(4.*pi*rho*beta**3.)
      write(20,'(a,1x,es17.9e3)') 'CONST', const

! frequencies: zero, a log grid, the nodes of the amplification tables, the filter and diminution corners
      nf = 0
      nf = nf + 1
      fv(nf) = 0.0
      do k = 1, 60
        nf = nf + 1
        fv(nf) = 0.004*(30000.0**(real(k-1)/59.0))
      end do
      fv(nf+1) = 0.5
      fv(nf+2) = 1.0
      fv(nf+3) = 2.0
      fv(nf+4) = 5.0
      fv(nf+5) = 10.0
      fv(nf+6) = 20.0
      fv(nf+7) = flocut
      fv(nf+8) = ft1
      fv(nf+9) = ft2
      fv(nf+10) = 15.0
      nf = nf + 10
      dv = (/ 1.0, 5.2, 30.0, 140.0 /)
      f0v = (/ 0.2, 3.0 /)
      sfv = (/ 1.0, 0.37 /)
      c4v = (/ 3.0, 12.0 /)
      fc4v = (/ 0.4, 0.15 /)
      am0v = (/ 1.0e22, 3.0e25 /)
      n = 0
      do id = 1, 4
        dist = dv(id)
        ga = gsprd_f(dist)
        write(20,'(a,1x,i2,2(1x,es17.9e3))') 'GA', id, dist, ga
        do ik = 1, 2
          sf = sfv(ik)
          c4taper = c4v(ik)
          fc4taper = fc4v(ik)
          do i0 = 1, 2
            f0 = f0v(i0)
            am0 = am0v(i0)
            do k = 1, nf
              f = fv(k)
              v = sourceSpectra(f, dist, const, sf, am0, f0)
              write(20,'(a,3(1x,i3),7(1x,es17.9e3),1x,es17.9e3)')
     :          'SS', id, ik, i0, f, dist, sf, am0, f0, c4taper,
     :          fc4taper, v
            end do
          end do
        end do
      end do
      do k = 1, nf
        f = fv(k)
        write(20,'(a,5(1x,es17.9e3))') 'AMPS', f,
     :    amplf(f, freq_crustal_amps, amp_crustal_amps, n_crustal_amps),
     :    amplf(f, freq_site_amps, amp_site_amps, n_site_amps),
     :    q_func(f, qr1,fr1,s1q, qt1,ft1,stq, ft2, qr2,fr2,s2q ),
     :    buttrlcf(f, flocut, nslope/2)
      end do
      close(20)
      stop
      end

      include 'exsim_dmb_included_subprograms.for'
