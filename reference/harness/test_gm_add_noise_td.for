! Driver for gm_add_noise_td (patched copy in build/, see build_gm_add_noise_td.sh).
!   test_gm_add_noise_td.exe <case label> <params file>
! It sets up the run as gm_td_drvr does (amag = 5.5, r = 20 km, rmod_calc, Get_Npts_for_TD_Calcs,
! iseed = -abs(seed)), sets the case options, calls gm_add_noise_td and writes every output to
! ../data/gm_add_noise_td_<label>.txt as "name values" lines (es17.9e3).
      program test_gm_add_noise_td
      character label*40, pfile*400
      call get_command_argument(1, label)
      call get_command_argument(2, pfile)
      call get_params(trim(pfile), .true.)
      call run_it(trim(label))
      stop
      end

      subroutine run_it(label)
      character label*(*), fn*200, psvcalc*1, save_fas*1
      real per(10), psvsim(10), psvsim_std(10), psvsimgm(10),
     :     psvsimgm_std(10)
      real freq_spike(5), acc_spike(5)
      real freq_fas_sim(2000), fas_sim(2000)
      real acc_save(:), vel_save(:), dis_save(:)
      allocatable :: acc_save, vel_save, dis_save
      real rmod_calc
      include 'smsim.fi'

      amag = 5.5
      r = 20.0
      am0 = 10.**(1.5*amag + 16.05)
      rmod = rmod_calc(r, amag,
     :                  iflag_f_ff, nlines_f_ff,
     :                  c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :                  c3_log10_f_ff, c4_log10_f_ff,
     :                  m1t_f_ff, m2t_f_ff,
     :                  c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff,
     :                                                          f_ff)
      new_mr = .true.
      call Get_Npts_for_TD_Calcs(nstart, nstop, npw2, te, ntaper)
      iseed = -abs(seed)
      iseed2 = -abs(31)

! defaults
      per(1) = 0.1
      per(2) = 0.5
      per(3) = 1.0
      nper = 3
      damp = 0.05
      acc_white = 0.0
      n_spike = 0
      save_fas = 'N'
      nfreq_fas = 100
      nacc_save = 2
      itype_mean = 0
      t4s = 1.0
      t4e = 6.0
      spec_mean = 0.3
      flc = 0.0
      fhc = 0.0
      nslope_lc = 0
      nslope_hc = 0
      icaus = 0
      tb = 0.0
      te_taper = 0.0
      freq_spike(1) = 1.5
      acc_spike(1) = 3.0
      freq_spike(2) = 4.0
      acc_spike(2) = 0.0
      freq_spike(3) = 2.5
      acc_spike(3) = 1.0

      if (label == 'noise_mean1') then
        acc_white = 2.0
        n_spike = 3
        itype_mean = 1
        save_fas = 'Y'
        nacc_save = 1
      else if (label == 'meanm1') then
        itype_mean = -1
        n_spike = 1
      else if (label == 'lc_a') then
        flc = 0.1
        nslope_lc = 3
        icaus = 0
        tb = 0.5
        te_taper = 0.5
        save_fas = 'Y'
        itype_mean = 1
      else if (label == 'hc_a') then
        fhc = 10.0
        nslope_hc = 6
        icaus = 0
        tb = 0.2
        te_taper = 0.2
        save_fas = 'Y'
      else if (label == 'band_a') then
        flc = 0.2
        fhc = 8.0
        nslope_lc = 8
        nslope_hc = 8
        icaus = 0
        tb = 0.3
        te_taper = 0.1
        save_fas = 'Y'
        acc_white = 1.0
        itype_mean = 1
      else if (label == 'lc_c') then
        flc = 0.1
        nslope_lc = 3
        icaus = 1
        save_fas = 'Y'
      else if (label == 'hc_c') then
        fhc = 10.0
        nslope_hc = 5
        icaus = 1
      else if (label == 'band_c') then
        flc = 0.2
        fhc = 8.0
        nslope_lc = 4
        nslope_hc = 6
        icaus = 1
      else if (label == 'notch_a') then
        flc = 2.0
        fhc = 2.0
        nslope_lc = 3
        nslope_hc = 1
        icaus = 0
        tb = 0.1
        te_taper = 0.1
        save_fas = 'Y'
      else if (label == 'notch_c') then
        flc = 2.0
        fhc = 2.0
        nslope_lc = 3
        nslope_hc = 1
        icaus = 1
      else if (label == 'wa') then
        per(1) = -2.0
        nper = 1
        itype_mean = 1
        save_fas = 'Y'
      else if (label == 'wwssn') then
        per(1) = -3.0
        nper = 1
        save_fas = 'Y'
      else if (label /= 'base') then
        write(*,*) ' unknown case ', label
        stop
      end if

      do i = 1, 10
        psvsim(i) = -1.0
        psvsim_std(i) = -1.0
        psvsimgm(i) = -1.0
        psvsimgm_std(i) = -1.0
      end do
      psvcalc = 'N'
      allocate (acc_save(npw2), vel_save(npw2), dis_save(npw2))

      call gm_add_noise_td(per, nper, iseed2, acc_white,
     :   freq_spike, acc_spike, n_spike,
     :   save_fas, freq_fas_sim, fas_sim, nfreq_fas,
     :   psvsim, psvsim_std,
     :   pgasim, pgasim_std,
     :   pgvsim, pgvsim_std,
     :   pgdsim, pgdsim_std,
     :   arias, arias_std,
     :   psvsimgm, psvsimgm_std,
     :   pgasimgm, pgasimgm_std,
     :   pgvsimgm, pgvsimgm_std,
     :   pgdsimgm, pgdsimgm_std,
     :   ariasgm, ariasgm_std,
     :   dur_75_05, dur_75_05gm,
     :   psvcalc, nacc_save, acc_save, vel_save, dis_save,
     :   nstart, nstop, npw2, te, ntaper,
     :   itype_mean, t4s, t4e, spec_mean,
     :   flc, nslope_lc, fhc, nslope_hc, icaus, tb, te_taper)

      fn = '../data/gm_add_noise_td_'//trim(label)//'.txt'
      open(unit=40, file=trim(fn), status='replace')
      write(40,'(a,1x,i8)') 'npw2', npw2
      write(40,'(a,1x,a)') 'psvcalc', psvcalc
      call put('scalars', (/pgasim, pgasim_std, pgvsim, pgvsim_std,
     :   pgdsim, pgdsim_std, arias, arias_std, pgasimgm, pgasimgm_std,
     :   pgvsimgm, pgvsimgm_std, pgdsimgm, pgdsimgm_std, ariasgm,
     :   ariasgm_std, dur_75_05, dur_75_05gm/), 18)
      if (psvcalc == 'Y') then
        call put('psvsim', psvsim, nper)
        call put('psvsim_std', psvsim_std, nper)
        call put('psvsimgm', psvsimgm, nper)
        call put('psvsimgm_std', psvsimgm_std, nper)
      end if
      if (nacc_save > 0) then
        call put('acc_save', acc_save, npw2)
        call put('vel_save', vel_save, npw2)
        call put('dis_save', dis_save, npw2)
      end if
      if (save_fas == 'Y') then
        call put('freq_fas_sim', freq_fas_sim, nfreq_fas)
        call put('fas_sim', fas_sim, nfreq_fas)
      end if
      close(40)
      return
      end

      subroutine put(name, a, n)
      character name*(*)
      real a(*)
      write(40,'(a,1x,*(es17.9e3,1x))') name, (a(i), i=1,n)
      return
      end

! rscalc_interp_acc is called by gm_add_noise_td.for but defined nowhere in source_code. gm_td replaced it
! in 2018 by rs_calc without straight-line interpolation; this shim does the same.
      subroutine rscalc_interp_acc(acc, na, omega, damp, dt, rd, rv, aa)
      real acc(*)
      logical use_straightline_interp
      v0 = 0.0
      d0 = 0.0
      use_straightline_interp = .false.
      call rs_calc(acc, na, omega, damp, dt, v0, d0,
     :             use_straightline_interp, rd, rv, aa)
      return
      end

! gm_add_noise_td.for calls filter with the pre-2017 argument list. The 2017 note in filter says to determine
! the filter type in the calling program: NOTCH if flc = fhc /= 0, BAND if both are nonzero, otherwise LC or HC.
      subroutine filter_old(a, npts, dt, flc, nroll_lc, fhc, nroll_hc,
     :                      icaus, d4notch)
      real a(*)
      character ftype*8
      if (flc == fhc .and. flc /= 0.0) then
        ftype = 'NOTCH'
      else if (flc /= 0.0 .and. fhc /= 0.0) then
        ftype = 'BAND'
      else if (flc /= 0.0) then
        ftype = 'LC'
      else
        ftype = 'HC'
      end if
      nc = len_trim(ftype)
      call filter(a, npts, dt, flc, nroll_lc, icaus, fhc, nroll_hc,
     :            icaus, icaus, d4notch, ftype, nc)
      return
      end

      include 'gm_add_noise_td_patched.for'
      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
