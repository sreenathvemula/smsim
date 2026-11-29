! Instrumented copy of a_ts_drvr for stage tests. One run handles one case:
!   test_ats_stages.exe <tag>_<M> <params file>        (R = 20 km, e.g. label ena_5.0)
! It follows a_ts_drvr (am0, rmod_calc, new_mr, Get_Npts_for_TD_Calcs, iseed = -abs(seed), three
! simulations with acc_ts) but calls acc_ts_dbg, a copy of acc_ts that dumps its stages.
! Then it computes response spectra of simulation 1 with rs_calc and calls gm_td (three simulations,
! same seed) so that the averaging, durations and Arias intensity are covered as well.
! Output:
!   ../data/ats_<label>.txt   scalars and short arrays, "name values" lines (es17.9e3)
!   ../data/ats_<label>.bin   unformatted stream of float32 arrays, in this order:
!        noise (nstop-nstart+1), windowed (npw2), fft (npw2), spect (npw2/2: bins 1 ... npw2/2-1
!        then Nyquist), scaled (npw2), acc sim 1, acc sim 2, acc sim 3 (npw2 each),
!        gm_td: acc_save, vel_save, dis_save (npw2 each; simulation 2)
! gm_td also writes SD_sims.out to the working folder; build_td.sh moves it away.
      program test_ats_stages
      character label*60, pfile*400, magstr*20
      real amag_in
      call get_command_argument(1, label)
      call get_command_argument(2, pfile)
      k = index(label, '_', .true.)
      magstr = label(k+1:)
      read(magstr, *) amag_in
      call get_params(trim(pfile), .true.)
      call run_it(trim(label), amag_in)
      stop
      end

      subroutine run_it(label, amag_in)
      character label*(*), fn*200
      real amag_in
      real pga(3), v(40), per(20)
      real acc(:), acc1(:)
      allocatable :: acc, acc1
      real psvsim(20), psvsim_std(20), psvsimgm(20), psvsimgm_fctr(20)
      real acc_save(:), vel_save(:), dis_save(:)
      allocatable :: acc_save, vel_save, dis_save
      real rdv(20), rvv(20), aav(20), psvv(20)
      real rmod_calc
      character psvcalc*1
      include 'smsim.fi'

      amag = amag_in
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
      allocate (acc(npw2), acc1(npw2))

      fn = '../data/ats_'//label//'.bin'
      open(unit=31, file=trim(fn), access='stream', form='unformatted',
     :     status='replace')
      fn = '../data/ats_'//label//'.txt'
      open(unit=32, file=trim(fn), status='replace')

      if(seed == -999) then
        iseed = -987654
      else
        iseed = -abs(seed)
      end if

      do isim = 1, 3
        call acc_ts_dbg(acc, nstart, nstop, npw2, te, ntaper, isim)
        call mnmax(acc, 1, npw2, 1, amin, amax)
        pga(isim) = max(abs(amin), abs(amax))
        write(31) (acc(i), i=1,npw2)
        if (isim .eq. 1) then
          do i = 1, npw2
            acc1(i) = acc(i)
          end do
        end if
      end do

! scalars
      v(1) = float(nstart)
      v(2) = float(nstop)
      v(3) = float(npw2)
      v(4) = te
      v(5) = float(ntaper)
      v(6) = rmod
      v(7) = am0
      v(8) = fa
      v(9) = fb
      v(10) = dursource_calc
      v(11) = durpath_calc
      v(12) = tshift
      v(13) = pga(1)
      v(14) = pga(2)
      v(15) = pga(3)
      call wr(32, 'scalars', v, 15)

! response spectra of simulation 1 (20 periods 0.05 ... 10 s, 5 percent damping)
      damp = 0.05
      do ip = 1, 20
        per(ip) = 10.0**(log10(0.05) + (log10(10.0) - log10(0.05))
     :                   *float(ip-1)/19.0)
        omega = twopi/per(ip)
        d0 = 0.0
        v0 = 0.0
        call rs_calc(acc1, npw2, omega, damp, dt, v0, d0, .false.,
     :               rd, rv, aa)
        rdv(ip) = rd
        rvv(ip) = rv
        aav(ip) = aa
        psvv(ip) = omega*rd
      end do
      call wr(32, 'per', per, 20)
      call wr(32, 'rd', rdv, 20)
      call wr(32, 'rv', rvv, 20)
      call wr(32, 'aa', aav, 20)
      call wr(32, 'psv', psvv, 20)

! gm_td, three simulations, same seed
      nsims = 3
      allocate (acc_save(npw2), vel_save(npw2), dis_save(npw2))
      psvcalc = 'Y'
      call gm_td(per, 20,
     :    psvsim, psvsim_std,
     :    pgasim, pgasim_std,
     :    pgvsim, pgvsim_std,
     :    pgdsim, pgdsim_std,
     :    arias, arias_std,
     :    psvsimgm, psvsimgm_fctr,
     :    pgasimgm, pgasimgm_fctr,
     :    pgvsimgm, pgvsimgm_fctr,
     :    pgdsimgm, pgdsimgm_fctr,
     :    ariasgm, ariasgm_fctr,
     :    dur_75_05, dur_75_05gm,
     :    dur_95_05, dur_95_05gm,
     :    psvcalc, 2, acc_save, vel_save, dis_save,
     :    nstart, nstop, npw2, te, ntaper)
! gm_td writes SD_sims.out to the working folder: keep it for the test of that file
      istat = rename('SD_sims.out', '../data/ats_'//trim(label)//'_SD_sims.out')
      call wr(32, 'gm_psvsim', psvsim, 20)
      call wr(32, 'gm_psvsim_std', psvsim_std, 20)
      call wr(32, 'gm_psvsimgm', psvsimgm, 20)
      call wr(32, 'gm_psvsimgm_fctr', psvsimgm_fctr, 20)
      v(1) = pgasim
      v(2) = pgasim_std
      v(3) = pgvsim
      v(4) = pgvsim_std
      v(5) = pgdsim
      v(6) = pgdsim_std
      v(7) = arias
      v(8) = arias_std
      v(9) = pgasimgm
      v(10) = pgasimgm_fctr
      v(11) = pgvsimgm
      v(12) = pgvsimgm_fctr
      v(13) = pgdsimgm
      v(14) = pgdsimgm_fctr
      v(15) = ariasgm
      v(16) = ariasgm_fctr
      v(17) = dur_75_05
      v(18) = dur_75_05gm
      v(19) = dur_95_05
      v(20) = dur_95_05gm
      call wr(32, 'gm_scalars', v, 20)
      write(31) (acc_save(i), i=1,npw2)
      write(31) (vel_save(i), i=1,npw2)
      write(31) (dis_save(i), i=1,npw2)
      close(31)
      close(32)
      return
      end

      subroutine wr(nu, name, a, n)
      character name*(*)
      real a(*)
      write(nu,'(a,1x,*(es17.9e3,1x))') trim(name), (a(i), i=1,n)
      return
      end

!----------------- acc_ts_dbg: acc_ts with stage dumps (unit 31) -----------------
      subroutine acc_ts_dbg(acc, nstart, nstop, npw2, te, ntaper, isim)

      real acc(*)
      real work(:)
      allocatable :: work
      real samp(:)
      allocatable :: samp

      include 'smsim.fi'

      ndimen = npw2
      allocate (work(ndimen) )
      allocate (samp(npw2/2) )

      do i = 1, ndimen
        acc(i)=0.
        work(i) = 0.
      end do

      if (iran_type .eq. 0) then
        do i = nstart, nstop
          work(i) = gasdev(iseed)
        end do
      else
        do i = nstart, nstop
          work(i) = ran1(iseed) - 0.5
        end do
      end if

      rmean = 0.0

      if (isim .eq. 1) write(31) (work(i), i=nstart,nstop)

      if(indxwind .eq. 0) then        ! BOX WINDOW
        do i = nstart, nstop
          work(i) = wind_box(i, nstart, nstop, ntaper) *
     :                  (work(i) - rmean)
        end do
      else                           ! EXPONENTIAL WINDOW
        do i = nstart, nstop
          t = float(i-nstart) * dt
          work(i) = wind_exp( t, te, eps_w, eta_w, new_mr) *
     :                 (work(i) - rmean)
        end do
      end if

      if (isim .eq. 1) write(31) (work(i), i=1,npw2)

      call realft(work,npw2,+1)
      if (isim .eq. 1) write(31) (work(i), i=1,npw2)

      call avgsq_realft(work,npw2,avgsqamp)
      sqrt_avgsqamp = sqrt(avgsqamp)

      call const_am0_gsprd()

      iaorins = 1
      idva = 2

      df = 1.0/(float(npw2)*dt)
      do i = 2,npw2/2
        f = (i-1) * df
        samp(i-1) = spect_amp(f)
        sfact = samp(i-1)/ sqrt_avgsqamp
        work(2*i-1) = sfact * work(2*i-1)
        work(2*i)   = sfact * work(2*i)
      end do
      work(1) = 0.0
      fnyq = 1.0/(2.0*dt)
      samp(npw2/2) = spect_amp(fnyq)
      work(2) = spect_amp(fnyq) * work(2)/ sqrt_avgsqamp

      if (isim .eq. 1) then
        write(31) (samp(i), i=1,npw2/2)
        write(31) (work(i), i=1,npw2)
        write(32,'(a,1x,2(es17.9e3,1x))') 'avgsq', avgsqamp,
     :       sqrt_avgsqamp
      end if

      call realft(work,npw2,-1)

      afact = 2 * df
      do i = 1, npw2
        acc(i) = afact * work(i)
      end do

      deallocate (work)
      deallocate (samp)
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
