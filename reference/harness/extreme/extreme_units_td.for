! Extreme-argument calls of the time-domain path routines, one case per process:
!   extreme_units_td.exe spect <label> M R fosc damp nf f1 ... fnf
!   extreme_units_td.exe acc   <label> M R
!   extreme_units_td.exe rng   <seed> <iran_type> n
! <label> names the params file $EXTREME_PARAMS/x_<label>.params (read with get_params, tdflag true).
! spect: rmod_calc, spect_scale, const_am0_gsprd, then on the frequencies f1..fnf the factors of spect_amp and
!   spect_amp itself for ground motion (idva 0, 1, 2), an oscillator (iaorins 2, idva 0, 1, 2, fosc, damp),
!   Wood-Anderson (3) and WWSSN-SP (4).
! acc: what a_ts_drvr does for one simulation (get_npts_for_td_calcs, seed, acc_ts); the series is summarised.
! rng: the first n values of ran1 (iran_type 1) or gasdev (iran_type 0) for iseed = -abs(seed).
! Output: one line per name "name v1 v2 ..." (es17.9e3 for REAL) on standard output.
      program extreme_units_td
      character kind*20, label*80, a*80, pfile*400, pdir*300
      call get_command_argument(1, kind)
      call get_command_argument(2, label)
      call get_environment_variable('EXTREME_PARAMS', pdir)
      pfile = trim(pdir)//'/x_'//trim(label)//'.params'
      if (trim(kind) == 'ldreal') then
        call do_ldreal()
        stop
      else if (trim(kind) == 'locate') then
        call do_locate()
        stop
      else if (trim(kind) == 'npw2') then
        call do_npw2()
        stop
      else if (trim(kind) == 'rs') then
        call do_rs()
        stop
      end if
      if (trim(kind) == 'rng') then
        call do_rng()
        stop
      end if
      call get_params(trim(pfile), .true.)
      if (trim(kind) == 'spect') call do_spect()
      if (trim(kind) == 'acc') call do_acc()
      stop
      end

      subroutine getarg_r(k, x)
      character a*80
      call get_command_argument(k, a)
      read(a, *) x
      return
      end

      subroutine do_spect()
      parameter (nfmax = 40)
      real fr(nfmax), v(nfmax), x, amag_in, r_in, fosc_in, damp_in
      real rmod_calc, spect_amp, spect_shape
      real crustal_amp_factor, buttrlcf, high_cut_filter, dimin, q
      real gsprd_freq, tr1, trref
      real dursource, durpath
      include 'bt12osc.fi'
      include 'smsim.fi'
      call getarg_r(3, amag_in)
      call getarg_r(4, r_in)
      call getarg_r(5, fosc_in)
      call getarg_r(6, damp_in)
      call getarg_r(7, x)
      nf = nint(x)
      do i = 1, nf
        call getarg_r(7 + i, fr(i))
      end do
      amag = amag_in
      r = r_in
      rjb = r_in
      rrup = r_in
      h4rjb2rrup = 0.0
      am0 = 10.**(1.5*amag + 16.05)
      rmod = rmod_calc(r, amag,
     :       iflag_f_ff, nlines_f_ff,
     :       c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :       c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :       c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
      call spect_scale()
      dursource_calc = dursource(w_fa, fa, w_fb, fb)
      durpath_calc = durpath(rmod, nknots, rdur, dur, slast,
     :                       numsource, amag)
      call const_am0_gsprd()
      v(1) = rmod
      v(2) = f_ff
      v(3) = am0
      v(4) = stress
      v(5) = fa
      v(6) = fb
      v(7) = am0b_m0
      v(8) = dursource_calc
      v(9) = durpath_calc
      v(10) = const
      v(11) = freq_indep_factor
      v(12) = gsprd
      v(13) = slope
      v(14) = kappa_f(amag)
      call wr('scal', v, 14)

      do i = 1, nf
        v(i) = buttrlcf(fr(i), fcut, norder)
      end do
      call wr('butt', v, nf)
      do i = 1, nf
        v(i) = high_cut_filter(fr(i))
      end do
      call wr('hcut', v, nf)
      do i = 1, nf
        v(i) = spect_shape(fr(i), fa, fb, pf_a, pd_a, pf_b, pd_b,
     :                     am0b_m0, numsource)
      end do
      call wr('shape', v, nf)
      do i = 1, nf
        v(i) = crustal_amp_factor(fr(i), namps, famp, amp, 2)
      end do
      call wr('crust', v, nf)
      do i = 1, nf
        v(i) = dimin(fr(i))
      end do
      call wr('dimin', v, nf)
      do i = 1, nf
        v(i) = q(fr(i))
      end do
      call wr('q', v, nf)
      do i = 1, nf
        v(i) = 1.0
        if (i_gsprd_option > 0 .and. i_gsprd_option < 6) then
          tr1 = r1_dmb_gsprd
          trref = r_ref
          v(i) = gsprd_freq(fr(i), rmod, trref, i_gsprd_option,
     :       tr1, pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf,
     :       pgsprd_r_gt_r1, ft1_dmb_gsprd, ft2_dmb_gsprd)
        end if
      end do
      call wr('gsf', v, nf)

      iaorins = 1
      do idva = 0, 2
        do i = 1, nf
          v(i) = spect_amp(fr(i))
        end do
        call wr_idx('amp_i1_d', idva, v, nf)
      end do
      iaorins = 2
      fosc = fosc_in
      damp = damp_in
      do idva = 0, 2
        do i = 1, nf
          v(i) = spect_amp(fr(i))
        end do
        call wr_idx('amp_i2_d', idva, v, nf)
      end do
      iaorins = 3
      idva = 2
      do i = 1, nf
        v(i) = spect_amp(fr(i))
      end do
      call wr('amp_i3', v, nf)
      iaorins = 4
      idva = 2
      do i = 1, nf
        v(i) = spect_amp(fr(i))
      end do
      call wr('amp_i4', v, nf)
      return
      end

      subroutine do_acc()
      real amag_in, r_in, rmod_calc
      real acc(:), s(40), vmax, vmin
      allocatable :: acc
      double precision sum, sumsq
      include 'bt12osc.fi'
      include 'smsim.fi'
      call getarg_r(3, amag_in)
      call getarg_r(4, r_in)
      amag = amag_in
      r = r_in
      am0 = 10.**(1.5*amag + 16.05)
      rmod = rmod_calc(r, amag,
     :       iflag_f_ff, nlines_f_ff,
     :       c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :       c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :       c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
      new_mr = .true.
      call Get_Npts_for_TD_Calcs(nstart, nstop, npw2, te, ntaper)
      s(1) = float(nstart)
      s(2) = float(nstop)
      s(3) = float(npw2)
      s(4) = te
      s(5) = float(ntaper)
      s(6) = dursource_calc
      s(7) = durpath_calc
      call wr('grid', s, 7)
      if (npw2 < 2 .or. nstart < 1 .or. nstop > npw2) then
        write(*,'(a)') 'UB'
        return
      end if
      allocate (acc(npw2))
      if (seed == -999) then
        iseed = -123
      else
        iseed = -abs(seed)
      end if
      call acc_ts(acc, nstart, nstop, npw2, te, ntaper)
      sum = 0.0d0
      sumsq = 0.0d0
      vmax = acc(1)
      vmin = acc(1)
      do i = 1, npw2
        sum = sum + dble(acc(i))
        sumsq = sumsq + dble(acc(i))**2
        if (acc(i) > vmax) vmax = acc(i)
        if (acc(i) < vmin) vmin = acc(i)
      end do
      s(1) = sngl(sum)
      s(2) = sngl(sumsq)
      s(3) = vmax
      s(4) = vmin
      call wr('stats', s, 4)
      n = min(npw2, 32)
      do i = 1, n
        k = 1 + ((i-1)*(npw2-1))/max(n-1, 1)
        s(i) = acc(k)
      end do
      call wr('samples', s, n)
      return
      end

      subroutine do_rng()
      real x, seedr, vals(40), ran1, gasdev
      character a*80
      include 'bt12osc.fi'
      include 'smsim.fi'
      call get_command_argument(2, a)
      read(a, *) seedr
      iseed = -abs(seedr)
      call get_command_argument(3, a)
      read(a, *) iran
      call get_command_argument(4, a)
      read(a, *) n
      do i = 1, n
        if (iran == 0) then
          vals(i) = gasdev(iseed)
        else
          vals(i) = ran1(iseed) - 0.5
        end if
      end do
      call wr('rng', vals, n)
      return
      end

      subroutine do_ldreal()
! list-directed output of REAL values given as arguments 2 ...
      real x
      character a*80
      n = command_argument_count()
      do i = 2, n
        call get_command_argument(i, a)
        read(a, *) x
        write(*,*) x
      end do
      return
      end

      subroutine do_locate()
! locate <n> x1 ... xn <x>
      real xx(60), x, v(2)
      call getarg_r(2, x)
      n = nint(x)
      do i = 1, n
        call getarg_r(2 + i, xx(i))
      end do
      call getarg_r(3 + n, x)
      call locate(xx, n, x, j)
      v(1) = float(j)
      call wr('locate', v, 1)
      return
      end

      subroutine do_npw2()
      real v(2), x
      call getarg_r(2, x)
      npts = nint(x)
      call getarg_r(3, x)
      call get_npw2(npts, x, npw2)
      v(1) = float(npw2)
      call wr('npw2', v, 1)
      return
      end

      subroutine do_rs()
! rs <omega> <damp> <dt> <na> a1 ... ana
      real acc(60), omega, damp, dt, x, rd, rv, aa, v(3)
      call getarg_r(2, omega)
      call getarg_r(3, damp)
      call getarg_r(4, dt)
      call getarg_r(5, x)
      na = nint(x)
      do i = 1, na
        call getarg_r(5 + i, acc(i))
      end do
      call rs_calc(acc, na, omega, damp, dt, 0.0, 0.0, .false., rd, rv, aa)
      v(1) = rd
      v(2) = rv
      v(3) = aa
      call wr('rs', v, 3)
      return
      end

      subroutine wr(name, a, n)
      character name*(*)
      real a(*)
      write(*,'(a,1x,*(es17.9e3,1x))') trim(name), (a(i), i=1,n)
      return
      end

      subroutine wr_idx(name, k, a, n)
      character name*(*)
      real a(*)
      write(*,'(a,i0,1x,*(es17.9e3,1x))') trim(name), k, (a(i), i=1,n)
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
