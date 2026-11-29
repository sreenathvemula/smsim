! Driver for routines and Fortran side effects that the other drivers do not reach.
! Usage: test_closeout.exe <mode> <params file 1> <params file 2>   (build_closeout.sh)
!   misc    : spinsf, BJFV1V2F, cubic, mean, trapzd, midpnt, qromb, qmidpnt, sort, sort2, error
!   q       : the SAVE cache of q: values after get_params(file 1), then after get_params(file 2) in one process
!   stress  : spect_scale with an istress_model that has no CASE (stress keeps the previous value)
!   gsprd   : r_ref and r1_dmb_gsprd overwritten by gsprd_freq when spect_amp calls it
! Writes ../data/closeout_<mode>.txt as "name value(s)" lines (es17.9e3).
      program test_closeout
      character mode*20, f1*500, f2*500, outf*400
      call get_command_argument(1, mode)
      call get_command_argument(2, f1)
      call get_command_argument(3, f2)
      outf = '../data/closeout_'//trim(mode)//'.txt'
      open(unit=20, file=trim(outf), status='replace')
      if (trim(mode) == 'misc') then
        call run_misc(20)
      else if (trim(mode) == 'q') then
        call run_q(20, trim(f1), trim(f2))
      else if (trim(mode) == 'stress') then
        call run_stress(20, trim(f1), trim(f2))
      else if (trim(mode) == 'stressfresh') then
        call run_stress(20, ' ', trim(f2))
      else if (trim(mode) == 'argwarn') then
        call run_argwarn()
      else if (trim(mode) == 'smsimfas') then
        call run_fas(20, trim(f1))
      else if (trim(mode) == 'smc') then
        call run_smc(20)
      else if (trim(mode) == 'rngclock') then
        call run_rng(20)
      else if (trim(mode) == 'iaorins5') then
        call run_i5(20, trim(f1))
      else if (trim(mode) == 'gsprd') then
        call run_gsprd(20, trim(f1))
      end if
      close(20)
      stop
      end

      real function fx(x)
      fx = exp(-x)*cos(3.0*x) + x*x
      return
      end

      subroutine dsys(x, y, dydx)
      real x, y(*), dydx(*)
      dydx(1) = y(2)
      dydx(2) = -y(1) - 0.1*y(2) + x
      return
      end

      real function fy(x)
      fy = exp(-x) + 1.0/(1.0 + x*x)
      return
      end

      subroutine wr(nu, name, a, n)
      character name*(*)
      real a(*)
      write(nu,'(a,1x,*(es17.9e3,1x))') trim(name), (a(i), i=1,n)
      return
      end

      subroutine run_misc(nu)
      real fx, fy, spinsf, bjfv1v2f, cubic, gsprd_pwr_dmb, delta_gma_nov2011, v(60), a(60), b(60), s, ss
      external fx, fy
      real f(10), pers(7), vv(5,2), pr(5,5)
      character name*40
      data f /0.05, 0.1, 0.3, 0.75, 1.0, 1.7, 3.0, 5.0, 10.0, 20.0/
      data pers /0.0, 0.05, 0.1, 0.3, 1.0, 2.0, 5.0/
      data vv /760.0, 300.0, 0.0, 500.0, 400.0, 300.0, 760.0, 500.0, 0.0, 400.0/
      data pr /1.0, 0.75, 0.0, 0.49, 1.0,  1.2, 0.8, 0.1, 0.6, 0.9, 1.0, 1.0, 0.5, 0.3, 0.7,
     :         0.8, 0.75, 0.0, 0.1, 2.0,  1.0, 0.75, 0.25, 0.49, 1.0/
      do k = 1, 5
        do i = 1, 10
          v(i) = spinsf(f(i), pr(1,k), pr(2,k), pr(3,k), pr(4,k), pr(5,k))
        end do
        write(name,'(a,i0)') 'spinsf_', k
        call wr(nu, name, v, 10)
      end do
      do i = 1, 7
        v(i) = cubic(max(pers(i), 0.1))
      end do
      call wr(nu, 'cubic', v, 7)
      do k = 1, 5
        do i = 1, 7
          v(i) = bjfv1v2f(pers(i), vv(k,1), vv(k,2))
        end do
        write(name,'(a,i0)') 'bjfv1v2f_', k
        call wr(nu, name, v, 7)
      end do
      do i = 1, 12
        a(i) = 0.37*float(i)**1.5 - 2.0*float(mod(i,3))
      end do
      call mean(a, 1, 12, v(1))
      call mean(a, 3, 9, v(2))
      call mean(a, 5, 5, v(3))
      call wr(nu, 'mean', v, 3)
! trapzd and midpnt refinement sequences
      s = 0.0
      do n = 1, 7
        call trapzd(fx, 0.0, 2.0, s, n)
        v(n) = s
      end do
      call wr(nu, 'trapzd', v, 7)
      s = 0.0
      do n = 1, 6
        call midpnt(fx, 0.1, 2.0, s, n)
        v(n) = s
      end do
      call wr(nu, 'midpnt', v, 6)
      call qromb(fx, 0.0, 2.0, ss)
      v(1) = ss
      call qromb(fx, -1.0, 3.0, ss)
      v(2) = ss
      call wr(nu, 'qromb', v, 2)
      call qmidpnt(fy, 0.1, 2.0, ss)
      v(1) = ss
      call qmidpnt(fy, 0.5, 4.0, ss)
      v(2) = ss
      call wr(nu, 'qmidpnt', v, 2)
! Trapezoidal_Integration of a series with a nonzero initial value
      do i = 1, 30
        a(i) = 0.013*float(i) - 0.2 + 0.05*float(mod(i,5))
      end do
      call Trapezoidal_Integration(a, 30, 0.01, 0.5, b)
      call wr(nu, 'trapezoidal_integration', b, 30)
! one Cash-Karp step and one step with error control (n = 2 system)
      call rk_tests(nu)
! gsprd_optimal_stafford, gsprd_pwr_dmb and delta_gma_nov2011 on their own
      do k = 1, 6
        call gsprd_optimal_stafford(5.0*float(k)**2, 4.0*float(k)**2, 1.0, -1.16, 50.0, -0.5, v(k))
      end do
      call wr(nu, 'gsprd_optimal_stafford', v, 6)
      do k = 1, 10
        v(k) = gsprd_pwr_dmb(f(k), 30.0, 40.0, -1.0, -1.5, -0.5, 1.0, 4.0)
        v(10+k) = gsprd_pwr_dmb(f(k), 60.0, 40.0, -1.0, -1.5, -0.5, 1.0, 4.0)
      end do
      call wr(nu, 'gsprd_pwr_dmb', v, 20)
      do k = 1, 10
        v(k) = delta_gma_nov2011(f(k), 10.0)
        v(10+k) = delta_gma_nov2011(f(k), 80.0)
      end do
      call wr(nu, 'delta_gma_nov2011', v, 20)
! quicksorts, with many equal keys
      do n = 1, 3
        nn = 10*n + 11*(n-1)
        do i = 1, nn
          a(i) = float(mod(i*37+11, 9)) + 0.5*float(mod(i, 2))*float(n-1)
          b(i) = float(i)
        end do
        call sort2(nn, a, b)
        write(name,'(a,i0)') 'sort2_arr_', n
        call wr(nu, name, a, nn)
        write(name,'(a,i0)') 'sort2_brr_', n
        call wr(nu, name, b, nn)
        do i = 1, nn
          a(i) = float(mod(i*37+11, 9)) + 0.5*float(mod(i, 2))*float(n-1)
        end do
        call sort(nn, a)
        write(name,'(a,i0)') 'sort_', n
        call wr(nu, name, a, nn)
      end do
      return
      end

      subroutine rk_tests(nu)
      real y(2), dydx(2), yout(2), yerr(2), yscal(2), v(10), x, h, hdid, hnext
      external dsys
      y(1) = 1.0
      y(2) = -0.5
      x = 0.3
      call dsys(x, y, dydx)
      call rkck(y, dydx, 2, x, 0.4, yout, yerr, dsys)
      v(1) = yout(1)
      v(2) = yout(2)
      v(3) = yerr(1)
      v(4) = yerr(2)
      call wr(nu, 'rkck', v, 4)
      do k = 1, 3
        y(1) = 1.0
        y(2) = -0.5
        call dsys(x, y, dydx)
        do i = 1, 2
          yscal(i) = abs(y(i)) + abs(0.4*dydx(i)) + 1.0e-30
        end do
        if (k == 1) eps = 1.0e-2
        if (k == 2) eps = 1.0e-6
        if (k == 3) eps = 1.0e-12
        call rkqs(y, dydx, 2, x, 0.4, eps, yscal, hdid, hnext, dsys)
        v(1) = y(1)
        v(2) = y(2)
        v(3) = x
        v(4) = hdid
        v(5) = hnext
        call wr(nu, 'rkqs_'//char(48+k), v, 5)
        x = 0.3
      end do
      return
      end

      subroutine run_q(nu, f1, f2)
      character f1*(*), f2*(*)
      real q, v(20), fr(8)
      data fr /0.0, 0.05, 0.5, 1.0, 1.5, 3.0, 9.0, 40.0/
      include 'bt12osc.fi'
      include 'smsim.fi'
      amag = 5.0
      call get_params(f1, .true.)
      do i = 1, 8
        v(i) = q(fr(i))
      end do
      call wr(nu, 'q_first_file', v, 8)
      call get_params(f2, .true.)
      do i = 1, 8
        v(i) = q(fr(i))
      end do
      call wr(nu, 'q_second_file', v, 8)
      return
      end

      subroutine run_stress(nu, f1, f2)
      character f1*(*), f2*(*)
      real v(8)
      include 'bt12osc.fi'
      include 'smsim.fi'
      amag = 5.0
      if (len_trim(f1) > 0) then
        call get_params(f1, .true.)
        call spect_scale()
        v(1) = stress
        v(2) = fa
        v(3) = fb
        v(4) = am0
        call wr(nu, 'valid', v, 4)
      end if
      call get_params(f2, .true.)
      do im = 1, 3
        amag = 4.0 + float(im)
        call spect_scale()
        v(1) = stress
        v(2) = fa
        v(3) = fb
        v(4) = am0
        v(5) = float(istress_model)
        call wr(nu, 'nobranch', v, 5)
      end do
      return
      end

      subroutine run_smc(nu)
      real y(40), yin(40), rh(50), rhin(50), v(60)
      integer ih(48), ihin(48)
      character ch(11)*80, chin(11)*80, comm(5)*80, commin(5)*80, name*40
      character fstd*80, fhigh*80
      do i = 1, 40
        y(i) = 0.013*float(i) - 0.2 + 0.05*float(mod(i,5))
      end do
      y(7) = 3.0e-10
      y(30) = -0.9
      do k = 1, 2
        do i = 1, 11
          ch(i) = '*'
        end do
        do i = 1, 48
          ih(i) = -32768
        end do
        do i = 1, 50
          rh(i) = 1.7e+38
        end do
        ih(16) = 3
        ih(17) = 40
        rh(2) = 100.0
        rh(3) = 34.0
        rh(4) = -118.0
        rh(11) = 34.5
        rh(12) = -117.5
        comm(1) = '|'
        comm(2) = '| comment two'
        comm(3) = '|'
        if (k == 1) then
          fstd = '../data/closeout_smc_eq_std.smc'
          call SMCWrite(trim(fstd), 'standard', y, ch, 1, ih, rh, comm)
        else
          fhigh = '../data/closeout_smc_eq_high.smc'
          call SMCWrite(trim(fhigh), 'HIGH', y, ch, 3, ih, rh, comm)
        end if
        v(1) = rh(17)
        v(2) = rh(29)
        v(3) = rh(30)
        v(4) = rh(31)
        v(5) = rh(32)
        v(6) = float(ih(47))
        call wr(nu, 'headers_after_write_'//char(48+k), v, 6)
      end do
! SMCRead: skip and length combinations on the standard and HIGH files
      do k = 1, 8
        if (k <= 5) then
          fstd = '../data/closeout_smc_eq_std.smc'
        else
          fstd = '../data/closeout_smc_eq_high.smc'
        end if
        tskip = 0.0
        tlen = -1.0
        if (k == 2 .or. k == 6) then
          tskip = 0.05
          tlen = 0.10
        else if (k == 3) then
          tlen = 0.0
        else if (k == 4) then
          tskip = 0.1
          tlen = 10.0
        else if (k == 5) then
          tskip = 0.255
          tlen = 0.105
        else if (k == 7) then
          tlen = 1.0
        else if (k == 8) then
          tskip = 0.38
        end if
        do i = 1, 40
          yin(i) = -777.0
        end do
        call SMCRead(trim(fstd), tskip, tlen, yin, chin, ihin, rhin, commin)
        v(1) = float(ihin(16))
        v(2) = float(ihin(17))
        v(3) = float(ihin(47))
        v(4) = rhin(2)
        v(5) = rhin(17)
        v(6) = rhin(29)
        v(7) = rhin(30)
        write(name,'(a,i0)') 'smcread_heads_', k
        call wr(nu, name, v, 7)
        write(name,'(a,i0)') 'smcread_y_', k
        call wr(nu, name, yin, 40)
        write(nu,'(a,i0,a,a)') 'smcread_text7_', k, ' ', chin(7)(34:50)
        write(nu,'(a,i0,a,a)') 'smcread_comment2_', k, ' ', commin(2)(1:13)
      end do
      return
      end

      subroutine run_rng(nu)
      real ran1, gasdev, v(30)
      integer iseeds(4)
      character name*20
      data iseeds /-1234567890, -2147483647, -5, -987654321/
      do k = 1, 4
        iseed = iseeds(k)
        do i = 1, 30
          v(i) = ran1(iseed)
        end do
        write(name,'(a,i0)') 'ran1_', k
        call wr(nu, name, v, 30)
        iseed = iseeds(k)
        do i = 1, 30
          v(i) = gasdev(iseed)
        end do
        write(name,'(a,i0)') 'gasdev_', k
        call wr(nu, name, v, 30)
      end do
      return
      end

! The two screen warnings of get_motion for a negative arg1 or arg2: the same write statements as in
! smsim_subs_for_rv_programs.for (lines 253 and 269), with the values that the Python test passes.
      subroutine run_argwarn()
      arg1 = -0.21
      write(*,'(a,1x,1p,e10.3,a)')
     :   ' !!! arg1 in deltay calc = ', arg1,
     :   '; .lt. 0, so setting = 0.0'
      arg2 = -3.0
      write(*,'(a,1x,1p,e10.3,a)')
     :   ' !!! arg2 in eps_rv calc = ', arg2,
     :   '; .lt. 0, so setting = 0.0'
      return
      end

      subroutine run_fas(nu, f1)
      character f1*(*)
      real fas(12), fr(12), rmod_calc
      include 'bt12osc.fi'
      include 'smsim.fi'
      call get_params(f1, .true.)
      do i = 1, 12
        fr(i) = 0.1*(1.8**float(i-1))
      end do
      do im = 1, 2
        amag = 4.5 + 2.0*float(im-1)
        r = 15.0 + 60.0*float(im-1)
        rmod = rmod_calc(r, amag, iflag_f_ff, nlines_f_ff,
     :     c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :     c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :     c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
        iaorins = 1
        idva = 2
        call SMSIMFAS(fas, fr, 12)
        call wr(nu, 'smsimfas_'//char(48+im), fas, 12)
      end do
      return
      end

      subroutine run_i5(nu, f1)
      character f1*(*)
      real v(20), rmod_calc, spect_amp, fr(10)
      data fr /0.05, 0.1, 0.3, 0.75, 1.0, 1.7, 3.0, 5.0, 10.0, 20.0/
      include 'bt12osc.fi'
      include 'smsim.fi'
      call get_params(f1, .true.)
      amag = 6.0
      r = 20.0
      rmod = rmod_calc(r, amag, iflag_f_ff, nlines_f_ff,
     :   c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :   c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :   c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
      call spect_scale()
      call const_am0_gsprd()
      do iao = 1, 5, 4
        iaorins = iao
        idva = 2
        do i = 1, 10
          v(i) = spect_amp(fr(i))
        end do
        call wr(nu, 'amp_iaorins_'//char(48+iao), v, 10)
      end do
      return
      end

      subroutine run_gsprd(nu, f1)
      character f1*(*)
      real v(12), rmod_calc, spect_amp
      include 'bt12osc.fi'
      include 'smsim.fi'
      call get_params(f1, .true.)
      iaorins = 1
      idva = 2
      do im = 1, 3
        amag = 4.0 + float(im)
        r = 20.0
        rmod = rmod_calc(r, amag, iflag_f_ff, nlines_f_ff,
     :     c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :     c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :     c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
        call spect_scale()
        call const_am0_gsprd()
        v(1) = const
        v(2) = freq_indep_factor
        v(3) = r_ref
        v(4) = r1_dmb_gsprd
        v(5) = spect_amp(1.0)
        v(6) = spect_amp(5.0)
        v(7) = r_ref
        v(8) = r1_dmb_gsprd
        call wr(nu, 'gsprd_run', v, 8)
      end do
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
