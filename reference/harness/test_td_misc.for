! Driver for the small time-domain routines (no params file needed). Writes ../data/td_misc.txt
! ("name value(s)" lines, es17.9e3) and two smc files ../data/td_smc_std.smc, td_smc_high.smc.
!   wind_box, wind_exp                       on grids of index/time and shape parameters
!   mnmax, mnmaxidx, rmvtrend, dcdt          on a synthetic accelerogram y (2000 points, dt = 0.01)
!   acc2vd, accsqint, locate                 with and without trend removal; initial vel, dis
!   rdrvaa, rd_calc, rs_calc (icmpmx)        at 8 periods, damping 0 and 0.05, zero and nonzero v0, d0
!   avg_std, sort2                           on 20 and 50 values
!   SMCWrite                                 standard and HIGH precision
      program test_td_misc
      parameter (npts=2000, nper=8)
      real y(npts), y2(npts), vel(npts), dis(npts), asq(npts)
      real w(300), tt(80), v(10), per(nper), dat(20), arr(50), brr(50)
      real int_head_dummy
      logical newmr
      integer ntap(3), iseed
      real eps(3), eta(3)
      character name*40
      data ntap /0, 20, 51/
      data eps /0.2, 0.1, 0.05/
      data eta /0.05, 0.01, 0.1/
      data per /0.02, 0.05, 0.09, 0.12, 0.5, 1.0, 5.0, 20.0/
      open(unit=20, file='../data/td_misc.txt', status='replace')

! ---- windows
      do k = 1, 3
        do i = 1, 230
          w(i) = wind_box(i, 10, 210, ntap(k))
        end do
        write(name,'(a,i0)') 'wbox_', k
        call wr(20, name, w, 230)
      end do
      do k = 1, 3
        newmr = .true.
        do i = 1, 80
          t = -0.5 + 0.0625*float(i-1)
          tt(i) = wind_exp(t, 2.0, eps(k), eta(k), newmr)
        end do
        write(name,'(a,i0)') 'wexp_', k
        call wr(20, name, tt, 80)
      end do

! ---- synthetic accelerogram
      iseed = -31
      dt = 0.01
      do i = 1, npts
        y(i) = 100.0*sin(0.37*float(i))*exp(-0.002*float(i))
     :       + 30.0*(ran1(iseed) - 0.5) + 0.01*float(i)
      end do
      call wr(20, 'y', y, npts)
      call mnmax(y, 1, npts, 1, amin, amax)
      call mnmaxidx(y, 1, npts, 1, bmin, bmax, imin, imax)
      v(1) = amin
      v(2) = amax
      v(3) = bmin
      v(4) = bmax
      v(5) = float(imin)
      v(6) = float(imax)
      call wr(20, 'mnmax', v, 6)

      do i = 1, npts
        y2(i) = y(i)
      end do
      call rmvtrend(y2, npts)
      call wr(20, 'rmvtrend', y2, npts)
      do i = 1, npts
        y2(i) = y(i)
      end do
      call dcdt(y2, dt, npts, 1, npts, .false., .true.)
      call wr(20, 'dcdt_trend', y2, npts)

      do k = 0, 1
        do i = 1, npts
          y2(i) = y(i)
        end do
        call acc2vd(y2, npts, dt, k.eq.1, 0.3, -0.2, vel, dis)
        write(name,'(a,i0)') 'acc2vd_acc_', k
        call wr(20, name, y2, npts)
        write(name,'(a,i0)') 'acc2vd_vel_', k
        call wr(20, name, vel, npts)
        write(name,'(a,i0)') 'acc2vd_dis_', k
        call wr(20, name, dis, npts)
      end do
      do k = 0, 1
        do i = 1, npts
          y2(i) = y(i)
        end do
        call accsqint(y2, npts, dt, k.eq.1, asq)
        write(name,'(a,i0)') 'accsqint_', k
        call wr(20, name, asq, npts)
        write(name,'(a,i0)') 'accsqint_acc_', k
        call wr(20, name, y2, npts)
        amx = asq(npts)
        call locate(asq, npts, 0.05*amx, j05)
        call locate(asq, npts, 0.75*amx, j75)
        call locate(asq, npts, 0.95*amx, j95)
        v(1) = float(j05)
        v(2) = float(j75)
        v(3) = float(j95)
        write(name,'(a,i0)') 'locate_', k
        call wr(20, name, v, 3)
      end do

! ---- oscillator response
      do idmp = 1, 2
        damp = 0.0
        if (idmp .eq. 2) damp = 0.05
        do ic = 1, 2
          d0 = 0.0
          v0 = 0.0
          if (ic .eq. 2) then
            d0 = 0.01
            v0 = 0.02
          end if
          do ip = 1, nper
            omega = 6.2831853/per(ip)
            call rdrvaa(y, npts, omega, damp, dt, rd, rv, aa, d0, v0)
            v(1) = omega
            v(2) = rd
            v(3) = rv
            v(4) = aa
            call rd_calc(y, npts, omega, damp, dt, rd2, d0, v0)
            v(5) = rd2
            call rs_calc(y, npts, omega, damp, dt, v0, d0, .false.,
     :                   rd, rv, aa)
            v(6) = rd
            v(7) = rv
            v(8) = aa
            call rs_calc(y, npts, omega, damp, dt, v0, d0, .true.,
     :                   rd, rv, aa)
            v(9) = rd
            v(10) = aa
            write(name,'(a,i0,a,i0,a,i0)') 'osc_', idmp, '_', ic,
     :        '_', ip
            call wr(20, name, v, 10)
          end do
        end do
      end do

! ---- statistics
      iseed = -5
      do i = 1, 20
        dat(i) = 10.0**(1.0 + 2.0*ran1(iseed))
      end do
      call wr(20, 'avgstd_data', dat, 20)
      call avg_std(dat, 20, avg, std, 1)
      v(1) = avg
      v(2) = std
      call avg_std(dat, 20, avg, std, 2)
      v(3) = avg
      v(4) = std
      call avg_std(dat, 1, avg, std, 1)
      v(5) = avg
      v(6) = std
      call wr(20, 'avgstd', v, 6)
      do i = 1, 50
        arr(i) = 100.0*ran1(iseed)
        brr(i) = float(i)
      end do
      call wr(20, 'sort2_in', arr, 50)
      call sort2(50, arr, brr)
      call wr(20, 'sort2_arr', arr, 50)
      call wr(20, 'sort2_brr', brr, 50)

! ---- smc files
      do i = 1, npts
        y2(i) = y(i)
      end do
      y2(10) = 5.0e-10
      y2(11) = -3.0e-12
      y2(12) = 0.0
      call write_one('../data/td_smc_std.smc', 'standard', y2, 1)
      do i = 1, npts
        y2(i) = -1.0e-3*y(i)
      end do
      y2(10) = 5.0e-10
      call write_one('../data/td_smc_high.smc', 'HIGH', y2, 2)
      close(20)
      stop
      end

      subroutine write_one(fn, prec, y, itype)
      character fn*(*), prec*(*), char_head(11)*80, comments(30)*80
      character f*200, p*20
      integer int_head(48)
      real real_head(50), y(*)
      do i = 1, 48
        int_head(i) = -32768
      end do
      do i = 1, 50
        real_head(i) = 1.7e+38
      end do
      do i = 1, 11
        char_head(i) = '*'
      end do
      int_head(17) = 2000
      real_head(2) = 1.0d0/dble(0.01)
      comments(1) = '|'
      comments(2) = '| test comment line'
      comments(3) = '|'
      int_head(16) = 3
      f = fn
      call trim_c(f, nc)
      p = prec
      call SMCWrite(f(1:nc), p, y, char_head, itype, int_head, real_head,
     :              comments)
      return
      end

      subroutine wr(nu, name, a, n)
      character name*(*)
      real a(*)
      write(nu,'(a,1x,*(es17.9e3,1x))') trim(name), (a(i), i=1,n)
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
