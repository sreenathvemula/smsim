! Driver for the routines of exsim_dmb_included_subprograms.for that the diff shows identical to ff_subprograms.for or
! to the SMSIM sources (made by make_exsim_same.py from test_exsim_same.for and part_exsim_same_extra.for).
! Usage: test_exsim_same.exe <case>; one process per case (run_exsim_same.sh); numbers to ../../data/exsim/same_<case>.txt.
!   main  locate, locate_d, zbrent, find_h, km2deg_f, deg2km_f, yintrf, gsprd_f
!   d3df  dist_3df;  zb_iter, zb_stop  zbrent messages;  findh_nan  find_h with NaN
!   extra trim_c, upstr, skip, skipcmnt, get_lun, ran1, gasdev, avg_std, time_diff, buttrlcf
      program test_exsim_same
      character c*30, fn*80
      call get_command_argument(1, c)
      fn = '../../data/exsim/same_' // trim(c) // '.txt'
      open(40,file=trim(fn),status='replace')
      select case (trim(c))
      case ('main')
        call t_locate
        call t_zbrent
        call t_find_h
        call t_km2deg
        call t_deg2km
        call t_yintrf
        call t_gsprd
      case ('extra')
        call t_extra
      case ('d3df')
        call t_dist_3df
      case ('zb_iter')
        call t_zb_iter
      case ('zb_stop')
        call t_zb_stop
      case ('findh_nan')
        call t_findh_nan
      end select
      close(40)
      stop
      end

! ---- helper: one line "tag v1 v2 ..." with REAL values
      subroutine wr(tag, v, n)
      character tag*(*)
      real v(*)
      write(40,'(a,100(1x,es17.9e3))') tag, (v(i), i = 1, n)
      return
      end
      subroutine t_locate
      real xa(6), xd(6), xs(7), x, xg(15)
      double precision da(6), dd(6), dx, dg(15)
      integer j
      data xa /1.0, 2.0, 4.0, 8.0, 16.0, 32.0/
      data xd /32.0, 16.0, 8.0, 4.0, 2.0, 1.0/
      data xs /0.5, 1.5, 1.5, 2.5, 100.0, 200.0, 1.0e6/
      data xg /0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 8.0, 10.0, 16.0,
     :         20.0, 31.9, 32.0, 40.0, 0.0/
      data da /1.0d0, 2.0d0, 4.0d0, 8.0d0, 16.0d0, 32.0d0/
      data dd /32.0d0, 16.0d0, 8.0d0, 4.0d0, 2.0d0, 1.0d0/
      data dg /0.5d0, 1.0d0, 1.5d0, 2.0d0, 3.0d0, 4.0d0, 5.0d0, 8.0d0,
     :   10.0d0, 16.0d0, 20.0d0, 31.9d0, 32.0d0, 40.0d0, 0.1d0/
      do i = 1, 15
        x = xg(i)
        call locate(xa, 6, x, j)
        write(40,'(a,1x,es17.9e3,1x,i4)') 'LOCA', x, j
        call locate(xd, 6, x, j)
        write(40,'(a,1x,es17.9e3,1x,i4)') 'LOCD', x, j
        call locate(xs, 7, x, j)
        write(40,'(a,1x,es17.9e3,1x,i4)') 'LOCS', x, j
        dx = dg(i)
        call locate_d(da, 6, dx, j)
        write(40,'(a,1x,es24.16e3,1x,i4)') 'LDA', dx, j
        call locate_d(dd, 6, dx, j)
        write(40,'(a,1x,es24.16e3,1x,i4)') 'LDD', dx, j
      end do
      return
      end

      subroutine t_zbrent
      external f1, f2, f3, f4, f5, f6, f7, f8
      real tols(4), r, x1, x2
      data tols /0.1, 0.001, 1.0e-6, 1.0e-8/
      do k = 1, 4
        tol = tols(k)
        r = zbrent(f1, 1.0, 2.0, tol)
        write(40,'(a,i2,1x,es17.9e3)') 'ZB1', k, r
        r = zbrent(f2, 0.0, 3.0, tol)
        write(40,'(a,i2,1x,es17.9e3)') 'ZB2', k, r
        r = zbrent(f3, 1.0, 5.0, tol)
        write(40,'(a,i2,1x,es17.9e3)') 'ZB3', k, r
        r = zbrent(f4, 0.5, 10.0, tol)
        write(40,'(a,i2,1x,es17.9e3)') 'ZB4', k, r
        r = zbrent(f5, 0.0, 4.0, tol)
        write(40,'(a,i2,1x,es17.9e3)') 'ZB5', k, r
        r = zbrent(f6, -1.0, 1.0, tol)
        write(40,'(a,i2,1x,es17.9e3)') 'ZB6', k, r
        r = zbrent(f7, 0.1, 100.0, tol)
        write(40,'(a,i2,1x,es17.9e3)') 'ZB7', k, r
        r = zbrent(f8, -3.0, 4.5, tol)
        write(40,'(a,i2,1x,es17.9e3)') 'ZB8', k, r
        r = zbrent(f2, 3.0, 0.0, tol)
        write(40,'(a,i2,1x,es17.9e3)') 'ZB9', k, r
      end do
      return
      end
      function f1(x)
      f1 = x*x - 2.0
      end
      function f2(x)
      f2 = x*x*x - x - 1.0
      end
      function f3(x)
      f3 = x - 1.0
      end
      function f4(x)
      f4 = 1.0/x - 0.3
      end
      function f5(x)
      f5 = 5.0 - x*x*x
      end
      function f6(x)
      f6 = x*x*x*x*x - 3.0*x + 1.0
      end
      function f7(x)
      f7 = 50.0/(x + 1.0) - 7.0 + 0.01*x
      end
      function f8(x)
      f8 = (x - 1.0)*(x - 1.0)*(x - 1.0) - 0.5*x
      end
      subroutine t_find_h
      real rxs(5), rzs(5), h, v(2)
      data rxs /-3.0, 2.0, 5.0, 10.0, 14.0/
      data rzs /-2.0, 1.0, 3.0, 6.0, 9.0/
      do i = 1, 5
        do j = 1, 5
          call find_h(rxs(i), rzs(j), 1.0, 6.0, 2.0, 10.0, h, icase)
          write(40,'(a,2(1x,es17.9e3),1x,es17.9e3,1x,i3)') 'FINDH',
     :       rxs(i), rzs(j), h, icase
        end do
      end do
      return
      end

      subroutine t_findh_nan
      real h
      n1 = 1
      rnan = sqrt(-1.0*float(n1))
      h = -1.5
      icase = -3
      call find_h(rnan, 1.0, 1.0, 6.0, 2.0, 10.0, h, icase)
      write(40,'(a,1x,es17.9e3,1x,i3)') 'FINDHNAN', h, icase
      return
      end

      subroutine t_zb_iter
      external fsgn
      r = zbrent(fsgn, -0.7, 1.0, 0.0)
      write(40,'(a,1x,es17.9e3)') 'ZBITER', r
      return
      end
      function fsgn(x)
      if (x .gt. 0.0) then
        fsgn = 1.0
      else if (x .lt. 0.0) then
        fsgn = -1.0
      else
        fsgn = 0.0
      end if
      end

      subroutine t_zb_stop
      external f9
      r = zbrent(f9, 0.0, 1.0, 0.001)
      write(40,'(a,1x,es17.9e3)') 'ZBSTOP', r
      return
      end
      function f9(x)
      f9 = x*x + 1.0
      end

      subroutine t_dist_3df
      real rlat(4), rlon(4), strikes(4), dips(4), hs(2), offs(5)
      real w1s(2), kn(6), kref(2,2)
      real d_jb, az_jb, d_cd2f, az_cd2f, d_c, az_c, dsn, dse, rxn, ry0
      logical cart
      data rlat /34.0, 0.0, -20.0, 60.0/
      data rlon /-118.0, 0.0, 150.0, 10.0/
      data strikes /0.0, 45.0, 120.0, 300.0/
      data dips /90.0, 60.0, 30.0, 0.0/
      data hs /0.0, 5.0/
      data offs /-0.3, 0.0, 0.1, 0.2, 0.5/
      data w1s /0.0, 2.5/
      data kn /-15.0, -3.0, 0.0, 4.0, 12.0, 35.0/
      data kref /0.0, 0.0, 10.0, -20.0/
      n = 0
      cart = .false.
      do ir = 1, 4
       do is = 1, 4
        do id = 1, 4
         do ih = 1, 2
          do iw = 1, 2
           do ia = 1, 5
            do ib = 1, 5
              n = n + 1
              alat = rlat(ir) + offs(ia)
              alon = rlon(ir) + offs(ib)
              call dist_3df(cart, alat, alon, rlat(ir), rlon(ir),
     :          hs(ih), strikes(is), dips(id), w1s(iw), 9.0, 0.0, 29.4,
     :          3.0, d_jb, az_jb, rxn, ry0, d_cd2f, az_cd2f, d_c, az_c,
     :          dsn, dse, ic1, ic2, ic3)
              write(40,'(a,i6,10(1x,es17.9e3),3i3)') 'D3DG', n, d_jb,
     :          az_jb, d_cd2f, az_cd2f, d_c, az_c, dsn, dse, rxn, ry0,
     :          ic1, ic2, ic3
            end do
           end do
          end do
         end do
        end do
       end do
      end do
      n = 0
      cart = .true.
      do ir = 1, 2
       do is = 1, 4
        do id = 1, 4
         do ih = 1, 2
          do iw = 1, 2
           do ia = 1, 6
            do ib = 1, 6
              n = n + 1
              call dist_3df(cart, kref(1,ir)+kn(ia), kref(2,ir)+kn(ib),
     :          kref(1,ir), kref(2,ir),
     :          hs(ih), strikes(is), dips(id), w1s(iw), 9.0, 0.0, 29.4,
     :          3.0, d_jb, az_jb, rxn, ry0, d_cd2f, az_cd2f, d_c, az_c,
     :          dsn, dse, ic1, ic2, ic3)
              write(40,'(a,i6,10(1x,es17.9e3),3i3)') 'D3DC', n, d_jb,
     :          az_jb, d_cd2f, az_cd2f, d_c, az_c, dsn, dse, rxn, ry0,
     :          ic1, ic2, ic3
            end do
           end do
          end do
         end do
        end do
       end do
      end do
      return
      end

      subroutine t_km2deg
      real vns(4), ves(4), lats(7), lons(3), vlat, vlon
      data vns /-50.0, 0.0, 12.5, 300.0/
      data ves /-80.0, 0.0, 7.5, 250.0/
      data lats /0.0, 0.5, 14.7, 34.0, 69.99, 70.0, 45.0/
      data lons /-118.0, 0.0, 150.25/
      do i = 1, 4
        do j = 1, 4
          do k = 1, 7
            do l = 1, 3
              call km2deg_f(vns(i), ves(j), lats(k), lons(l), vlat, vlon)
              write(40,'(a,2(1x,es17.9e3))') 'K2D', vlat, vlon
            end do
          end do
        end do
      end do
      return
      end

      subroutine t_deg2km
      real lats(8), offs(4)
      data lats /-60.5, -1.0, 0.0, 0.3, 34.0, 45.5, 70.0, 69.5/
      data offs /-2.0, 0.0, 0.7, 5.0/
      do k = 1, 8
        do i = 1, 4
          do j = 1, 4
            call deg2km_f(lats(k)+offs(i), 10.0+offs(j), lats(k), 10.0,
     :                    dn, de)
            write(40,'(a,2(1x,es17.9e3))') 'D2K', dn, de
          end do
        end do
      end do
      return
      end

      subroutine t_yintrf
      real xa(4), ya(4), xd(4), yd(4), xg(11), y1, y2
      data xa /1.0, 2.0, 4.0, 8.0/
      data ya /10.0, 20.0, 15.0, 5.0/
      data xd /8.0, 4.0, 2.0, 1.0/
      data yd /5.0, 15.0, 20.0, 10.0/
      data xg /0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 9.0, 3.3, 7.77/
      do i = 1, 11
        y1 = yintrf(xg(i), xa, ya, 4)
        y2 = yintrf(xg(i), xd, yd, 4)
        write(40,'(a,3(1x,es17.9e3))') 'YINT', xg(i), y1, y2
      end do
      return
      end

      subroutine t_gsprd
      real rlow(10), a_s(10), b_s(10), m_s(10), rg(14), mags(3), dummy
      real r, g1, g2, g3
      integer nsegs(4), nseg, ic, im, i
      real rl(10,4), aa(10,4), bb(10,4), mm(10,4)
      data nsegs /3, 1, 2, 10/
      data rl /1.0, 70.0, 140.0, 7*0.0,
     :         1.0, 9*0.0,
     :         1.0, 50.0, 8*0.0,
     :         1.0, 5.0, 12.0, 30.0, 60.0, 90.0, 140.0, 200.0, 400.0,
     :         800.0/
      data aa /-1.3, 0.2, -0.5, 7*0.0,
     :         -1.0, 9*0.0,
     :         -1.1, -0.5, 8*0.0,
     :         -1.0, -0.8, -0.5, 0.1, 0.3, -0.2, -1.0, -1.4, -0.3, 0.0/
      data bb /0.0, 0.0, 0.0, 7*0.0,
     :         0.1, 9*0.0,
     :         0.05, 0.05, 8*0.0,
     :         0.0, 0.01, 0.0, 0.02, 0.0, 0.03, 0.0, 0.0, 0.01, 0.0/
      data mm /6.5, 6.5, 6.5, 7*6.5,
     :         6.0, 9*6.0,
     :         6.5, 6.5, 8*6.5,
     :         6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0, 6.0/
      data rg /0.1, 0.5, 1.0, 1.5, 4.0, 10.0, 50.0, 69.9, 70.0, 100.0,
     :         139.99, 140.0, 300.0, 1000.0/
      data mags /5.0, 6.5, 7.5/
      do ic = 1, 4
        nseg = nsegs(ic)
        do i = 1, 10
          rlow(i) = rl(i,ic)
          a_s(i) = aa(i,ic)
          b_s(i) = bb(i,ic)
          m_s(i) = mm(i,ic)
        end do
        do im = 1, 3
          dummy = gsprd_f_setup(1.0, nseg, rlow, a_s, b_s, m_s,
     :                          mags(im))
          do i = 1, 14
            r = rg(i)
            g1 = gsprd_f(r)
            write(40,'(a,2i2,2(1x,es17.9e3))') 'GSPRD', ic, im, r, g1
          end do
          dummy = gsprd_f_deallocate()
        end do
      end do
c  r_ref other than 1
      rlow(1) = 2.0
      rlow(2) = 40.0
      a_s(1) = -1.2
      a_s(2) = 0.1
      b_s(1) = 0.0
      b_s(2) = 0.0
      m_s(1) = 6.0
      m_s(2) = 6.0
      dummy = gsprd_f_setup(2.0, 2, rlow, a_s, b_s, m_s, 6.0)
      do i = 1, 14
        write(40,'(a,2(1x,es17.9e3))') 'GSPRDR', rg(i), gsprd_f(rg(i))
      end do
      dummy = gsprd_f_deallocate()
      return
      end

! ---------------------------------------------------------------- new sections of test_exsim_same.for (case 'extra')
! trim_c, upstr, skip, skipcmnt, get_lun, ran1, gasdev, avg_std, time_diff, buttrlcf of
! exsim_dmb_included_subprograms.for. Output lines on unit 40, "TAG values".
      subroutine t_extra
      call t_trim
      call t_skip
      call t_lun
      call t_ran
      call t_avgstd
      call t_timediff
      call t_butt
      return
      end

      subroutine t_trim
      character s*40, u*40
      character tab
      tab = char(9)
      do k = 1, 14
        s = ' '
        if (k == 1) s = ' abc '
        if (k == 2) s = 'abc'
        if (k == 3) s = '   leading'
        if (k == 4) s = 'trailing   '
        if (k == 5) s = '  both  ends  '
        if (k == 6) s = tab//'tab lead'
        if (k == 7) s = 'tab trail'//tab
        if (k == 8) s = 'x'
        if (k == 9) s = ' '
        if (k == 10) s = 'a  b   c'
        if (k == 11) s = 'a'//tab//'b'
        if (k == 12) s = '1234567890123456789012345678901234567890'
        if (k == 13) s = '  ' // '123456789012345678901234567890123456'
        if (k == 14) s = tab//' mix'//tab//' of '//tab//'tabs '
        call trim_c(s, nchar)
        write(40,'(a,1x,i3,1x,"|",a,"|")') 'TRIM', nchar, s
      end do
      do k = 1, 4
        u = ' '
        if (k == 1) u = 'MiXed Case 123 [ ] { } ~ `'
        if (k == 2) u = 'abcxyz ABCXYZ @ ' // char(96) // ' ' // char(123)
        if (k == 3) u = 'already UPPER'
        if (k == 4) u = 'z{|}~ a@[]^_'
        call upstr(u)
        write(40,'(a,1x,"|",a,"|")') 'UP', u
      end do
      return
      end

      subroutine t_skip
      character buf*80, cm(50)*80
      integer nc
      open(41, file='../../data/exsim/exsim_same_scratch.txt', status='replace')
      write(41,'(a)') '! comment 1'
      write(41,'(a)') '! comment 2'
      write(41,'(a)') '  | bar comment'
      write(41,'(a)') 'data line A'
      write(41,'(a)') '!c after'
      write(41,'(a)') 'data line B'
      write(41,'(a)') 'plain line'
      write(41,'(a)') 'plain line 2'
      write(41,'(a)') '! trailing c1'
      write(41,'(a)') '   ! trailing c2'
      close(41)
      open(41, file='../../data/exsim/exsim_same_scratch.txt', status='old')
      call skipcmnt(41, cm, nc)
      call wcm(1, nc, cm)
      read(41,'(a)') buf
      write(40,'(a,1x,"|",a,"|")') 'LINE', trim(buf)
      call skipcmnt(41, cm, nc)
      call wcm(2, nc, cm)
      read(41,'(a)') buf
      write(40,'(a,1x,"|",a,"|")') 'LINE', trim(buf)
      call skip(41, -3)
      call skip(41, 0)
      call skip(41, 1)
      read(41,'(a)') buf
      write(40,'(a,1x,"|",a,"|")') 'LINE', trim(buf)
      call skipcmnt(41, cm, nc)
      call wcm(3, nc, cm)
      close(41)
      open(41, file='../../data/exsim/exsim_same_scratch.txt', status='replace')
      write(41,'(a)') 'not a comment'
      write(41,'(a)') '! c'
      write(41,'(a)') 'data'
      close(41)
      open(41, file='../../data/exsim/exsim_same_scratch.txt', status='old')
      call skipcmnt(41, cm, nc)
      call wcm(4, nc, cm)
      read(41,'(a)') buf
      write(40,'(a,1x,"|",a,"|")') 'LINE', trim(buf)
      close(41)
      return
      end
      subroutine wcm(k, nc, cm)
      character cm(*)*80
      integer k, nc
      write(40,'(a,1x,i2,1x,i3)') 'SKCMNT', k, nc
      do i = 1, nc
        write(40,'(a,1x,i2,1x,"|",a,"|")') 'CM', i, trim(cm(i))
      end do
      return
      end

      subroutine t_lun
      integer lun
      call get_lun(lun)
      write(40,'(a,1x,i3,1x,i3)') 'LUN', 0, lun
      do k = 99, 10, -1
        if (k /= 40) then
          open(k, status='scratch')
          call get_lun(lun)
          write(40,'(a,1x,i3,1x,i3)') 'LUN', k, lun
        end if
      end do
      do k = 99, 10, -1
        if (k /= 40) close(k)
      end do
      call get_lun(lun)
      write(40,'(a,1x,i3,1x,i3)') 'LUN', -1, lun
      return
      end

      subroutine t_ran
      integer iseed, seeds(6)
      real x
      data seeds /1, 309, 12345, 2147483646, 0, -77/
      do is = 1, 6
        iseed = -iabs(seeds(is))
        if (seeds(is) < 0) iseed = seeds(is)
        do k = 1, 300
          x = ran1(iseed)
          write(40,'(a,1x,i11,1x,i4,1x,es17.9e3)') 'RAN', seeds(is), k, x
        end do
        write(40,'(a,1x,i11,1x,i12)') 'RANST', seeds(is), iseed
        iseed = -iabs(seeds(is))
        if (seeds(is) < 0) iseed = seeds(is)
        do k = 1, 301
          x = gasdev(iseed)
          write(40,'(a,1x,i11,1x,i4,1x,es17.9e3)') 'GAS', seeds(is),
     :       k, x
        end do
        write(40,'(a,1x,i11,1x,i12)') 'GASST', seeds(is), iseed
        x = ran1(iseed)
        write(40,'(a,1x,i11,1x,es17.9e3)') 'GASRAN', seeds(is), x
        x = gasdev(iseed)
        write(40,'(a,1x,i11,1x,es17.9e3)') 'GASGAS', seeds(is), x
      end do
      return
      end

      subroutine t_avgstd
      real d(60), avg, std
      do ic = 1, 6
        if (ic == 1) n = 1
        if (ic == 2) n = 2
        if (ic == 3) n = 5
        if (ic == 4) n = 17
        if (ic == 5) n = 60
        if (ic == 6) n = 3
        do i = 1, n
          d(i) = 1.5 + 2.0*sin(0.7*real(i*ic)) + 0.03*real(i)
          if (ic == 6) d(i) = 1.0e-3*10.0**(real(i))
          if (d(i) <= 0.0) d(i) = 0.01*real(i)
        end do
        do it = 1, 2
          call avg_std(d, n, avg, std, it)
          write(40,'(a,i2,1x,i3,2(1x,es17.9e3),1x,es17.9e3)') 'AVGSTD',
     :       ic, n, d(1), avg, std
        end do
      end do
      return
      end

      subroutine t_timediff
      character a*10, b*10
      real e
      do k = 1, 7
        if (k == 1) a = '000000.000'
        if (k == 2) a = '091507.250'
        if (k == 3) a = '235959.999'
        if (k == 4) a = '120000.000'
        if (k == 5) a = '115959.500'
        if (k == 6) a = '010203.456'
        if (k == 7) a = '000001.001'
        if (k == 1) b = '000000.000'
        if (k == 2) b = '091623.875'
        if (k == 3) b = '235959.999'
        if (k == 4) b = '120001.002'
        if (k == 5) b = '120000.250'
        if (k == 6) b = '231111.111'
        if (k == 7) b = '000000.500'
        call time_diff(a, b, e)
        write(40,'(a,1x,a,1x,a,1x,es17.9e3)') 'TD', a, b, e
      end do
      return
      end

      subroutine t_butt
      real fcv(4), fv(24), b
      integer nov(4)
      data fcv /0.0, 0.05, 0.5, 2.0/
      data nov /1, 2, 4, 8/
      do k = 1, 24
        fv(k) = 0.0
        if (k > 1) fv(k) = 0.01*(10000.0**(real(k-2)/22.0))
      end do
      fv(24) = 2.0
      do ic = 1, 4
        do io = 1, 4
          do k = 1, 24
            b = buttrlcf(fv(k), fcv(ic), nov(io))
            write(40,'(a,i2,1x,i2,2(1x,es17.9e3))') 'BUTT', ic, nov(io),
     :         fv(k), b
          end do
        end do
      end do
      return
      end

      include 'exsim_dmb_included_subprograms.for'
