! Driver for the subprograms of reff.for and reff_included_subprograms.for. The program part of
! reff.for is removed by build_standalone.sh (build/reff_subprograms_only.for is the original from
! the first subroutine on), so that the subroutines can be called directly.
! Output: ../data/reff_subs.txt, lines "TAG values". Inputs: ../data/standalone_str_cases.txt,
! standalone_sk*.txt, reff_cases.list and reff_runs/c_*.ctl.
      program test_reff_subs
      open(40,file='../data/reff_subs.txt',status='replace')
      call t_locate
      call t_zbrent
      call t_find_h
      call t_dist_3df
      call t_km2deg
      call t_deg2km
      call t_yintrf
      call t_q_f
      call t_gsprd
      call t_zbrent_gsprd
      call t_fda
      call t_fsd
      call t_scd
      call t_gip
      call t_text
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
      n1 = 1
      rnan = sqrt(-1.0*float(n1))
      h = -1.5
      icase = -3
      call find_h(rnan, 1.0, 1.0, 6.0, 2.0, 10.0, h, icase)
      write(40,'(a,1x,es17.9e3,1x,i3)') 'FINDHNAN', h, icase
      return
      end

      subroutine t_dist_3df
      real rlat(4), rlon(4), strikes(4), dips(4), hs(2), offs(5)
      real d_jb, az_jb, d_cd2f, az_cd2f, d_c, az_c, dsn, dse
      data rlat /34.0, 0.0, -20.0, 60.0/
      data rlon /-118.0, 0.0, 150.0, 10.0/
      data strikes /0.0, 45.0, 120.0, 300.0/
      data dips /90.0, 60.0, 30.0, 0.0/
      data hs /0.0, 5.0/
      data offs /-0.3, 0.0, 0.1, 0.2, 0.5/
      n = 0
      do ir = 1, 4
        do is = 1, 4
          do id = 1, 4
            do ih = 1, 2
              do ia = 1, 5
                do ib = 1, 5
                  n = n + 1
                  alat = rlat(ir) + offs(ia)
                  alon = rlon(ir) + offs(ib)
                  call dist_3df(alat, alon, rlat(ir), rlon(ir), hs(ih),
     :              strikes(is), dips(id), 0.0, 9.0, 0.0, 29.4, 3.0,
     :              d_jb, az_jb, d_cd2f, az_cd2f, d_c, az_c, dsn, dse,
     :              ic1, ic2, ic3)
                  write(40,'(a,i6,8(1x,es17.9e3),3i3)') 'D3DF', n, d_jb,
     :              az_jb, d_cd2f, az_cd2f, d_c, az_c, dsn, dse,
     :              ic1, ic2, ic3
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

      subroutine t_q_f
      real cfg(9,4), fs(11), dummy, qv
      data cfg /1.0, 1000.0, 0.0, 1.4242, 1.4242, 1.0, 893.0, 0.32, 3.7,
     :          1.0, 600.0, 0.4, 2.0, 6.0, 3.0, 200.0, 0.8, 3.5,
     :          1.0, 1000.0, 0.0, 3.0, 3.0, 3.0, 500.0, 0.5, 3.7,
     :          0.5, 200.0, 0.2, 1.0, 2.0, 10.0, 800.0, 0.9, 3.7/
      data fs /0.0, 0.1, 0.5, 1.0, 1.4242, 2.0, 3.0, 5.5, 6.0, 10.0,
     :         100.0/
      do k = 1, 4
        dummy = q_f_setup(cfg(1,k), cfg(2,k), cfg(3,k), cfg(4,k),
     :     cfg(5,k), cfg(6,k), cfg(7,k), cfg(8,k), cfg(9,k))
        do i = 1, 11
          qv = q_f(fs(i))
          write(40,'(a,i2,2(1x,es17.9e3))') 'QF', k, fs(i), qv
        end do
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
          dummy = gsprd_q_f_setup(1.0, nseg, rlow, a_s, b_s, m_s,
     :                          mags(im), 1000.0, 3.7, 10.0)
          dummy = gsprd_q_avg_f_setup(1.0, nseg, rlow, a_s, b_s, m_s,
     :                          mags(im), 893.0, 3.5, 2.5, 0.01)
          do i = 1, 14
            r = rg(i)
            g1 = gsprd_f(r)
            g2 = gsprd_q_f(r)
            g3 = gsprd_q_avg_f(r)
            write(40,'(a,2i2,4(1x,es17.9e3))') 'GSPRD', ic, im, r, g1,
     :         g2, g3
          end do
          dummy = gsprd_f_deallocate()
          dummy = gsprd_q_f_deallocate()
          dummy = gsprd_q_avg_f_deallocate()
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

      subroutine t_zbrent_gsprd
      external gsprd_q_avg_f
      real rlow(3), a_s(3), b_s(3), m_s(3), avgs(5), dummy, x1, x2, tol
      data rlow /1.0, 70.0, 140.0/
      data a_s /-1.3, 0.2, -0.5/
      data b_s /0.0, 0.0, 0.0/
      data m_s /6.5, 6.5, 6.5/
      data avgs /1.0e-3, 1.0e-2, 3.0e-2, 0.1, 0.5/
      x1 = 1.0
      x2 = 2000.0
      tol = 0.001
      do k = 1, 5
        dummy = gsprd_q_avg_f_setup(1.0, 3, rlow, a_s, b_s, m_s, 7.0,
     :                          893.0, 3.7, 10.0, avgs(k))
        reff = zbrent(gsprd_q_avg_f, x1, x2, tol)
        write(40,'(a,i2,2(1x,es17.9e3))') 'ZBG', k, avgs(k), reff
        dummy = gsprd_q_avg_f_deallocate()
      end do
      return
      end

      subroutine t_fda
      real fl(3), fo(3), sx(8), sy(8), epi, azi
      integer kf
      data fl /0.0, 34.0, -10.0/
      data fo /0.0, -118.0, 170.0/
      data sx /0.5, -0.5, 3.0, -3.0, 0.0, 0.0, 10.0, 0.25/
      data sy /0.5, 0.5, -3.0, -3.0, 0.7, -0.7, 0.0, -9.0/
      do kf = 1, 3
        do i = 1, 3
          do j = 1, 8
            if (kf .eq. 1) then
              sla = fl(i) + sx(j)
              slo = fo(i) + sy(j)
            else if (kf .eq. 2) then
              sla = 20.0*abs(sx(j)) + 1.0
              slo = 45.0*float(j)
            else
              sla = 20.0*sx(j)
              slo = 20.0*sy(j)
            end if
            call findDistanceAndAzimuth(fl(i), fo(i), sla, slo, epi,
     :                                  azi, kf)
            write(40,'(a,i2,2(1x,es17.9e3))') 'FDA', kf, epi, azi
          end do
        end do
c       a site that coincides with the fault origin
        call findDistanceAndAzimuth(fl(1), fo(1), fl(1), fo(1), epi,
     :                              azi, kf)
        write(40,'(a,i2,2(1x,es17.9e3))') 'FDA0', kf, epi, azi
      end do
      return
      end

      subroutine t_fsd
      real rs(2), hs(2), sts(2), f2s(3), dips(3), dls(2), dws(2)
      real d
      integer ii(3), jj(3)
      data rs /5.0, 30.0/
      data hs /0.0, 3.0/
      data sts /0.0, 30.0/
      data f2s /0.0, 45.0, 90.0/
      data dips /90.0, 45.0, 20.0/
      data dls /1.5, 2.0/
      data dws /1.5, 2.0/
      data ii /1, 2, 5/
      data jj /1, 3, 4/
      do ir = 1, 2
        do ih = 1, 2
          do is = 1, 2
            do jf = 1, 3
              do id = 1, 3
                do il = 1, 2
                  do kk = 1, 3
                    d = findSubfaultDistance(rs(ir), hs(ih), sts(is),
     :                  f2s(jf), dips(id), dls(il), dws(il), ii(kk),
     :                  jj(kk))
                    write(40,'(a,1x,es17.9e3)') 'FSD', d
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      return
      end

      subroutine t_scd
      real flat, flon, sx(6), sy(6), dlat, dlon
      integer kf
      data sx /0.3, -0.3, 10.0, 0.0, 100.0, 20.0/
      data sy /0.4, 0.4, 45.0, 90.0, 200.0, -30.0/
      do kf = 1, 3
        do i = 1, 3
          flat = 5.0 + 20.0*float(i)
          flon = -100.0 + 40.0*float(i)
          do j = 1, 6
            if (kf .eq. 1) then
              sla = flat + sx(j)
              slo = flon + sy(j)
            else if (kf .eq. 2) then
              sla = abs(sx(j))*10.0
              slo = abs(sy(j))*3.0
            else
              sla = sx(j)
              slo = sy(j)
            end if
            call site_coords_in_degrees(flat, flon, sla, slo, kf,
     :                                  dlat, dlon)
            write(40,'(a,i2,2(1x,es17.9e3))') 'SCD', kf, dlat, dlon
          end do
        end do
      end do
      return
      end

      subroutine t_gip
      dimension siteLocation(300,2)
      character fault_type*10, f_stem*120, name*40, fn*80, line*80
      real rlow(10), a_s(10), b_s(10), m_s(10)
      logical specify_length, specify_width, move_site
      open(21,file='../data/reff_cases.list',status='old')
 10   read(21,'(a)',end=99) line
      read(line,*) name, fn
      if (fn(1:2) .ne. 'ok') goto 10
      write(fn,'(a,a,a)') '../data/reff_runs/c_', trim(name), '.ctl'
      open(50,file=trim(fn),status='old')
      call getInputParameters(50,
     :            FaultStrike,FaultDip,h,
     :            FaultLat,FaultLon, move_site,
     :            siteLocation,numberOfSites,isitecoordflag,
     :            fault_type,
     :            FaultLength, FaultWidth,
     :            dl, dw, nl, nw, nsubs,
     :            specify_length, specify_width, stress_ref,
     :            amag, stress,
     :            fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q,
     :            fq,
     :            r_ref, nsprd_segs, rlow, a_s, b_s, m_s,
     :            f_stem)
      close(50)
      write(40,'(a,1x,a)') 'GIP', trim(name)
      call wr('GIP1', (/FaultStrike,FaultDip,h,FaultLat,FaultLon/), 5)
      call wr('GIP3', (/FaultLength,FaultWidth,dl,dw,stress_ref,amag,
     :                  stress/), 7)
      call wr('GIP4', (/fr1,qr1,s1,ft1,ft2,fr2,qr2,s2,c_q,fq,r_ref/),
     :        11)
      write(40,'(a,9(1x,i6),1x,a)') 'GIP2', merge(1,0,move_site),
     :   isitecoordflag, numberOfSites, nl, nw, nsubs,
     :   merge(1,0,specify_length), merge(1,0,specify_width),
     :   nsprd_segs, '|'//fault_type//'|'
      do i = 1, nsprd_segs
        call wr('GIPS', (/rlow(i),a_s(i),b_s(i),m_s(i)/), 4)
      end do
      do i = 1, numberOfSites
        call wr('GIPL', (/siteLocation(i,1),siteLocation(i,2)/), 2)
      end do
      write(40,'(a,1x,a,a,a)') 'GIPF', '|', f_stem(1:40), '|'
      goto 10
 99   close(21)
      return
      end

! ---- the text routines of the reff copy: trim_c, upstr, skipcmnt
      subroutine t_text
      character line*80, s*60, t*60, cm(50)*100, fn*40, l2*100
      open(21,file='../data/standalone_str_cases.txt',status='old')
 10   read(21,'(a)',end=19) line
      s = line(5:)
      t = s
      call trim_c(t, nc)
      write(40,'(a,i4,1x,a,a,a)') 'RTRIM', nc, '|', t, '|'
      t = s
      call upstr(t)
      write(40,'(a,i4,1x,a,a,a)') 'RUPSTR', 0, '|', t, '|'
      goto 10
 19   close(21)
      do k = 1, 5
        write(fn,'(a,i1,a)') '../data/standalone_sk', k, '.txt'
        open(21,file=trim(fn),status='old')
 20     continue
        call skipcmnt(21, cm, ncm)
        write(40,'(a,i2,i4)') 'RSKN', k, ncm
        do j = 1, ncm
          write(40,'(a,i2,i3,1x,a,a,a)') 'RSKC', k, j, '|',
     :       cm(j)(1:80), '|'
        end do
        read(21,'(a)',iostat=ios) l2
        if (ios .ne. 0) goto 29
        write(40,'(a,i2,1x,a,a,a)') 'RSKL', k, '|', l2(1:50), '|'
        goto 20
 29     close(21)
      end do
      return
      end

      include 'reff_subprograms_only.for'
