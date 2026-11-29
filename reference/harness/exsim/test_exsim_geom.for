! Driver for the geometry, path and source routines of exsim_dmb.for that need no params file:
! findSubFaultDepth, findSubFaultMoment, LocateHypocentreRandomly, createRandomWeight, NumberOfPulsingSubs,
! dur_path_cmp, q_func, amplf, ggnqf, sample, findDistanceAndAzimuth, site_coords_in_degrees,
! findSubfaultDistance, padding, makeItComplex, MavroPapa and the statements of the main program that
! compute NoOfEffectiveSubfaults.
! Usage: test_exsim_geom.exe   (run in reference/harness/exsim; writes ../../data/exsim/geom_<name>.txt)
! REAL values are written with es17.9e3, so that they read back as the same float32.
      program test_exsim_geom
      USE my_subs
      include 'common_blocks.fi'
      character fn*100
      call run_depth()
      call run_moment()
      call run_hypo()
      call run_weight()
      call run_pulse()
      call run_dur()
      call run_qfunc()
      call run_amplf()
      call run_ggnqf()
      call run_sample()
      call run_coords()
      call run_subdist()
      call run_padding()
      call run_mavro()
      call run_neff()
      stop
      end

      subroutine opn(name)
      character name*(*)
      open(unit=20, file='../../data/exsim/geom_'//name//'.txt',
     :     status='replace')
      end

! ---------------------------------------------------------------- findSubFaultDepth
      subroutine run_depth()
      USE my_subs
      real dwv(4), dipv(5), hv(3)
      data dwv /0.5, 1.5, 1.6, 3.7/
      data dipv /0.0, 15.0, 50.0, 89.9, 90.0/
      data hv /0.0, 2.0, 3.5/
      call opn('depth')
      do k = 1, 4
        do l = 1, 5
          do m = 1, 3
            do j = 1, 12
              v = findSubFaultDepth(j, dwv(k), dipv(l), hv(m))
              write(20,'(a,1x,i3,3(1x,es17.9e3),1x,es17.9e3)')
     :          'DEPTH', j, dwv(k), dipv(l), hv(m), v
            end do
          end do
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- findSubFaultMoment
      subroutine run_moment()
      USE my_subs
      real, allocatable, dimension(:,:) :: sw, wm
      real amagv(3)
      integer nlv(5), nwv(5)
      data amagv /5.0, 7.0, 8.2/
      data nlv /1, 3, 23, 5, 40/
      data nwv /1, 4, 9, 1, 25/
      call opn('moment')
      do k = 1, 5
        nl = nlv(k)
        nw = nwv(k)
        allocate(sw(nl,nw), wm(nl,nw))
        do i = 1, nl
          do j = 1, nw
            sw(i,j) = 0.2 + 0.1*real(mod(7*(i+nl*(j-1)), 11))
          end do
        end do
        do m = 1, 3
          totm = 10.**(1.5*amagv(m)+16.05)
          call findSubFaultMoment(nl, nw, sw, totm, wm)
          write(20,'(a,2(1x,i3),2(1x,es17.9e3))') 'MOM', nl, nw,
     :       amagv(m), totm
          do i = 1, nl
            write(20,'(a,1x,i3,1000(1x,es17.9e3))') 'W', i,
     :         (wm(i,j), j=1,nw)
          end do
        end do
        deallocate(sw, wm)
      end do
      close(20)
      end

! ---------------------------------------------------------------- LocateHypocentreRandomly
      subroutine run_hypo()
      USE my_subs
      include 'common_blocks.fi'
      integer seeds(6), nlv(6), nwv(6)
      data seeds /1, 309, 12345, 987654, 2147483, 55/
      data nlv /1, 23, 5, 1, 200, 3/
      data nwv /1, 9, 1, 6, 200, 2/
      call opn('hypo')
      do is = 1, 6
        do ig = 1, 6
          iseed = -seeds(is)
          nl = nlv(ig)
          nw = nwv(ig)
          do k = 1, 40
            call LocateHypocentreRandomly(i0, j0, nl, nw)
            write(20,'(a,1x,i10,2(1x,i4),1x,i3,2(1x,i4))') 'HYPO',
     :        seeds(is), nl, nw, k, i0, j0
          end do
          r1 = ran1(iseed)
          r2 = ran1(iseed)
          r3 = ran1(iseed)
          write(20,'(a,1x,i10,2(1x,i4),1x,i12,3(1x,es17.9e3))')
     :      'HSTATE', seeds(is), nl, nw, iseed, r1, r2, r3
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- createRandomWeight
      subroutine run_weight()
      USE my_subs
      include 'common_blocks.fi'
      real, allocatable :: sw(:,:)
      integer seeds(4), nlv(5), nwv(5)
      data seeds /1, 309, 12345, 987654/
      data nlv /1, 3, 23, 5, 12/
      data nwv /1, 4, 9, 1, 6/
      call opn('weight')
      do is = 1, 4
        do ig = 1, 5
          iseed = -seeds(is)
          nl = nlv(ig)
          nw = nwv(ig)
          allocate(sw(nl,nw))
          call createRandomWeight(nl, nw, sw)
          write(20,'(a,1x,i10,2(1x,i4))') 'WGT', seeds(is), nl, nw
          do i = 1, nl
            write(20,'(a,1x,i3,1000(1x,es17.9e3))') 'W', i,
     :         (sw(i,j), j=1,nw)
          end do
          r1 = ran1(iseed)
          r2 = ran1(iseed)
          r3 = ran1(iseed)
          write(20,'(a,1x,i10,2(1x,i4),1x,i12,3(1x,es17.9e3))')
     :      'WSTATE', seeds(is), nl, nw, iseed, r1, r2, r3
          deallocate(sw)
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- NumberOfPulsingSubs
      subroutine run_pulse()
      USE my_subs
      integer nlv(5), nwv(5), neffv(6)
      integer i0v(4), j0v(4)
      data nlv /1, 4, 23, 10, 7/
      data nwv /1, 3, 9, 10, 1/
      data neffv /0, 1, 2, 5, 11, 40/
      data i0v /1, 2, 11, 23/
      data j0v /1, 1, 4, 9/
      call opn('pulse')
      do ig = 1, 5
        nl = nlv(ig)
        nw = nwv(ig)
        do ih = 1, 4
          i0 = min(i0v(ih), nl)
          j0 = min(j0v(ih), nw)
          do ie = 1, 6
            neff = neffv(ie)
            do i = 1, nl
              do j = 1, nw
                n = NumberOfPulsingSubs(i0, j0, i, j, nl, nw, neff)
                write(20,'(a,8(1x,i4))') 'PULSE', nl, nw, i0, j0, neff,
     :             i, j, n
              end do
            end do
          end do
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- dur_path_cmp
      subroutine run_dur()
      USE my_subs
      real rp(6), pd(6)
      real rps(6,4), pds(6,4), dsl(4)
      integer nh(4)
      data nh /4, 2, 6, 1/
      data dsl /0.04, 0.05, 0.04, 0.1/
      data rps /0.,10.,70.,130.,0.,0.,  0.,50.,0.,0.,0.,0.,
     :          0.,10.,30.,50.,70.,130., 0.,0.,0.,0.,0.,0./
      data pds /0.,0.,9.6,7.8,0.,0.,  0.,0.,0.,0.,0.,0.,
     :          0.,1.,3.,5.5,9.6,7.8,  2.,0.,0.,0.,0.,0./
      call opn('dur')
      do k = 1, 4
        do i = 1, 6
          rp(i) = rps(i,k)
          pd(i) = pds(i,k)
        end do
        do m = 1, 60
          d = 0.0
          if (m <= 40) d = 3.7*real(m-1)
          if (m > 40) d = 130.0 + 17.3*real(m-40)
          if (m == 41) d = 10.0
          if (m == 42) d = 70.0
          if (m == 43) d = 30.0
          if (m == 44) d = 50.0
          if (m == 45) d = 0.0
          if (m == 46) d = 130.0
          call dur_path_cmp(d, rp, pd, dsl(k), nh(k), dp)
          write(20,'(a,2(1x,i2),2(1x,es17.9e3))') 'DUR', k, nh(k),
     :       d, dp
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- q_func
      subroutine run_qfunc()
      USE my_subs
      real par(9,4)
      data par /1.0,1000.0,0.0,1.4242,1.4242,1.0,893.0,0.32,3.7,
     :          1.0,1000.0,0.0,1.0,4.0,1.0,893.0,0.32,3.7,
     :          1.0,600.0,0.5,2.0,2.0,1.0,893.0,0.32,3.7,
     :          1.0,300.0,0.4,0.5,10.0,1.0,1500.0,0.2,3.6/
      call opn('qfunc')
      do k = 1, 4
        fr1 = par(1,k)
        qr1 = par(2,k)
        s1q = par(3,k)
        ft1 = par(4,k)
        ft2 = par(5,k)
        fr2 = par(6,k)
        qr2 = par(7,k)
        s2q = par(8,k)
        qt1 = qr1*(ft1/fr1)**s1q
        qt2 = qr2*(ft2/fr2)**s2q
        stq = 0.0
        if (ft1 .ne. ft2) stq = alog10(qt2/qt1)/alog10(ft2/ft1)
        write(20,'(a,1x,i2,12(1x,es17.9e3))') 'QPAR', k, fr1, qr1,
     :     s1q, ft1, ft2, fr2, qr2, s2q, qt1, stq
        do m = 0, 60
          f = 0.0
          if (m > 0) f = 0.01*10.0**(real(m-1)*0.1)
          if (m == 59) f = ft1
          if (m == 60) f = ft2
          q = q_func(f, qr1,fr1,s1q, qt1,ft1,stq, ft2, qr2,fr2,s2q )
          write(20,'(a,1x,i2,2(1x,es17.9e3))') 'Q', k, f, q
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- amplf
      subroutine run_amplf()
      USE my_subs
      real af(5,3), am(5,3)
      integer nn(3)
      data nn /5, 1, 3/
      data af /0.5,1.0,2.0,5.0,10.0, 1.0,0.,0.,0.,0., 0.5,2.0,20.0,0.,0./
      data am /1.0,1.13,1.22,1.36,1.41, 1.0,0.,0.,0.,0., 1.0,1.5,0.8,0.,0./
      call opn('amplf')
      do k = 1, 3
        do m = 0, 80
          f = 0.0
          if (m > 0) f = 0.05*10.0**(real(m-1)*0.0475)
          if (m == 79) f = af(1,k)
          if (m == 80) f = af(nn(k),k)
          a = amplf(f, af(1,k), am(1,k), nn(k))
          write(20,'(a,1x,i2,2(1x,es17.9e3))') 'AMP', k, f, a
        end do
        do m = 2, nn(k)
          write(20,'(a,1x,i2,2(1x,es17.9e3))') 'AMPNODE', k, af(m,k),
     :       amplf(af(m,k), af(1,k), am(1,k), nn(k))
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- ggnqf
      subroutine run_ggnqf()
      USE my_subs
      include 'common_blocks.fi'
      integer seeds(4)
      data seeds /1, 309, 12345, 987654/
      call opn('ggnqf')
      do is = 1, 4
        iseed = -seeds(is)
        do k = 1, 25
          g = ggnqf(iseed)
          write(20,'(a,1x,i10,1x,i3,1x,es17.9e3)') 'GG', seeds(is), k,
     :       g
        end do
        r1 = ran1(iseed)
        r2 = ran1(iseed)
        write(20,'(a,1x,i10,1x,i12,2(1x,es17.9e3))') 'GSTATE',
     :     seeds(is), iseed, r1, r2
      end do
      close(20)
      end

! ---------------------------------------------------------------- sample
      subroutine run_sample()
      USE my_subs
      real x(4097), freq(500), FA(500)
      call opn('sample')
      do ic = 1, 3
        if (ic == 1) then
          npts = 4097
          df = 0.05
        else if (ic == 2) then
          npts = 1025
          df = 0.2
        else
          npts = 513
          df = 0.5
        end if
        do i = 1, npts
          x(i) = 1.0 + sin(0.3*real(i)) + 0.01*real(mod(i,7))
          if (ic == 3 .and. i > 100 .and. i < 140) x(i) = 0.0
        end do
        nfreq = 100
        do k = 1, nfreq
          freq(k) = 0.1*(990.0**(real(k-1)/real(nfreq-1)))
        end do
        freq(1) = 0.0
        freq(2) = 0.1
        freq(3) = 0.15
        freq(4) = 0.2
        freq(5) = df*3.0
        freq(6) = df*4.0
        freq(7) = df*(real(npts)-6.0)
        freq(8) = 0.5*df*real(npts-1)
        call sample(x, npts, df, nfreq, freq, FA)
        write(20,'(a,1x,i5,1x,es17.9e3,1x,i4)') 'SAMPLE', npts, df,
     :     nfreq
        do k = 1, nfreq
          write(20,'(a,1x,i3,2(1x,es17.9e3))') 'FA', k, freq(k), FA(k)
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- site_coords_in_degrees, findDistanceAndAzimuth
      subroutine run_coords()
      USE my_subs
      real flat(4), flon(4), sa(8), sb(8)
      data flat /0.0, 36.0, 60.0, 14.5/
      data flon /0.0, -120.0, 15.5, 140.0/
      data sa /1.0, 18.03, 88.03, 100.0, 36.2, -5.5, 0.0, 250.0/
      data sb /45.0, 0.71, 70.7, 270.0, -119.5, 3.25, 0.0, 359.9/
      call opn('coords')
      do ifl = 1, 4
        do isf = 1, 3
          do k = 1, 8
            call site_coords_in_degrees(flat(ifl), flon(ifl), sa(k),
     :         sb(k), isf, xlat, xlon)
            write(20,'(a,1x,i1,1x,i1,6(1x,es17.9e3))') 'SITE', ifl, isf,
     :         flat(ifl), flon(ifl), sa(k), sb(k), xlat, xlon
            call findDistanceAndAzimuth(flat(ifl), flon(ifl), sa(k),
     :         sb(k), epi, azi, isf)
            write(20,'(a,1x,i1,1x,i1,6(1x,es17.9e3))') 'DAZ', ifl, isf,
     :         flat(ifl), flon(ifl), sa(k), sb(k), epi, azi
          end do
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- findSubfaultDistance
      subroutine run_subdist()
      USE my_subs
      real rv(4), hv(2), stv(3), fiv(4), dipv(3)
      data rv /0.7, 18.0, 88.0, 300.0/
      data hv /2.0, 5.5/
      data stv /0.0, 30.0, -45.0/
      data fiv /0.0, 45.0, 180.0, 300.0/
      data dipv /50.0, 90.0, 15.0/
      call opn('subdist')
      do ir = 1, 4
        do ih = 1, 2
          do is = 1, 3
            do ifi = 1, 4
              do id = 1, 3
                do i = 1, 24, 7
                  do j = 1, 9, 4
                    d = findSubfaultDistance(rv(ir), hv(ih), stv(is),
     :                 fiv(ifi), dipv(id), 1.51, 1.6, i, j)
                    write(20,'(a,2(1x,i2),8(1x,es17.9e3))') 'SD', i, j,
     :                 rv(ir), hv(ih), stv(is), fiv(ifi), dipv(id),
     :                 1.51, 1.6, d
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      close(20)
      end

! ---------------------------------------------------------------- padding, makeItComplex
      subroutine run_padding()
      USE my_subs
      real x(70000)
      complex cx(20)
      integer nv(8)
      data nv /1, 2, 3, 1000, 1024, 1025, 4097, 40000/
      call opn('padding')
      do k = 1, 8
        do i = 1, 70000
          x(i) = 1.0 + 0.001*real(mod(i,13))
        end do
        n = nv(k)
        call padding(x, n)
        write(20,'(a,1x,i6,1x,i6,1x,es17.9e3,1x,es17.9e3)') 'PAD',
     :     nv(k), n, x(nv(k)), x(n)
        write(20,'(a,1x,i6,1x,i6,1x,es17.9e3)') 'PADSUM', nv(k), n,
     :     sum(x(1:n))
      end do
      do i = 1, 20
        x(i) = 0.25*real(i) - 2.0
      end do
      call makeItComplex(x, cx, 20)
      write(20,'(a,20(1x,es17.9e3,1x,es17.9e3))') 'CX', (cx(i), i=1,20)
      close(20)
      end

! ---------------------------------------------------------------- MavroPapa
      subroutine run_mavro()
      USE my_subs
      include 'common_blocks.fi'
      real totalWave(70000), tw0(70000)
      integer npv(5)
      real gv(5), nuv(5), t0v(5), amv(5), pkv(5), dtv(5)
      data npv /1024, 1000, 2048, 512, 4096/
      data gv /1.0, 2.0, 1.0, 1.5, 1.0/
      data nuv /90.0, 0.0, 45.0, 180.0, 90.0/
      data t0v /4.0, 5.0, 2.0, 0.5, 12.0/
      data amv /7.0, 6.2, 7.5, 5.0, 7.0/
      data pkv /10.0, 5.0, 20.0, 3.0, 10.0/
      data dtv /0.01, 0.01, 0.005, 0.01, 0.01/
      call opn('mavro')
      do k = 1, 5
        dt = dtv(k)
        np = npv(k)
        totalWave = 0.0
        do i = 1, np
          t = real(i-1)*dt
          tw0(i) = 50.0*sin(2.0*3.14159*1.7*t)*exp(-0.15*t)
     :           + 20.0*cos(2.0*3.14159*0.45*t + 1.0)
     :           + 5.0*sin(0.9*real(mod(i*i, 97)))
          totalWave(i) = tw0(i)
        end do
        n = np
        call MavroPapa(totalWave, n, gv(k), nuv(k), t0v(k), amv(k),
     :                 pkv(k))
        write(20,'(a,1x,i2,2(1x,i6),6(1x,es17.9e3))') 'MP', k, np, n,
     :     gv(k), nuv(k), t0v(k), amv(k), pkv(k), dt
        write(20,'(a,1x,i2,1x,i6,100000(1x,es17.9e3))') 'OUT', k, n,
     :     (totalWave(i), i=1,n)
      end do
      close(20)
      end

! ---------------------------------------------------------------- NoOfEffectiveSubfaults of the main program
! The statements are those of exsim_dmb.for lines "NoOfEffectiveSubfaults=real(nl)*(pulsingPercent/100.0)" to
! "if(NoOfEffectiveSubfaults<=1) NoOfEffectiveSubfaults=1". The variable has no type declaration there, so
! it is INTEGER by the implicit rule, and the assignments truncate.
      subroutine run_neff()
      real pv(6)
      integer nlv(7)
      data pv /50.0, 100.0, 33.3, 10.0, 0.0, 75.0/
      data nlv /1, 2, 5, 23, 40, 100, 7/
      call opn('neff')
      do ip = 1, 6
        do il = 1, 7
          nl = nlv(il)
          pulsingPercent = pv(ip)
          NoOfEffectiveSubfaults=real(nl)*(pulsingPercent/100.0)
          NoOfEffectiveSubfaults=NoOfEffectiveSubfaults/2.
          if(NoOfEffectiveSubfaults<=1) NoOfEffectiveSubfaults=1
          write(20,'(a,1x,i4,1x,es17.9e3,1x,i6)') 'NEFF', nl,
     :       pulsingPercent, NoOfEffectiveSubfaults
        end do
      end do
      close(20)
      end

      include 'exsim_dmb_included_subprograms.for'
