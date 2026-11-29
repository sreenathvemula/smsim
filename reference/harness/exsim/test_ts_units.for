! Unit driver for the time-series routines of exsim_dmb.for and exsim_dmb_included_subprograms.for.
! Usage (run in ../../data/exsim): test_ts_units.exe
! Writes ts_units.txt with 'name values' lines (REAL as es17.9e3, INTEGER as i12), read by
! python/tests/exsim/test_ts_units.py. The module my_subs is put in front of this file by build_exsim_ts.sh.
      program test_ts_units
      USE my_subs
      include 'common_blocks.fi'
      integer, parameter :: nu = 20
      real ran1, gasdev
      integer iseedt, i, j, k, n, ic, nfreq, npts, ntime, ncase
      real x(70000), y(70000), v(70000), w(70000), wnd
      real freq(500), fa(500), accum(500), psa(500)
      integer nn(500)
      complex cx(70000)
      real ra, rb, rc, rd, re, tw, eps, eta, damp, dur, dtl
      real avamp2, yy, accy, avy, avs, std
      integer nstart, nstop, ntaper, itype, npw2
      real signn
      logical lflag
      character*40 nm
      integer ifs(4)
      real a_s(10), b_s(10), m_s(10), rlow(10)
      real seism(70000)
      integer ifft
      real hij, amag_l, pk, pg, pnu, pt0, ppeak, rmoment, rdist, f0m, f0l, dsub
      integer iflsf

      open(nu, file='ts_units.txt', status='unknown')
      pi = 4.0*atan(1.0)
      twopi = 2.0*pi

! ---- window and wind2 on grids
      do ic = 1, 4
        if (ic == 1) then
          nstart = 1; nstop = 50; ntaper = 5
        else if (ic == 2) then
          nstart = 1; nstop = 333; ntaper = 16
        else if (ic == 3) then
          nstart = 1; nstop = 1001; ntaper = 100
        else
          nstart = 3; nstop = 120; ntaper = 7
        end if
        n = nstop + 6
        do i = 1, n
          call window(i-2, nstart, nstop, ntaper, wnd)
          x(i) = wnd
        end do
        write(nm,'(a,i1)') 'window', ic
        call wr(nu, nm, n, x)
        do k = 1, 3
          if (k == 1) then
            tw = 9.6; eps = 0.2; eta = 0.2
          else if (k == 2) then
            tw = 1.7; eps = 0.3; eta = 0.1
          else
            tw = 33.3; eps = 0.2; eta = 0.2
          end if
          do i = 1, n
            call wind2(i-2, nstart, nstop, ntaper, tw, eps, eta, wnd)
            x(i) = wnd
          end do
          write(nm,'(a,i1,a,i1)') 'wind2_', ic, '_', k
          call wr(nu, nm, n, x)
        end do
      end do

! ---- padding, makeItComplex, avg, findPeakValue
      do ic = 1, 8
        if (ic == 1) n = 1
        if (ic == 2) n = 2
        if (ic == 3) n = 3
        if (ic == 4) n = 5
        if (ic == 5) n = 100
        if (ic == 6) n = 1000
        if (ic == 7) n = 4096
        if (ic == 8) n = 40000
        do i = 1, 70000
          x(i) = 1.0
        end do
        j = n
        call padding(x, j)
        write(nm,'(a,i1)') 'padding_n', ic
        write(nu,'(a,1x,i12)') trim(nm), j
        write(nm,'(a,i1)') 'padding_sum', ic
        write(nu,'(a,1x,es17.9e3)') trim(nm), sum(x(1:j))
      end do

      iseedt = -777
      do i = 1, 3000
        x(i) = ran1(iseedt) - 0.5
        y(i) = 3.0*(ran1(iseedt) - 0.3)
      end do
      call makeItComplex(x, cx, 3000)
      call wc(nu, 'makeitcomplex', 3000, cx)
      do i = 1, 3000
        cx(i) = cmplx(x(i), y(i))
      end do
      call avg(3000, cx, avamp2)
      write(nu,'(a,1x,es17.9e3)') 'avg3000', avamp2
      call avg(1, cx, avamp2)
      write(nu,'(a,1x,es17.9e3)') 'avg1', avamp2
      call avg(2049, cx, avamp2)
      write(nu,'(a,1x,es17.9e3)') 'avg2049', avamp2
      pk = findPeakValue(3000, y)
      write(nu,'(a,1x,es17.9e3)') 'peak3000', pk
      do i = 1, 10
        w(i) = 0.0
      end do
      pk = findPeakValue(10, w)
      write(nu,'(a,1x,es17.9e3)') 'peakzero', pk
      call wr(nu, 'peak_in', 3000, y)

! ---- averages: sum4AverageFA, sum4AverageY, computeAverageY
      do itype = 1, 3
        do i = 1, 40
          accum(i) = 0.0
          nn(i) = 0
        end do
        iseedt = -99
        do k = 1, 7
          do i = 1, 40
            fa(i) = 20.0*(ran1(iseedt) - 0.1)
            if (mod(i,9) == 0) fa(i) = -9.999
          end do
          call sum4AverageFA(accum, fa, 40, nn, itype)
          if (k == 1) call wr(nu, 'fa_first', 40, fa)
        end do
        write(nm,'(a,i1)') 'accum_fas', itype
        call wr(nu, nm, 40, accum)
        write(nm,'(a,i1)') 'nn_fas', itype
        call wi(nu, nm, 40, nn)
        accy = 0.0
        iseedt = -55
        do k = 1, 9
          yy = 50.0*ran1(iseedt) + 0.01
          call sum4AverageY(accy, yy, itype)
        end do
        write(nm,'(a,i1)') 'accum_y', itype
        write(nu,'(a,1x,es17.9e3)') trim(nm), accy
        call computeAverageY(accy, avy, 9, itype)
        write(nm,'(a,i1)') 'average_y', itype
        write(nu,'(a,1x,es17.9e3)') trim(nm), avy
        accy = 0.0
        call computeAverageY(accy, avy, 9, itype)
        write(nm,'(a,i1)') 'average_y_zero', itype
        write(nu,'(a,1x,es17.9e3)') trim(nm), avy
      end do

! ---- computeFACCN (with sample): random series, several npts and dt
      do ic = 1, 4
        if (ic == 1) then
          npts = 1024; dtl = 0.01
        else if (ic == 2) then
          npts = 4096; dtl = 0.005
        else if (ic == 3) then
          npts = 8192; dtl = 0.002
        else
          npts = 512; dtl = 0.01
        end if
        iseedt = -31 - ic
        do i = 1, npts
          x(i) = 100.0*(ran1(iseedt) - 0.5)*exp(-real(i)/real(npts)*3.0)
        end do
        if (ic == 4) then
          do i = 1, npts
            x(i) = 0.0
          end do
        end if
        nfreq = 25
        freq(1) = 0.1
        do k = 2, nfreq
          freq(k) = 0.1*exp((k-1)*alog(99.0/0.1)/(nfreq-1))
        end do
        call computeFACCN(x, npts, dtl, nfreq, freq, fa)
        write(nm,'(a,i1)') 'faccn_in', ic
        call wr(nu, nm, npts, x)
        write(nm,'(a,i1)') 'faccn_dt', ic
        write(nu,'(a,1x,es17.9e3)') trim(nm), dtl
        write(nm,'(a,i1)') 'faccn_freq', ic
        call wr(nu, nm, nfreq, freq)
        write(nm,'(a,i1)') 'faccn_fa', ic
        call wr(nu, nm, nfreq, fa)
      end do

! ---- computeResponse: acceleration in, psa and the zeroed series out
      do ic = 1, 3
        if (ic == 1) then
          npts = 2048; dtl = 0.01; damp = 5.0
        else if (ic == 2) then
          npts = 4096; dtl = 0.005; damp = 2.0
        else
          npts = 1000; dtl = 0.02; damp = 10.0
        end if
        iseedt = -1234 - ic
        do i = 1, npts
          x(i) = 300.0*(ran1(iseedt) - 0.5)*exp(-real(i)/real(npts)*2.0)
        end do
        dur = real(npts-1)*dtl - 5.0
        nfreq = 12
        freq(1) = 0.2
        do k = 2, nfreq
          freq(k) = 0.2*exp((k-1)*alog(40.0/0.2)/(nfreq-1))
        end do
        write(nm,'(a,i1)') 'resp_in', ic
        call wr(nu, nm, npts, x)
        call computeResponse(x, dtl, dur, damp, nfreq, freq, psa)
        write(nm,'(a,i1)') 'resp_psa', ic
        call wr(nu, nm, nfreq, psa)
        write(nm,'(a,i1)') 'resp_out', ic
        call wr(nu, nm, npts, x)
        write(nm,'(a,i1)') 'resp_pars', ic
        write(nu,'(a,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3)') trim(nm), dtl, dur, damp
        write(nm,'(a,i1)') 'resp_freq', ic
        call wr(nu, nm, nfreq, freq)
      end do

! ---- acc2v, accsqint, rmvtrend, dcdt, avg_std, get_npw2, rs_calc
      iseedt = -4242
      npts = 777
      do i = 1, npts
        x(i) = 50.0*(ran1(iseedt) - 0.4) + 0.3*real(i)
      end do
      call wr(nu, 'acc_in', npts, x)
      dtl = 0.01
      do ic = 1, 2
        lflag = (ic == 2)
        do i = 1, npts
          y(i) = x(i)
        end do
        call acc2v(y, npts, dtl, lflag, v)
        write(nm,'(a,i1)') 'acc2v_vel', ic
        call wr(nu, nm, npts, v)
        write(nm,'(a,i1)') 'acc2v_acc', ic
        call wr(nu, nm, npts, y)
        do i = 1, npts
          y(i) = x(i)
        end do
        call accsqint(y, npts, dtl, lflag, v)
        write(nm,'(a,i1)') 'accsqint_out', ic
        call wr(nu, nm, npts, v)
        write(nm,'(a,i1)') 'accsqint_acc', ic
        call wr(nu, nm, npts, y)
      end do
      do i = 1, npts
        y(i) = x(i)
      end do
      call rmvtrend(y, npts)
      call wr(nu, 'rmvtrend', npts, y)
      do ic = 1, 4
        do i = 1, npts
          y(i) = x(i)
        end do
        if (ic == 1) call dcdt(y, dtl, npts, 1, npts, .true., .false.)
        if (ic == 2) call dcdt(y, dtl, npts, 1, npts, .false., .true.)
        if (ic == 3) call dcdt(y, dtl, npts, 100, 600, .false., .true.)
        if (ic == 4) call dcdt(y, dtl, npts, 50, 500, .true., .false.)
        write(nm,'(a,i1)') 'dcdt', ic
        call wr(nu, nm, npts, y)
      end do
      do ic = 1, 2
        do i = 1, 50
          y(i) = 0.5 + 10.0*ran1(iseedt)
        end do
        call avg_std(y, 50, avs, std, ic)
        write(nm,'(a,i1)') 'avg_std', ic
        write(nu,'(a,1x,es17.9e3,1x,es17.9e3)') trim(nm), avs, std
      end do
      do k = 1, 2
        if (k == 1) signn = 1.0
        if (k == 2) signn = -1.0
        do i = 1, 12
          if (i == 1) n = 1
          if (i == 2) n = 2
          if (i == 3) n = 3
          if (i == 4) n = 4
          if (i == 5) n = 5
          if (i == 6) n = 1000
          if (i == 7) n = 1024
          if (i == 8) n = 1025
          if (i == 9) n = 65535
          if (i == 10) n = 65536
          if (i == 11) n = 65537
          if (i == 12) n = 131072
          call get_npw2(n, signn, npw2)
          write(nu,'(a,1x,i12,1x,i12,1x,f4.1)') 'get_npw2', n, npw2, signn
        end do
      end do
      do ic = 1, 4
        iseedt = -17 - ic
        do i = 1, 600
          y(i) = 80.0*(ran1(iseedt) - 0.5)
        end do
        ra = twopi*(0.5 + 3.0*ic)
        rb = 0.05
        if (ic == 4) rb = 0.0
        lflag = (ic >= 3)
        call rs_calc(y, 600, ra, rb, 0.02, 0.0, 0.0, lflag, rc, rd, re)
        write(nm,'(a,i1)') 'rs_calc', ic
        write(nu,'(a,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3)') trim(nm), ra, rb, rc, rd, re
        call rs_calc(y, 600, ra, rb, 0.02, 0.1, -0.2, lflag, rc, rd, re)
        write(nm,'(a,i1)') 'rs_calc_ic', ic
        write(nu,'(a,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3)') trim(nm), ra, rb, rc, rd, re
      end do
      call wr(nu, 'rs_calc_in', 600, y)

! ---- fork, forward and inverse
      do ic = 1, 6
        n = 2**(ic+2)
        iseedt = -8 - ic
        do i = 1, n
          cx(i) = cmplx(ran1(iseedt) - 0.5, ran1(iseedt) - 0.5)
        end do
        write(nm,'(a,i1)') 'fork_in', ic
        call wc(nu, nm, n, cx)
        call fork(n, cx, -1.)
        write(nm,'(a,i1)') 'fork_fwd', ic
        call wc(nu, nm, n, cx)
        call fork(n, cx, +1.)
        write(nm,'(a,i1)') 'fork_inv', ic
        call wc(nu, nm, n, cx)
      end do

! ---- ran1 and gasdev from a negative seed (iseed is in COMMON /seed/)
      iseed = -309
      do i = 1, 3000
        x(i) = ran1(iseed)
      end do
      call wr(nu, 'ran1', 3000, x)
      iseed = -309
      do i = 1, 3000
        x(i) = gasdev(iseed)
      end do
      call wr(nu, 'gasdev', 3000, x)
      write(nu,'(a,1x,i12)') 'iseed_after', iseed

! ---- MavroPapa
      do ic = 1, 3
        if (ic == 1) then
          npts = 1024; dt = 0.01; amag_l = 6.5; pg = 1.0; pnu = 90.0; pt0 = 4.0; ppeak = 10.0
        else if (ic == 2) then
          npts = 2048; dt = 0.01; amag_l = 7.0; pg = 1.5; pnu = 30.0; pt0 = 6.0; ppeak = 25.0
        else
          npts = 4096; dt = 0.005; amag_l = 6.0; pg = 2.0; pnu = 0.0; pt0 = 3.0; ppeak = 5.0
        end if
        iseedt = -63 - ic
        do i = 1, npts
          x(i) = 60.0*(ran1(iseedt) - 0.5)*exp(-real(i)/real(npts)*2.0)
        end do
        write(nm,'(a,i1)') 'papa_in', ic
        call wr(nu, nm, npts, x)
        n = npts
        call MavroPapa(x, n, pg, pnu, pt0, amag_l, ppeak)
        write(nm,'(a,i1)') 'papa_out', ic
        call wr(nu, nm, npts, x)
        write(nm,'(a,i1)') 'papa_pars', ic
        write(nu,'(a,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3,1x,es17.9e3)') trim(nm), dt, amag_l, pg, pnu, pt0, ppeak
      end do

! ---- computeStochasticWave: cases set the COMMON values directly; the spectra it multiplies by are
!      written too (sourceSpectra evaluated after the call, with the taper constants it left in COMMON)
      call stochastic_cases(nu)

      close(nu)
      stop
      end

      subroutine wr(nu, nm, n, x)
      integer nu, n, i
      character*(*) nm
      real x(*)
      write(nu,'(a,1x,i12)') trim(nm)//'_n', n
      write(nu,'(a,*(1x,es17.9e3))') trim(nm), (x(i), i=1,n)
      return
      end

      subroutine wi(nu, nm, n, ix)
      integer nu, n, i, ix(*)
      character*(*) nm
      write(nu,'(a,*(1x,i12))') trim(nm), (ix(i), i=1,n)
      return
      end

      subroutine wc(nu, nm, n, cx)
      integer nu, n, i
      character*(*) nm
      complex cx(*)
      write(nu,'(a,1x,i12)') trim(nm)//'_n', n
      write(nu,'(a,*(1x,es17.9e3))') trim(nm), (real(cx(i)), aimag(cx(i)), i=1,n)
      return
      end

! Cases for computeStochasticWave. The COMMON values of the program are set here by hand.
      subroutine stochastic_cases(nu)
      USE my_subs
      include 'common_blocks.fi'
      integer nu, ic, i, nnyq, ifft
      integer iflsf
      real seism(70000), hij, f0m, f0l, dsub, rmoment, rdist, tmax, df, f, const, amp(40000)
      real a_s(10), b_s(10), m_s(10), rlow(10), r_ref, amag_l, dummy
      character*40 nm
      integer nsprd_segs

      do ic = 1, 8
! constants shared by all cases (SMSIM-like values, written to the file so that Python reads them)
        rho = 2.8; beta = 3.7; prtitn = 0.707; rtp = 0.55; fs = 2.0
        fr1 = 1.0; qr1 = 1000.0; s1q = 0.0; ft1 = 1.4242; ft2 = 1.4242
        fr2 = 1.0; qr2 = 893.0; s2q = 0.32; c_q = 3.7
        qt1 = qr1*(ft1/fr1)**s1q
        stq = 0.0
        n_crustal_amps = 3
        freq_crustal_amps(1) = 0.1; amp_crustal_amps(1) = 1.0
        freq_crustal_amps(2) = 5.0; amp_crustal_amps(2) = 1.4
        freq_crustal_amps(3) = 50.0; amp_crustal_amps(3) = 2.0
        n_site_amps = 2
        freq_site_amps(1) = 0.1; amp_site_amps(1) = 1.0
        freq_site_amps(2) = 50.0; amp_site_amps(2) = 1.2
        r_ref = 1.0; nsprd_segs = 3
        rlow(1) = 1.0; a_s(1) = -1.3; b_s(1) = 0.0; m_s(1) = 6.5
        rlow(2) = 70.0; a_s(2) = 0.2; b_s(2) = 0.0; m_s(2) = 6.5
        rlow(3) = 140.0; a_s(3) = -0.5; b_s(3) = 0.0; m_s(3) = 6.5
        amag_l = 7.0
        if (ic == 1) dummy = gsprd_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag_l)
        flocut = 0.05; nslope = 8
        taper = 0.05
        dt = 0.002
        npadl = 50
        npadt = 40
        totalMoment = 10.**(1.5*amag_l+16.05)
        nsubs = 40
        iwind = 1
        iflsf = 2
        fmax = 0.0; akappa = 0.005
        iseed = -309 - ic
        f0m = 4.906e+6*beta*(140.0/totalMoment)**(1.0/3.0)
        f0l = 0.25
        dsub = 1.6
        rmoment = totalMoment/real(nsubs)
        rdist = 12.5
        if (ic == 2) iwind = 0
        if (ic == 3) iflsf = 1
        if (ic == 4) iflsf = 3
        if (ic == 5) then
          akappa = 0.0; fmax = 25.0
        end if
        if (ic == 6) then
          akappa = 0.03; fmax = 20.0; dsub = 0.9; f0l = 0.4
        end if
        if (ic == 7) then
          dsub = 3.4; rdist = 60.0; f0l = 0.15; iwind = 1; iflsf = 2
        end if
        if (ic == 8) then
          iwind = 0; dsub = 0.5; rdist = 3.0; f0l = 0.9; iflsf = 3; nsubs = 9
          rmoment = totalMoment/real(nsubs)
        end if
        call get_npw2(int(real(npadl) + dsub/dt + real(npadt)), 1.0, ifft)
        iFFTsub = ifft
        call computeStochasticWave(seism, rmoment, rdist, f0m, f0l, dsub, iflsf, hij)
        write(nm,'(a,i1)') 'sw_pars', ic
        write(nu,'(a,*(1x,es17.9e3))') trim(nm), rho, beta, prtitn, rtp, fs, fmax, akappa, taper, dt, totalMoment, rmoment, rdist, f0m, f0l, dsub, pi
        write(nm,'(a,i1)') 'sw_ipars', ic
        write(nu,'(a,*(1x,i12))') trim(nm), iwind, iflsf, nsubs, npadl, npadt, ifft
        write(nm,'(a,i1)') 'sw_hij', ic
        write(nu,'(a,*(1x,es17.9e3))') trim(nm), hij, c4taper, fc4taper
        write(nm,'(a,i1)') 'sw_seism', ic
        call wr(nu, nm, ifft, seism)
        tmax = real(ifft)*dt
        df = 1.0/tmax
        nnyq = ifft/2 + 1
        const = prtitn*rtp*fs*(1.e-20)/(4.*pi*rho*beta**3.)
        do i = 1, nnyq
          f = (i-1)*df
          amp(i) = sourceSpectra(f, rdist, const, hij, rmoment, f0l)
        end do
        write(nm,'(a,i1)') 'sw_amp', ic
        call wr(nu, nm, nnyq, amp)
      end do
      return
      end

      include 'exsim_dmb_included_subprograms.for'
