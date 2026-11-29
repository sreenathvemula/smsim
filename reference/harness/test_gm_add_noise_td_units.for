! Driver for the routines that gm_add_noise_td needs and that were not yet ported: locut, hicut, band,
! notch, filter, smcpadf, get_npw2, Get_Avg and acc2seismo_response (td_subs_from_make_file.for,
! smsim_util_subs.for). Writes ../data/gm_add_noise_td_units.txt as "name values" lines (es17.9e3);
! comment lines of smcpadf are written as "comment <case> <line> <text>".
      program test_gm_add_noise_td_units
      parameter (nmax=4000)
      real x(nmax), s(nmax), y(nmax), z(nmax)
      character comments(200)*80, ftype*8, lab*12, ins*20
      logical rmb, rma, zl, uf, zt, ul, repl
      integer iseed
      iseed = -4321
      open(unit=40, file='../data/gm_add_noise_td_units.txt',
     :     status='replace')
      n = 500
      dt = 0.01
      do i = 1, n
        x(i) = ran1(iseed) - 0.5 + 0.2*sin(0.05*float(i))
      end do
      call put('x', x, n)

! locut, hicut, band, notch: direct calls, causal (1) and acausal (0)
      do icaus = 0, 1
        call cp(x, s, nmax, n)
        call locut(s, n, 1.0, dt, 2, icaus)
        write(lab,'(a,i1)') 'locut', icaus
        call put(trim(lab), s, n + 1800*(1-icaus))
        call cp(x, s, nmax, n)
        call locut(s, n, 0.5, dt, 3, icaus)
        write(lab,'(a,i1)') 'locut3_', icaus
        call put(trim(lab), s, n + 1800*(1-icaus))
        call cp(x, s, nmax, n)
        call hicut(s, n, 20.0, dt, 2, icaus)
        write(lab,'(a,i1)') 'hicut', icaus
        call put(trim(lab), s, n + 1800*(1-icaus))
        call cp(x, s, nmax, n)
        call hicut(s, n, 8.0, dt, 3, icaus)
        write(lab,'(a,i1)') 'hicut3_', icaus
        call put(trim(lab), s, n + 1800*(1-icaus))
        call cp(x, s, nmax, n)
        call band(s, n, 1.0, 10.0, dt, 2, icaus)
        write(lab,'(a,i1)') 'band', icaus
        call put(trim(lab), s, n + 1000*(1-icaus))
        call cp(x, s, nmax, n)
        call notch(s, n, 10.0, dt, 0.3, icaus)
        write(lab,'(a,i1)') 'notch', icaus
        call put(trim(lab), s, n + 30*(1-icaus))
      end do
! no-op branches
      call cp(x, s, nmax, n)
      call locut(s, n, 0.0, dt, 2, 0)
      call put('locut_noop', s, n)
      call cp(x, s, nmax, n)
      call hicut(s, n, 0.0, dt, 2, 0)
      call put('hicut_noop', s, n)
      call cp(x, s, nmax, n)
      call band(s, n, 0.0, 10.0, dt, 2, 0)
      call put('band_noop0', s, n)
      call cp(x, s, nmax, n)
      call band(s, n, 10.0, 5.0, dt, 2, 0)
      call put('band_noop1', s, n)
      call cp(x, s, nmax, n)
      call notch(s, n, -1.0, dt, 0.3, 0)
      call put('notch_noop', s, n)

! filter dispatcher, all types, icaus 0 and 1 (output length n + 700 covers every pad)
      do k = 1, 6
        do icaus = 0, 1
          call cp(x, s, nmax, n)
          if (k == 1) ftype = 'NF'
          if (k == 2) ftype = 'LC'
          if (k == 3) ftype = 'HC'
          if (k == 4) ftype = 'LCHC'
          if (k == 5) ftype = 'BAND'
          if (k == 6) ftype = 'NOTCH'
          nc = len_trim(ftype)
          flc = 1.0
          fhc = 12.0
          if (k == 6) fhc = 1.0
          call filter(s, n, dt, flc, 2, icaus, fhc, 3, icaus, icaus,
     :                0.25, ftype, nc)
          write(lab,'(a,i1,a,i1)') 'filter', k, '_', icaus
          call put(trim(lab), s, n + 700)
        end do
      end do

! Get_Avg
      call cp(x, s, nmax, n)
      n1 = 11
      n2 = 400
      call Get_Avg(s, n1, n2, n, 100.0, 0, avg)
      write(40,'(a,1x,es17.9e3)') 'get_avg', avg

! get_npw2
      do k = 1, 12
        if (k == 1) npts = 1000
        if (k == 2) npts = 1024
        if (k == 3) npts = 2048
        if (k == 4) npts = 8192
        if (k == 5) npts = 5000
        if (k == 6) npts = 65536
        if (k == 7) npts = 100
        if (k == 8) npts = 4096
        if (k == 9) npts = 131072
        if (k == 10) npts = 16384
        if (k == 11) npts = 32768
        if (k == 12) npts = 1025
        sg = +1.0
        call get_npw2(npts, sg, ip)
        sg = -1.0
        call get_npw2(npts, sg, im)
        write(40,'(a,3(1x,i8))') 'npw2', npts, ip, im
      end do

! smcpadf
      do k = 1, 5
        call cp(x, y, nmax, n)
        do i = 1, n
          y(i) = y(i) + 0.1
        end do
        nlz = 30
        ntz = 20
        sps = 100.0
        tb = 0.1
        te = 0.2
        repl = .true.
        rmb = .true.
        rma = .false.
        zl = .true.
        uf = .true.
        zt = .true.
        ul = .true.
        if (k == 2) then
          repl = .false.
          rmb = .false.
          rma = .true.
          zl = .false.
          uf = .true.
          zt = .false.
          ul = .true.
        else if (k == 3) then
          zl = .false.
          uf = .false.
          zt = .false.
          ul = .false.
          tb = 0.0
          te = 0.0
          rmb = .false.
        else if (k == 4) then
          repl = .false.
          zl = .true.
          uf = .false.
          zt = .true.
          ul = .false.
          rma = .true.
        else if (k == 5) then
          nlz = 0
          ntz = 0
          rmb = .false.
          zl = .true.
          zt = .true.
        end if
        comments = ' '
        ncomments = 0
        izcl = 7
        izct = 9
        call smcpadf(y, n, sps, nlz, ntz, repl, tb, te,
     :     npts_out, izcl, izct, rmb, rma, zl, uf, zt, ul,
     :     comments, ncomments)
        write(lab,'(a,i1)') 'smcpadf', k
        write(40,'(a,3(1x,i8))') 'smcpadf_n_'//trim(lab),
     :       npts_out, izcl, izct
        call put(trim(lab), y, npts_out)
        do i = 1, ncomments
          write(40,'(a,1x,i1,1x,i3,1x,a)') 'comment', k, i,
     :        trim(comments(i))
        end do
      end do

! acc2seismo_response
      do k = 1, 8
        nacc = 300
        tb = 0.1
        te = 0.1
        ins = 'WA'
        if (k == 2) ins = 'WWSSN-SP'
        if (k == 3) ins = 'wwssn-sp'
        if (k == 4) ins = 'USGS-SP'
        if (k == 5) ins = 'PIDC-SP'
        if (k == 6) nacc = 256
        if (k == 7) then
          nacc = 256
          tb = 0.0
          te = 0.0
        end if
        call cp(x, y, nmax, n)
        call cp(x, z, nmax, 0)
        if (k == 8) then
          call acc2seismo_response(y, nacc, dt, ins, tb, te, 'N', z,
     :          nout)
        else
          call acc2seismo_response(y, nacc, dt, ins, tb, te, 'Y', z,
     :          nout)
        end if
        write(lab,'(a,i1)') 'a2s', k
        write(40,'(a,1x,i8)') 'a2s_nout_'//trim(lab), nout
        call put(trim(lab), z, nout)
      end do
      close(40)
      stop
      end

      subroutine cp(a, b, nmax, n)
      real a(*), b(*)
      do i = 1, nmax
        b(i) = 0.0
      end do
      do i = 1, n
        b(i) = a(i)
      end do
      return
      end

      subroutine put(name, a, n)
      character name*(*)
      real a(*)
      write(40,'(a,1x,*(es17.9e3,1x))') name, (a(i), i=1,n)
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
