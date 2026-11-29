! Driver for the routines of smsim_util_subs.for that no other driver covers: RCC, RCF, RCI,
! tabs_rmv, trim_c, upstr, skipcmnt, get_lun, sort2, distaz, time_diff, poles_zeros_values,
! Get_Avg. Also the Microsoft layout of get_date and get_time, whose code is commented out in
! DATETIME.FOR (the active Lahey calls DATE and TIME do not exist in gfortran).
! Inputs: ../data/standalone_*.txt written by make_standalone_cases.py. Output: ../data/standalone_util.txt
      program test_standalone_util
      open(40,file='../data/standalone_util.txt',status='replace')
      call t_rc
      call t_str
      call t_skipcmnt
      call t_skip
      call t_lun
      call t_sort2
      call t_distaz
      call t_time
      call t_pz
      call t_avg
      call t_datetime
      close(40)
      stop
      end

      subroutine t_rc
      character cstr_in*1100, c*60, line*1200
      real f
      integer i
      open(21,file='../data/standalone_rc_cases.txt',status='old')
      idx = 0
 10   read(21,'(a)',end=99) line
      read(line,'(i4,i5)') kparm, ncstr
      cstr_in = line(11:)
      idx = idx + 1
      c = '?????'
      nc = -7
      ibgn = -7
      iend = -7
      call rcc(kparm, cstr_in, ncstr, c, nc, ibgn, iend)
      write(40,'(a,i5,3(1x,i6),1x,a,a,a)') 'RCC', idx, nc, ibgn, iend,
     :       '|', c(1:40), '|'
      f = -123.5
      ibgn = -7
      iend = -7
      istat = -9
      call rcf(kparm, cstr_in, ncstr, f, ibgn, iend, istat)
      write(40,'(a,i5,1x,es16.8e3,3(1x,i6))') 'RCF', idx, f, ibgn,
     :       iend, istat
      i = -77
      ibgn = -7
      iend = -7
      istat = -9
      call rci(kparm, cstr_in, ncstr, i, ibgn, iend, istat)
      write(40,'(a,i5,1x,i12,3(1x,i6))') 'RCI', idx, i, ibgn, iend,
     :       istat
      goto 10
 99   close(21)
      return
      end

      subroutine t_str
      character line*80, s*60, t*60
      open(21,file='../data/standalone_str_cases.txt',status='old')
      idx = 0
 10   read(21,'(a)',end=99) line
      read(line,'(i3)') nchar_in
      s = line(5:)
      idx = idx + 1
      t = s
      call trim_c(t, nc)
      write(40,'(a,i5,i4,1x,a,a,a)') 'TRIM', idx, nc, '|', t, '|'
      t = s
      call upstr(t)
      write(40,'(a,i5,i4,1x,a,a,a)') 'UPSTR', idx, 0, '|', t, '|'
      t = s
      call tabs_rmv(t, nchar_in)
      write(40,'(a,i5,i4,1x,a,a,a)') 'TABS', idx, nchar_in, '|', t, '|'
      goto 10
 99   close(21)
      return
      end

      subroutine t_skipcmnt
      character cm(50)*100, line*100, fn*40
      do k = 1, 5
        write(fn,'(a,i1,a)') '../data/standalone_sk', k, '.txt'
        open(21,file=trim(fn),status='old')
 10     continue
        call skipcmnt(21, cm, ncm)
        write(40,'(a,i2,i4)') 'SKN', k, ncm
        do j = 1, ncm
          write(40,'(a,i2,i3,1x,a,a,a)') 'SKC', k, j, '|', cm(j)(1:80),
     :       '|'
        end do
        read(21,'(a)',iostat=ios) line
        if (ios .ne. 0) goto 99
        write(40,'(a,i2,1x,a,a,a)') 'SKL', k, '|', line(1:50), '|'
        goto 10
 99   close(21)
      end do
      return
      end

      subroutine t_skip
      character line*100
      integer ns(5)
      data ns /3, 0, -2, 1, 2/
      open(21,file='../data/standalone_sk1.txt',status='old')
      do k = 1, 5
        call skip(21, ns(k))
        read(21,'(a)') line
        write(40,'(a,i2,1x,a,a,a)') 'SKIPN', k, '|', line(1:50), '|'
      end do
      close(21)
      return
      end

      subroutine t_lun
      logical op
      open(99, status='scratch')
      open(98, status='scratch')
      open(96, status='scratch')
      call get_lun(l1)
      open(97, status='scratch')
      call get_lun(l2)
      close(99)
      call get_lun(l3)
      do i = 10, 99
        inquire(unit=i, opened=op)
        if (.not. op) open(i, status='scratch')
      end do
      call get_lun(l4)
      write(40,'(a,4(1x,i4))') 'LUN', l1, l2, l3, l4
      return
      end

      subroutine t_sort2
      integer nlist(9), kind
      real arr(5000), brr(5000)
      data nlist /1, 2, 5, 7, 8, 20, 100, 1000, 3000/
      do ik = 1, 9
        n = nlist(ik)
        do kind = 1, 6
          do i = 1, n
            if (kind .eq. 1) then
              arr(i) = float(mod(i*7919 + 13*i*i, 17))
            else if (kind .eq. 2) then
              arr(i) = float(mod(i*7919 + 13*i*i, 100003))/7.0
            else if (kind .eq. 3) then
              arr(i) = float(i)
            else if (kind .eq. 4) then
              arr(i) = float(n - i)
            else if (kind .eq. 5) then
              arr(i) = 2.5
            else
              arr(i) = float(mod(i, 3))
            end if
            brr(i) = float(i)
          end do
          call sort2(n, arr, brr)
          write(40,'(a,2i6)') 'SORT', n, kind
          do i = 1, n
            write(40,'(es17.9e3,1x,f8.0)') arr(i), brr(i)
          end do
        end do
      end do
      return
      end

      subroutine t_distaz
      character line*100
      real wls, a, b, c, d
      open(21,file='../data/standalone_distaz_cases.txt',status='old')
 10   read(21,'(a)',end=99) line
      read(line,*) wls, a, b, c, d
      call distaz(wls, a, b, c, d, rdeg, rkm, az, baz)
      write(40,'(a,4(1x,es17.9e3))') 'DISTAZ', rdeg, rkm, az, baz
      goto 10
 99   close(21)
      return
      end

      subroutine t_time
      character line*40, t1*20, t2*20
      open(21,file='../data/standalone_time_cases.txt',status='old')
 10   read(21,'(a)',end=99) line
      t1 = ' '
      t2 = ' '
      read(line,*) t1, t2
      call time_diff(t1, t2, el)
      write(40,'(a,1x,es17.9e3)') 'TIMEDIFF', el
      goto 10
 99   close(21)
      return
      end

      subroutine t_pz
      character t(9)*20
      complex sp(12)
      data t /'WA', 'WWSSN-SP', 'USGS-SP', 'PIDC-SP', 'wa', ' usgs-sp ',
     :        'pidc-sp', 'WwSsN-sp', 'Wa'/
      do k = 1, 9
        call poles_zeros_values(t(k), gain, fgain, nz, np, sp)
        write(40,'(a,i2,2(1x,es17.9e3),2i4)') 'PZ', k, gain, fgain,
     :        nz, np
        do i = 1, np
          write(40,'(a,i3,2(1x,es17.9e3))') 'PZP', i, real(sp(i)),
     :        aimag(sp(i))
        end do
      end do
      return
      end

      subroutine t_avg
      real a(20)
      integer cs(7), ce(7), cn(7), cc(7)
      data cs /1, 3, -5, 2, 5, 7, 4/
      data ce /20, 10, 25, 30, 5, 20, 12/
      data cn /20, 20, 20, 20, 20, 15, 20/
      data cc /0, 1, 0, 1, 0, 1, 1/
      do i = 1, 20
        a(i) = sin(0.7*float(i)) + 0.1*float(i)
      end do
      do k = 1, 7
        ns = cs(k)
        ne = ce(k)
        call get_avg(a, ns, ne, cn(k), 100.0, cc(k), avg)
        write(40,'(a,i2,1x,es17.9e3,2i5)') 'AVG', k, avg, ns, ne
      end do
      return
      end

      subroutine t_datetime
      character date_c*10, time_c*11
      integer*2 iyr, imon, iday, ihr, imin, isec, i100th
      integer cd(3,3), ct(4,3)
      character dd*8, tt*10
      data cd /2026, 11, 28, 1999, 1, 5, 2000, 12, 31/
      data ct /9, 5, 3, 7, 23, 59, 59, 99, 0, 0, 0, 0/
      do k = 1, 3
        iyr = cd(1,k)
        imon = cd(2,k)
        iday = cd(3,k)
        date_c = ' '
        date_c(3:3) = '/'
        date_c(6:6) = '/'
        write(date_c(1:2),'(i2.2)') imon
        write(date_c(4:5),'(i2.2)') iday
        write(date_c(7:10),'(i4.4)') iyr
        write(40,'(a,i2,1x,a,a,a)') 'DATE', k, '|', date_c, '|'
        ihr = ct(1,k)
        imin = ct(2,k)
        isec = ct(3,k)
        i100th = ct(4,k)
        time_c = ' '
        time_c(3:3) = ':'
        time_c(6:6) = ':'
        time_c(9:9) = '.'
        write(time_c(1:2),'(i2.2)') ihr
        write(time_c(4:5),'(i2.2)') imin
        write(time_c(7:8),'(i2.2)') isec
        write(time_c(10:11),'(i2.2)') i100th
        write(40,'(a,i2,1x,a,a,a)') 'TIME', k, '|', time_c, '|'
      end do
      call date_and_time(dd, tt)
      write(40,'(a,1x,a,1x,a)') 'DATETIME', dd, tt
      return
      end

      include 'smsim_util_subs.for'
