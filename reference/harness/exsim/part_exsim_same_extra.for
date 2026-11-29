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
