! Driver for the utility routines of smsim_util_subs.for that the drivers call: trim_c, upstr,
! time_diff, skipcmnt and get_lun. Writes ../data/drv1_util.txt. Lines:
!   trim <n> |<string(1:n)>|        for each test string (index in the data statement)
!   upstr |<string>|
!   timediff <start> <stop> <value>
!   skip <ncomments> |<comment k>| ... then next |<the line read after skipcmnt>|
!   lun <value>                      after opening units 99, 98 and 50
      program test_drv1_util
      character s(8)*40, u(4)*30, ts(6)*10, te(6)*10, buf*80, cm(10)*80
      character nxt*80
      logical op
      data s /'  abc  ', 'a b c', '    ', 'x', '	tab	lead', 'abc	', 
     :        '  two  words  ', '                                    z'/
      data u /'Hello World 123', 'abc-xyz_ABC', 'already UPPER', 
     :        'a1b2c3 d4e5'/
      data ts /'000000.000', '101530.250', '235959.999', '120000.000',
     :         '090000.500', '000000.000'/
      data te /'000000.000', '101612.750', '235959.999', '123045.125',
     :         '090103.000', '235959.999'/
      open(unit=30, file='../data/drv1_util.txt', status='replace')
      do i = 1, 8
        buf = ' '
        buf = s(i)
        call trim_c(buf, n)
        write(30, '(a, 1x, i3, 1x, a)') 'trim', n, '|'//buf(1:n)//'|'
      end do
      do i = 1, 4
        buf = u(i)
        call upstr(buf)
        write(30, '(a, 1x, a)') 'upstr', '|'//buf(1:30)//'|'
      end do
      do i = 1, 6
        call time_diff(ts(i), te(i), t)
        write(30, '(a, 1x, a, 1x, a, 1x, es17.9e3)') 'timediff', 
     :      ts(i), te(i), t
      end do
! skipcmnt on three small files
      do k = 1, 3
        open(unit=31, file='../data/drv1_util_in.txt', 
     :       status='replace')
        if (k == 1) then
          write(31,'(a)') '! comment one'
          write(31,'(a)') '   | indented bar'
          write(31,'(a)') '!'
          write(31,'(a)') 'data line'
          write(31,'(a)') '! after data'
        else if (k == 2) then
          write(31,'(a)') 'first line is always taken'
          write(31,'(a)') 'data'
        else
          write(31,'(a)') '  ! leading blank then bang'
          write(31,'(a)') '!x'
          write(31,'(a)') '|y'
          write(31,'(a)') '   '
          write(31,'(a)') 'z'
        end if
        close(31)
        open(unit=31, file='../data/drv1_util_in.txt', status='old')
        call skipcmnt(31, cm, nc)
        nxt = ' '
        read(31, '(a)') nxt
        call trim_c(nxt, nn)
        write(30, '(a, 1x, i2)') 'skip', nc
        do j = 1, nc
          call trim_c(cm(j), nj)
          write(30, '(a, 1x, a)') 'comment', '|'//cm(j)(1:nj)//'|'
        end do
        write(30, '(a, 1x, a)') 'next', '|'//nxt(1:nn)//'|'
        close(31)
      end do
      open(unit=99, file='../data/drv1_util_u99.txt', status='replace')
      open(unit=98, file='../data/drv1_util_u98.txt', status='replace')
      open(unit=50, file='../data/drv1_util_u50.txt', status='replace')
      call get_lun(lun)
      write(30, '(a, 1x, i3)') 'lun', lun
      close(99)
      call get_lun(lun)
      write(30, '(a, 1x, i3)') 'lun', lun
      close(30)
      stop
      end

      include 'smsim_util_subs.for'
