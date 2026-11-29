! Driver for ran1 and gasdev. For each seed value it follows what a_ts_drvr does,
! iseed = -abs(seed) with REAL seed, then writes 20000 ran1 values, 20000 gasdev values, and a
! mixed run (1001 gasdev then 500 ran1 on the same iseed) to ../data/rng_<k>.txt, one value per
! line (es16.8 = 9 significant digits, enough to recover the float32 exactly).
! Section headers are lines starting with '#'.
      program test_rng
      real seeds(3), seed
      data seeds /123.0, 987.0, 42.9/
      do k = 1, 3
        seed = seeds(k)
        write(*,'(a,i1,a)') 'rng seed ', k, ' done'
        call one_seed(k, seed)
      end do
      stop
      end

      subroutine one_seed(k, seed)
      real seed, g, u
      character fn*40
      write(fn,'(a,i1,a)') '../data/rng_', k, '.txt'
      open(unit=21, file=trim(fn), status='replace')
      write(21,'(a,1x,i0)') '# iseed', -int(abs(seed))
      write(21,'(a)') '# ran1'
      iseed = -abs(seed)
      do i = 1, 20000
        u = ran1(iseed)
        write(21,'(es16.8e3)') u
      end do
      write(21,'(a)') '# gasdev'
      iseed = -abs(seed)
      do i = 1, 20000
        g = gasdev(iseed)
        write(21,'(es16.8e3)') g
      end do
      write(21,'(a)') '# mixed'
      iseed = -abs(seed)
      do i = 1, 1001
        g = gasdev(iseed)
        write(21,'(es16.8e3)') g
      end do
      do i = 1, 500
        u = ran1(iseed)
        write(21,'(es16.8e3)') u
      end do
      close(21)
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
