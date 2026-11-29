! Driver for BJFV1V2F, CUBIC and SPINSF (smsim_subs_for_rv_programs.for; identical in the other copies).
! Writes ../data/tbl_rv_units.txt as "name values" lines: bjf rows (per v1 v2 value) and spinsf rows
! (f pp pg s hp hg value) and cubic rows (per value).
      program test_tbl_rv_units
      real pers(14), vs(2,6), fs(12)
      data pers /-1.0, 0.0, 0.01, 0.05, 0.1, 0.15, 0.5, 1.0, 1.9, 2.0,
     :           2.5, 5.0, 10.0, 0.099/
      data vs /310.0, 310.0, 760.0, 310.0, 310.0, 760.0, 0.0, 400.0,
     :         400.0, 0.0, 180.0, 1500.0/
      data fs /0.01, 0.1, 0.5, 1.0, 1.7, 2.5, 5.0, 10.0, 20.0, 50.0,
     :         0.05, 100.0/
      open(unit=30, file='../data/tbl_rv_units.txt', status='replace')
      do ip = 1, 14
        write(30, '(a, 1x, es17.9e3)') 'cubic', cubic(pers(ip)+2.0)
        do iv = 1, 6
          write(30, '(a, 3(1x,es17.9e3), 1x, es17.9e3)') 'bjf',
     :      pers(ip), vs(1,iv), vs(2,iv),
     :      bjfv1v2f(pers(ip), vs(1,iv), vs(2,iv))
        end do
      end do
      do i = 1, 12
        write(30, '(a, 7(1x,es17.9e3))') 'spinsf', fs(i), 1.0, 0.75,
     :      0.0, 0.49, 1.0, spinsf(fs(i), 1.0, 0.75, 0.0, 0.49, 1.0)
        write(30, '(a, 7(1x,es17.9e3))') 'spinsf', fs(i), 1.2, 0.9,
     :      0.1, 0.6, 0.8, spinsf(fs(i), 1.2, 0.9, 0.1, 0.6, 0.8)
      end do
      close(30)
      stop
      end

      include 'smsim_subs_for_rv_programs.for'
      include 'smsim_util_subs.for'
