! Driver for crustal_amps_interpolate_function (crustal_amps_interpolate_function.for) on the three
! tables written by make_reff_cases.py, for all four interpolation types, on a log-spaced grid of
! frequencies that also contains the table nodes and points outside the table.
! Output: ../data/crustal_amps_fn.txt, lines "CAF table interp f result".
      program test_crustal_amps_fn
      character cm(50)*100, fn*60
      character tabs(3)*10
      real famp(2000), amp(2000), fgrid(400), f, res
      real crustal_amps_interpolate_function
      data tabs /'amps_a.txt', 'amps_b.txt', 'amps_c.txt'/
      open(40,file='../data/crustal_amps_fn.txt',status='replace')
      do it = 1, 3
        write(fn,'(a,a)') '../data/crustal_amps_runs/', trim(tabs(it))
        open(21,file=trim(fn),status='old')
        call skipcmnt(21, cm, ncm)
        read(21,*) namps
        do i = 1, namps
          read(21,*) famp(i), amp(i)
        end do
        close(21)
        ng = 0
        do i = 1, 150
          ng = ng + 1
          fgrid(ng) = 0.001*10.0**(float(i-1)*alog10(500.0/0.001)/149.0)
        end do
        do i = 1, namps
          ng = ng + 1
          fgrid(ng) = famp(i)
          ng = ng + 1
          fgrid(ng) = 0.5*(famp(i) + famp(min(i+1,namps)))
        end do
        do ityp = 1, 4
          do i = 1, ng
            f = fgrid(i)
            res = crustal_amps_interpolate_function(f, namps, famp, amp,
     :                                              ityp)
            write(40,'(a,2i3,2(1x,es17.9e3))') 'CAF', it, ityp, f, res
          end do
        end do
      end do
      close(40)
      stop
      end
      include 'crustal_amps_interpolate_function.for'
      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
