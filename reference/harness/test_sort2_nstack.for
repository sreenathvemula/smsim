! Driver for the NSTACK branch of sort2 (smsim_util_subs.for): the statement
!     if(jstack.gt.NSTACK)pause 'NSTACK too small in sort2'
! With NSTACK = 50 the branch needs an adversarial array of about 3e8 elements (the stack holds the larger
! partition and the loop continues with the smaller one, so the depth is about log2(n/8) pairs). The driver is
! therefore built (build_ff_rv.sh) with a copy of sort2 in which only PARAMETER (M=7,NSTACK=50) is changed to
! a small NSTACK, found through the include path (build/ns<k>/sort2_only.for).
! Usage: test_sort2_nstack.exe <n> <kind> <output file>; kind 1 distinct pseudo-random keys, 2 many ties,
! 3 ascending, 4 descending. The output file holds sorted arr and brr and ends with DONE. If sort2 reaches the
! pause, gfortran writes PAUSE <text> to standard error and ends the program at the end of standard input
! (run with stdin from /dev/null), so DONE is missing.
      program test_sort2_nstack
      character c1*20, c2*20, fn*200
      real arr(20000), brr(20000)
      call get_command_argument(1, c1)
      call get_command_argument(2, c2)
      call get_command_argument(3, fn)
      read(c1,*) n
      read(c2,*) kind
      do i = 1, n
        if (kind .eq. 1) then
          arr(i) = float(mod(i*7919 + 13*i*i, 100003))/7.0
        else if (kind .eq. 2) then
          arr(i) = float(mod(i*7919 + 13*i*i, 17))
        else if (kind .eq. 3) then
          arr(i) = float(i)
        else
          arr(i) = float(n - i)
        end if
        brr(i) = float(i)
      end do
      open(40,file=trim(fn),status='replace')
      call sort2(n, arr, brr)
      do i = 1, n
        write(40,'(es17.9e3,1x,f8.0)') arr(i), brr(i)
      end do
      write(40,'(a)') 'DONE'
      close(40)
      stop
      end
      include 'sort2_only.for'
