! Driver for FORK (td_subs_from_make_file.for). For n = 8 ... 65536 and signi = -1, +1 it writes to
! ../data/fas_td_fork.bin (stream, float32 and int32): n, x(n) complex (re, im interleaved),
! fork(x, -1), fork(x, +1).
      program test_fas_td_fork
      parameter (nmax=65536)
      complex x(nmax), y(nmax)
      integer ns(6), iseed
      data ns /8, 16, 64, 1024, 8192, 65536/
      open(unit=30, file='../data/fas_td_fork.bin', access='stream',
     :     form='unformatted', status='replace')
      iseed = -31
      do k = 1, 6
        n = ns(k)
        do i = 1, n
          x(i) = cmplx(ran1(iseed) - 0.5, 0.3*(ran1(iseed) - 0.5))
        end do
        write(30) n
        write(30) (x(i), i=1,n)
        do i = 1, n
          y(i) = x(i)
        end do
        call fork(n, y, -1.0)
        write(30) (y(i), i=1,n)
        do i = 1, n
          y(i) = x(i)
        end do
        call fork(n, y, +1.0)
        write(30) (y(i), i=1,n)
      end do
      close(30)
      stop
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
