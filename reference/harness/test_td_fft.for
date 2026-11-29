! Driver for realft and four1 (Numerical Recipes, as in td_subs_from_make_file.for).
! For n = 8 ... 131072 it writes to ../data/td_fft.bin (unformatted stream, float32 and int32):
!   n, x(n) [ran1 - 0.5], realft(x,+1), realft(realft(x,+1),-1), four1(x,n/2,+1), four1(x,n/2,-1)
      program test_td_fft
      parameter (nmax=131072)
      real x(nmax), y(nmax)
      integer ns(7), iseed
      data ns /8, 16, 64, 256, 1024, 8192, 131072/
      open(unit=30, file='../data/td_fft.bin', access='stream',
     :     form='unformatted', status='replace')
      iseed = -77
      do k = 1, 7
        n = ns(k)
        do i = 1, n
          x(i) = ran1(iseed) - 0.5
        end do
        write(30) n
        write(30) (x(i), i=1,n)
        do i = 1, n
          y(i) = x(i)
        end do
        call realft(y, n, +1)
        write(30) (y(i), i=1,n)
        call realft(y, n, -1)
        write(30) (y(i), i=1,n)
        do i = 1, n
          y(i) = x(i)
        end do
        call four1(y, n/2, +1)
        write(30) (y(i), i=1,n)
        do i = 1, n
          y(i) = x(i)
        end do
        call four1(y, n/2, -1)
        write(30) (y(i), i=1,n)
      end do
      close(30)
      stop
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
