! DATETIME.FOR (get_date, get_time) with stand-ins for the Lahey subroutines DATE and TIME.
! gfortran has no DATE or TIME subroutine (no flag provides one: the link of the original file fails with
! undefined references to date_ and time_), so the stand-ins below define them. They return the formats that the
! port assumes for Lahey, mm/dd/yy and hh:mm:ss, for the instant given on the command line, and assign into the
! argument as Lahey would (a character*(*) dummy, blank padded or truncated by the Fortran assignment). What is
! tested is therefore the code of DATETIME.FOR (the call, the length handling of the argument), not the Lahey
! formats themselves, which are an assumption.
! Usage: test_datetime.exe yyyymmdd hhmmss ; output ../data/ff_rv/datetime_<yyyymmdd>_<hhmmss>.txt
      program test_datetime
      character a1*20, a2*20, fn*100
      character d8*8, d10*10, d5*5, t8*8, t11*11, t5*5
      common /instant/ a1, a2
      call get_command_argument(1, a1)
      call get_command_argument(2, a2)
      fn = '../data/ff_rv/datetime_' // trim(a1) // '_' // trim(a2) // '.txt'
      open(40,file=trim(fn),status='replace')
      call get_date(d8)
      call get_date(d10)
      call get_date(d5)
      call get_time(t8)
      call get_time(t11)
      call get_time(t5)
      write(40,'(a,a,a)') 'D8|', d8, '|'
      write(40,'(a,a,a)') 'D10|', d10, '|'
      write(40,'(a,a,a)') 'D5|', d5, '|'
      write(40,'(a,a,a)') 'T8|', t8, '|'
      write(40,'(a,a,a)') 'T11|', t11, '|'
      write(40,'(a,a,a)') 'T5|', t5, '|'
      close(40)
      end

      subroutine date(s)
      character s*(*), a1*20, a2*20
      common /instant/ a1, a2
      s = a1(5:6) // '/' // a1(7:8) // '/' // a1(3:4)
      return
      end

      subroutine time(s)
      character s*(*), a1*20, a2*20
      common /instant/ a1, a2
      s = a2(1:2) // ':' // a2(3:4) // ':' // a2(5:6)
      return
      end
      include 'DATETIME.FOR'
