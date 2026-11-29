! poles_zeros_values with an instrument name it does not know: the Fortran program stops after a
! message on the screen. Standard output is sent to ../data/standalone_pzbad.txt to keep the message.
      program test_standalone_pzbad
      character t*20
      complex sp(12)
      open(6, file='../data/standalone_pzbad.txt', status='replace')
      t = 'xyz'
      call poles_zeros_values(t, gain, fgain, nz, np, sp)
      write(6,*) 'NOT REACHED'
      stop
      end
      include 'smsim_util_subs.for'
