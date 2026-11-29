      program test_ratios_listread
c Reads ratios_ctl/listread_in.txt with the list-directed READ of ratios_of_loop_program_output (6 values per
c read, iostat) and writes status and values to ../data/ratios/listread.txt. SKIP is the original.
      real dum(60)
      integer status
      open(unit=10,file='listread_in.txt',status='old')
      open(unit=11,file='listread.txt',status='unknown')
      call skip(10, 0)
      call skip(10, -3)
      do k = 1, 24
        dum = 0.0
        read(10,*,iostat=status) (dum(i), i=1,6)
        write(11,'(a,i3,a,i4)') 'read ', k, ' status ', status
        write(11,'(6es17.9e3)') (dum(i), i=1,6)
        if (status < 0) exit
      end do
      close(10)
      close(11)
      end
      include 'smsim_util_subs.for'
