! Driver for the messages and stops of get_params. Usage: test_params_msgs.exe <params file> T|F
! The messages go to standard output (build_closeout.sh redirects it to ../data/params_msgs/<label>.out).
      program test_params_msgs
      character f*500, td*4
      logical tdflag
      call get_command_argument(1, f)
      call get_command_argument(2, td)
      tdflag = (td(1:1) == 'T')
      call get_params(trim(f), tdflag)
      write(*,'(a)') ' get_params returned'
      stop
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
