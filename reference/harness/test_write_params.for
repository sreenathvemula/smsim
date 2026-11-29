! Driver for write_params and banner: reads a params file with the original get_params and writes the
! original write_params output to ../data/write_params/<label>_<td|rv>.txt.
! Usage: test_write_params.exe label params_file T|F working_folder
! The working folder is where get_params looks for the Trms4osc pars files (tdflag = F).
      program test_write_params
      character label*60, f*500, td*4, wd*500, outf*600
      logical tdflag
      integer istat
      call get_command_argument(1, label)
      call get_command_argument(2, f)
      call get_command_argument(3, td)
      call get_command_argument(4, wd)
      tdflag = (td(1:1) == 'T')
      if (tdflag) then
        outf = '../data/write_params/'//trim(label)//'_td.txt'
      else
        outf = '../data/write_params/'//trim(label)//'_rv.txt'
      end if
      open(unit=20, file=trim(outf), status='replace')
      istat = chdir(trim(wd))
      call get_params(trim(f), tdflag)
      call banner(20)
      call write_params(20, tdflag)
      close(20)
      stop
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
