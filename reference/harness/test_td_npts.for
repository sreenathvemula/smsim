! Driver for get_npts_for_td_calcs. One run handles one params file:
!   test_td_npts.exe <label> <params file>
! For M in 3.5, 5, 6, 7.5 and R in 1, 20, 100 km it follows a_ts_drvr (am0, rmod_calc, new_mr), calls
! Get_Npts_for_TD_Calcs and writes ../data/td_npts_<label>.txt. get_params is called again before each
! case because get_npts resets tshift in COMMON when the low-cut pad is longer.
      program test_td_npts
      character label*60, pfile*400, outf*400
      call get_command_argument(1, label)
      call get_command_argument(2, pfile)
      outf = '../data/td_npts_'//trim(label)//'.txt'
      open(unit=20, file=trim(outf), status='replace')
      call run_grid(20, trim(pfile))
      close(20)
      stop
      end

      subroutine run_grid(nu, pfile)
      character pfile*(*), name*40
      parameter (nm=4, nr=3)
      real mags(nm), dists(nr), v(10)
      real rmod_calc
      data mags /3.5, 5.0, 6.0, 7.5/
      data dists /1.0, 20.0, 100.0/
      include 'smsim.fi'
      do im = 1, nm
        do ir = 1, nr
          call get_params(pfile, .true.)
          amag = mags(im)
          r = dists(ir)
          am0 = 10.**(1.5*amag + 16.05)
          rmod = rmod_calc(r, amag, iflag_f_ff, nlines_f_ff,
     :       c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :       c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :       c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
          new_mr = .true.
          call Get_Npts_for_TD_Calcs(nstart, nstop, npw2, te, ntaper)
          v(1) = float(nstart)
          v(2) = float(nstop)
          v(3) = float(npw2)
          v(4) = te
          v(5) = float(ntaper)
          v(6) = rmod
          v(7) = dursource_calc
          v(8) = durpath_calc
          v(9) = durex
          v(10) = tshift
          write(name,'(a,i0,a,i0)') 'npts_', im, '_', ir
          write(nu,'(a,1x,*(es17.9e3,1x))') trim(name), (v(i), i=1,10)
        end do
      end do
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
