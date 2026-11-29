! Driver for the STOP statements (with their messages) of the routines in td_subs_from_make_file.for.
! Usage: test_stops.exe <case> <params file>; one process per case, standard output goes to
! ../data/stops/<case>.out (build_closeout.sh). Each case reaches one STOP.
      program test_stops
      character c*30, f*500
      real v, fa0, fb0
      include 'bt12osc.fi'
      include 'smsim.fi'
      call get_command_argument(1, c)
      call get_command_argument(2, f)
      call get_params(trim(f), .true.)
      amag = 5.0
      r = 20.0
      select case (trim(c))
      case ('numsource_scale')
        call spect_scale()
      case ('numsource_shape')
        v = spect_shape(1.0, 1.0, 1.0, 2.0, 1.0, 0.0, 0.0, 0.0, 99)
      case ('source12_lowstress')
        call spect_scale()
      case ('hcut_bad')
        itype_hcfilt = 5
        v = high_cut_filter(30.0)
      case ('rmod_nlines')
        nlines_f_ff = 7
        v = rmod_calc(r, amag, iflag_f_ff, nlines_f_ff,
     :     c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :     c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :     c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
      case ('rmod_iflag')
        iflag_f_ff = 5
        v = rmod_calc(r, amag, iflag_f_ff, nlines_f_ff,
     :     c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :     c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :     c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
      case ('h4_case')
        call h4rjb2rrup_f(10.0, 6.0, 9, 1.0, 3.75, 8.0, 7.5, 0.0,
     :                    0.0, -1.7, 0.3, v)
      case ('gsprd0')
        v = gsprd_freq(1.0, 20.0, 1.0, 0, 10.0, 0.0, 0.0, 0.0, 1.0, 4.0)
      case ('gsprd8')
        v = gsprd_freq(1.0, 20.0, 1.0, 8, 10.0, 0.0, 0.0, 0.0, 1.0, 4.0)
      case ('npts')
        am0 = 10.**(1.5*amag + 16.05)
        rmod = rmod_calc(r, amag, iflag_f_ff, nlines_f_ff,
     :     c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :     c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :     c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
        call spect_scale()
        call get_npts_for_td_calcs(nstart, nstop, npw2, te, ntaper)
      case ('polint_den0')
        call t_polint()
      case ('qromb_steps')
        call t_qromb()
      case ('qmidpnt_steps')
        call t_qmidpnt()
      case ('odeint_steps')
        call t_odeint(1.0e-3, 0.0)
      case ('odeint_hmin')
        call t_odeint(1.0e-6, 1.0e-3)
      case ('error')
        call error(' a message passed to error')
      end select
      write(*,'(a)') ' reached the end'
      stop
      end

      real function fxinv(x)
      fxinv = 1.0/x
      return
      end

      subroutine dsq(x, y, dydx)
      real x, y(*), dydx(*)
      dydx(1) = y(1)*y(1)
      return
      end

      subroutine t_polint()
      real xa(4), ya(4), y, dy
      data xa /1.0, 2.0, 2.0, 3.0/
      data ya /1.0, 4.0, 4.5, 9.0/
      call polint(xa, ya, 4, 2.5, y, dy)
      return
      end

      subroutine t_qromb()
      real fxinv, ss
      external fxinv
      call qromb(fxinv, 0.0, 1.0, ss)
      return
      end

      subroutine t_qmidpnt()
      real fxinv, ss
      external fxinv
      call qmidpnt(fxinv, 0.0, 1.0, ss)
      return
      end

      subroutine t_odeint(eps, hmin)
      real eps, hmin, ys(1)
      external dsq
      ys(1) = 1.0
      call odeint(ys, 1, 0.0, 2.0, eps, 0.1, hmin, nok, nbad, dsq)
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
