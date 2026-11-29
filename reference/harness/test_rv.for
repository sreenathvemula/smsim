! Driver for gm_rv (get_motion, amom_rv, odeint, durations, oscillator corrections, peak factors).
! One process per params file:  test_rv.exe <label> <params file>   (cases in test_rv.cases)
! It reproduces what gm_rv_drvr does for each magnitude and distance: get_params(tdflag=.false.),
! get_fup, amag, am0, rmod_calc (rrup stays 0 in COMMON), then gm_rv for PGD, PGV, PGA (iaorins = 1,
! idva = 0, 1, 2) and for oscillators (iaorins = 2, idva = 0) at several periods and dampings.
! Writes ../data/rv_<label>.txt, one "name value(s)" line per run (es17.9e3, REAL round-trips).
      program test_rv
      character label*60, pfile*400, outf*400
      call get_command_argument(1, label)
      call get_command_argument(2, pfile)
      call get_params(trim(pfile), .false.)
      outf = '../data/rv_'//trim(label)//'.txt'
      open(unit=20, file=trim(outf), status='replace')
      open(unit=77, status='scratch')
      call run_rv(20)
      close(20)
      stop
      end

      subroutine run_rv(nu)
      parameter (nm=4, nr=3, nper=9, nd=2)
      real mags(nm), dists(nr), pers(nper), damps(nd)
      real rmod_calc, gm
      real v(50)
      character name*40
      data mags /4.0, 5.0, 6.0, 7.5/
      data dists /5.0, 20.0, 100.0/
      data pers /0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0/
      data damps /0.05, 0.02/
      include 'bt12osc.fi'
      include 'smsim.fi'

      call get_fup(fm, akappa, amp_cutoff, 77, fup)
      v(1) = fup
      v(2) = zup
      v(3) = eps_int
      v(4) = amp_cutoff
      v(5) = float(osc_crrctn)
      call wr(nu, 'fup', v, 5)

      do im = 1, nm
        do ir = 1, nr
          amag = mags(im)
          am0 = 10.**(1.5*amag + 16.05)
          r = dists(ir)
          rmod = rmod_calc(r, amag,
     :       iflag_f_ff, nlines_f_ff,
     :       c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :       c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :       c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
          new_mr = .true.

          iaorins = 1
          do idv = 0, 2
            idva = idv
            call gm_rv(gm)
            write(name,'(a,i0,a,i0,a,i0)') 'gm_', im, '_', ir, '_', idv
            call pack(v, n, gm)
            call wr(nu, name, v, n)
          end do

          do id = 1, nd
            damp = damps(id)
            iaorins = 2
            do ip = 1, nper
              idva = 0
              perosc = pers(ip)
              call gm_rv(gm)
              write(name,'(a,i0,a,i0,a,i0,a,i0)') 'osc_', im, '_', ir, '_',
     :            id, '_', ip
              call pack(v, n, gm)
              call wr(nu, name, v, n)
            end do
          end do
        end do
      end do

! Edge cases: outside the BT tables (M above 8, Rps above 1262 km), where gm_rv returns ynull for
! osc_crrctn 3 to 5 (oscillators and, for PGV and PGA, ground motion).
      do ie = 1, 2
        if (ie == 1) then
          amag = 8.5
          r = 20.0
        else
          amag = 5.0
          r = 3000.0
        end if
        am0 = 10.**(1.5*amag + 16.05)
        rmod = rmod_calc(r, amag,
     :     iflag_f_ff, nlines_f_ff,
     :     c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :     c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :     c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
        new_mr = .true.
        iaorins = 1
        do idv = 0, 2
          idva = idv
          call gm_rv(gm)
          write(name,'(a,i0,a,i0)') 'edge_', ie, '_', idv
          call pack(v, n, gm)
          call wr(nu, name, v, n)
        end do
        iaorins = 2
        damp = 0.05
        idva = 0
        perosc = 0.5
        call gm_rv(gm)
        write(name,'(a,i0,a)') 'edge_', ie, '_osc'
        call pack(v, n, gm)
        call wr(nu, name, v, n)
      end do
      return
      end

! Pack the values gm_rv leaves in COMMON (and gmsim) into v(1:n).
      subroutine pack(v, n, gm)
      real v(*), gm
      include 'bt12osc.fi'
      include 'smsim.fi'
      v(1) = gm
      v(2) = amom0
      v(3) = amom1
      v(4) = amom2
      v(5) = amom4
      v(6) = ane
      v(7) = anz
      v(8) = eps_rv
      v(9) = xi
      v(10) = deltay
      v(11) = deltay_prime
      v(12) = anz_prime
      v(13) = freq20
      v(14) = durex
      v(15) = dursource_calc
      v(16) = durpath_calc
      v(17) = trms
      v(18) = rms_from_get_motion
      v(19) = zup_used
      v(20) = pk_rms_cl_1
      v(21) = pk_rms_cl_2
      v(22) = pk_rms_cl_eq68
      v(23) = pk_cl_eq68
      v(24) = pk_rms_dk_2
      v(25) = pk_dk_2
      v(26) = pk_rms_dk80_eq2
      v(27) = pk_dk80_eq2
      v(28) = float(na_dk80_eq2)
      v(29) = arias_rv
      v(30) = avib
      v(31) = avib_bj84
      v(32) = avib_lp99
      v(33) = fosc
      v(34) = rmod
      v(35) = f_ff
      v(36) = fa
      v(37) = fb
      v(38) = am0
      n = 38
      return
      end

      subroutine wr(nu, name, a, n)
      character name*(*)
      real a(*)
      write(nu,'(a,1x,*(es17.9e3,1x))') trim(name), (a(i), i=1,n)
      return
      end

      include 'smsim_subs_for_rv_programs.for'
      include 'smsim_util_subs.for'
