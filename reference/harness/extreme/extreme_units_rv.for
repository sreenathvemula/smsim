! Extreme-argument calls of the random-vibration routines, one case per process:
!   extreme_units_rv.exe gmrv <label> M R iaorins idva perosc damp     (gm_rv / get_motion as gm_rv_drvr calls it)
!   extreme_units_rv.exe pf   <anz> <q> <tol>                         (PF_DK80eq2PDF)
!   extreme_units_rv.exe pdf  <pf> <q> <anz>                          (DK80eq2PDF)
!   extreme_units_rv.exe cl68 <an> <xi> <zup>                         (cl68_numrcl_int, cl68_integrand, qromb)
!   extreme_units_rv.exe fup  <fm> <akappa> <amp_cutoff>              (get_fup)
!   extreme_units_rv.exe drms <label> <per_dex> <M> <R> <damp>        (drms_dex_f, ENA and WNA tables)
!   extreme_units_rv.exe tdrv <label> <M> <R>                         (bt12_td_rv_for_pga_or_pgv_f, ENA and WNA tables)
! <label> names the params file $EXTREME_PARAMS/x_<label>.params (read with get_params, tdflag false).
! Output: one line "name v1 v2 ..." (es17.9e3 for REAL) on standard output.
      program extreme_units_rv
      character kind*20, label*80, pfile*400, pdir*300
      call get_command_argument(1, kind)
      if (trim(kind) == 'pf') then
        call do_pf()
        stop
      else if (trim(kind) == 'pdf') then
        call do_pdf()
        stop
      else if (trim(kind) == 'cl68') then
        call do_cl68()
        stop
      else if (trim(kind) == 'fup') then
        call do_fup()
        stop
      end if
      call get_command_argument(2, label)
      call get_environment_variable('EXTREME_PARAMS', pdir)
      pfile = trim(pdir)//'/x_'//trim(label)//'.params'
      call get_params(trim(pfile), .false.)
      if (trim(kind) == 'gmrv') call do_gmrv()
      if (trim(kind) == 'drms') call do_drms()
      if (trim(kind) == 'tdrv') call do_tdrv()
      stop
      end

      subroutine getarg_r(k, x)
      character a*80
      call get_command_argument(k, a)
      read(a, *) x
      return
      end

      subroutine do_pf()
      real anz, q, tol, pf, v(5)
      integer na
      call getarg_r(2, anz)
      call getarg_r(3, q)
      call getarg_r(4, tol)
      call PF_DK80eq2PDF(anz, q, tol, na, pf)
      v(1) = float(na)
      v(2) = pf
      call wr('pf', v, 2)
      return
      end

      subroutine do_pdf()
      real pf, q, anz, v(5), DK80eq2PDF
      call getarg_r(2, pf)
      call getarg_r(3, q)
      call getarg_r(4, anz)
      v(1) = DK80eq2PDF(pf, q, anz)
      call wr('pdf', v, 1)
      return
      end

      subroutine do_cl68()
      real an, xi, zup, v(10), res, cl68_numrcl_int, cl68_integrand
      external cl68_integrand
      common /clint/ xic, anc
      call getarg_r(2, an)
      call getarg_r(3, xi)
      call getarg_r(4, zup)
      res = cl68_numrcl_int(an, xi, zup)
      v(1) = res
      v(2) = zup
      call wr('cl68', v, 2)
      return
      end

      subroutine do_fup()
      real fm, akap, amc, fup, v(5)
      include 'bt12osc.fi'
      include 'smsim.fi'
      call getarg_r(2, fm)
      call getarg_r(3, akap)
      call getarg_r(4, amc)
      open(unit=77, status='scratch')
      call get_fup(fm, akap, amc, 77, fup)
      v(1) = fup
      call wr('fup', v, 1)
      return
      end

      subroutine do_gmrv()
      real amag_in, r_in, per_in, damp_in, x, rmod_calc, gm, v(60)
      include 'bt12osc.fi'
      include 'smsim.fi'
      call getarg_r(3, amag_in)
      call getarg_r(4, r_in)
      call getarg_r(5, x)
      kia = nint(x)
      call getarg_r(6, x)
      kidva = nint(x)
      call getarg_r(7, per_in)
      call getarg_r(8, damp_in)
      open(unit=77, status='scratch')
      call get_fup(fm, akappa, amp_cutoff, 77, fup)
      amag = amag_in
      am0 = 10.**(1.5*amag + 16.05)
      r = r_in
      rmod = rmod_calc(r, amag,
     :       iflag_f_ff, nlines_f_ff,
     :       c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :       c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :       c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
      new_mr = .true.
      iaorins = kia
      idva = kidva
      damp = damp_in
      perosc = per_in
      call gm_rv(gm)
      call pack(v, n, gm)
      call wr('gmrv', v, n)
      return
      end

      subroutine do_drms()
      real per_dex, amm, rr, dmp, v(10), drms_dex_f
      include 'bt12osc.fi'
      include 'smsim.fi'
      call getarg_r(3, per_dex)
      call getarg_r(4, amm)
      call getarg_r(5, rr)
      call getarg_r(6, dmp)
      v(1) = drms_dex_f(per_dex, amm, rr, dmp, twopi, -9.99,
     :   nm4bt12ena, nr4bt12ena, m4bt12ena, logr4bt12ena,
     :   c1bt12ena, c2bt12ena, c3bt12ena, c4bt12ena,
     :   c5bt12ena, c6bt12ena, c7bt12ena)
      v(2) = drms_dex_f(per_dex, amm, rr, dmp, twopi, -9.99,
     :   nm4bt12wna, nr4bt12wna, m4bt12wna, logr4bt12wna,
     :   c1bt12wna, c2bt12wna, c3bt12wna, c4bt12wna,
     :   c5bt12wna, c6bt12wna, c7bt12wna)
      call wr('drms', v, 2)
      return
      end

      subroutine do_tdrv()
      real amm, rr, v(10), bt12_td_rv_for_pga_or_pgv_f
      include 'bt12osc.fi'
      include 'smsim.fi'
      call getarg_r(3, amm)
      call getarg_r(4, rr)
      v(1) = bt12_td_rv_for_pga_or_pgv_f(amm, rr, -9.99,
     :   nm4bt12ena, nr4bt12ena, m4bt12ena, logr4bt12ena, td_rv_pga_ena)
      v(2) = bt12_td_rv_for_pga_or_pgv_f(amm, rr, -9.99,
     :   nm4bt12ena, nr4bt12ena, m4bt12ena, logr4bt12ena, td_rv_pgv_ena)
      v(3) = bt12_td_rv_for_pga_or_pgv_f(amm, rr, -9.99,
     :   nm4bt12wna, nr4bt12wna, m4bt12wna, logr4bt12wna, td_rv_pga_wna)
      v(4) = bt12_td_rv_for_pga_or_pgv_f(amm, rr, -9.99,
     :   nm4bt12wna, nr4bt12wna, m4bt12wna, logr4bt12wna, td_rv_pgv_wna)
      call wr('tdrv', v, 4)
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

      subroutine wr(name, a, n)
      character name*(*)
      real a(*)
      write(*,'(a,1x,*(es17.9e3,1x))') trim(name), (a(i), i=1,n)
      return
      end

      include 'smsim_subs_for_rv_programs.for'
      include 'smsim_util_subs.for'
