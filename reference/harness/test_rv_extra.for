! Driver for gm_rv cases that test_rv.for does not cover:
!   mode dur4n : the dur4n block of get_motion (switched off by iflag = 0; build_rv_extra.sh compiles this
!                program against a copy of smsim_subs_for_rv_programs.for with iflag = 1).
!   mode stale : osc_crrctn = 6 (no branch in get_motion: trms and avib keep the previous call's values),
!                first after valid calls and, in mode fresh, as the very first call (COMMON is zero).
!   mode iaorins3 : gm_rv with iaorins = 3 (WWSSN-SP branch of gm_rv, fosc = 0.5*(1/1 + 1/0.75)).
!   mode edge  : M and Rps outside the BT tables, with the screen messages of drms_dex_f and
!                bt12_td_rv_for_pga_or_pgv_f (standard output goes to ../data/rv_extra_<label>_<mode>.out).
! Usage: test_rv_extra.exe <label> <params file> <mode>. Writes ../data/rv_extra_<label>_<mode>.txt
      program test_rv_extra
      character label*60, pfile*400, mode*20, outf*400
      call get_command_argument(1, label)
      call get_command_argument(2, pfile)
      call get_command_argument(3, mode)
      call get_params(trim(pfile), .false.)
      outf = '../data/rv_extra_'//trim(label)//'_'//trim(mode)//'.txt'
      open(unit=20, file=trim(outf), status='replace')
      open(unit=77, status='scratch')
      call run_extra(20, trim(mode))
      close(20)
      stop
      end

      subroutine setup_mr(am, rr)
      real am, rr, rmod_calc
      include 'bt12osc.fi'
      include 'smsim.fi'
      amag = am
      am0 = 10.**(1.5*amag + 16.05)
      r = rr
      rmod = rmod_calc(r, amag,
     :   iflag_f_ff, nlines_f_ff,
     :   c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :   c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :   c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
      new_mr = .true.
      return
      end

      subroutine one(nu, name, gm)
      character name*(*)
      real v(60), gm
      call pack(v, n, gm)
      call wr(nu, name, v, n)
      return
      end

      subroutine run_extra(nu, mode)
      character mode*(*), name*40, label_*60

      real gm, fup, v(10), y1(50), dy1(50), freq, amom_rv
      include 'bt12osc.fi'
      include 'smsim.fi'
      call get_command_argument(1, label_)
      if (mode /= 'fup') call get_fup(fm, akappa, amp_cutoff, 77, fup)
      damp = 0.05
      if (mode == 'dur4n') then
        do im = 1, 2
          do ir = 1, 2
            call setup_mr(4.5 + float(im), 20.0*float(ir)**2)
            iaorins = 1
            do idv = 0, 2
              idva = idv
              call gm_rv(gm)
              write(name,'(a,3(i0,a))') 'gm_', im, '_', ir, '_', idv
              call one(nu, name, gm)
            end do
            iaorins = 2
            do ip = 1, 3
              idva = 0
              perosc = 0.1 * 7.0**(ip-1)
              call gm_rv(gm)
              write(name,'(a,4(i0,a))') 'osc_', im, '_', ir, '_', ip
              call one(nu, name, gm)
            end do
          end do
        end do
      else if (mode == 'stale') then
        call setup_mr(5.0, 20.0)
        iaorins = 2
        idva = 0
        perosc = 0.5
        call gm_rv(gm)
        call one(nu, 'valid', gm)
        osc_crrctn = 6
        perosc = 0.2
        call gm_rv(gm)
        call one(nu, 'osc6_after_valid', gm)
        perosc = 2.0
        call setup_mr(6.0, 50.0)
        call gm_rv(gm)
        call one(nu, 'osc6_again', gm)
      else if (mode == 'amom') then
        call setup_mr(5.5, 30.0)
        iaorins = 1
        idva = 2
        call spect_scale()
        call const_am0_gsprd()
        do k = 1, 4
          imom = k - 1
          if (k == 4) imom = 4
          v(k) = amom_rv(imom)
        end do
        call wr(nu, 'amom_rv', v, 4)
        do k = 1, 3
          imom = k - 1
          freq = 0.5*float(4**(k-1)) + 0.25
          y1(1) = 0.0
          call derivs(freq, y1, dy1)
          v(k) = dy1(1)
        end do
        imom = 4
        call derivs(0.0, y1, dy1)
        v(4) = dy1(1)
        call wr(nu, 'derivs', v, 4)
      else if (mode == 'fup') then
        open(unit=78, file='../data/rv_extra_'//trim(label_)//'_fup_nu.txt', status='replace')
        call get_fup(fm, akappa, amp_cutoff, 78, fup)
        close(78)
        v(1) = fup
        call wr(nu, 'fup', v, 1)
      else if (mode == 'fresh') then
        call setup_mr(5.0, 20.0)
        iaorins = 2
        idva = 0
        osc_crrctn = 6
        perosc = 0.5
        call gm_rv(gm)
        call one(nu, 'osc6_first', gm)
      else if (mode == 'iaorins3') then
        call setup_mr(5.0, 20.0)
        iaorins = 3
        idva = 2
        perosc = -2.0
        call gm_rv(gm)
        call one(nu, 'wwssn_5_20', gm)
        call setup_mr(6.5, 60.0)
        call gm_rv(gm)
        call one(nu, 'wwssn_65_60', gm)
      else if (mode == 'edge') then
        iaorins = 1
        call setup_mr(8.5, 20.0)
        do idv = 1, 2
          idva = idv
          call gm_rv(gm)
          write(name,'(a,i0)') 'edgeM_', idv
          call one(nu, name, gm)
        end do
        iaorins = 2
        idva = 0
        perosc = 0.5
        call gm_rv(gm)
        call one(nu, 'edgeM_osc', gm)
        iaorins = 1
        call setup_mr(5.0, 3000.0)
        do idv = 1, 2
          idva = idv
          call gm_rv(gm)
          write(name,'(a,i0)') 'edgeR_', idv
          call one(nu, name, gm)
        end do
        iaorins = 2
        idva = 0
        call gm_rv(gm)
        call one(nu, 'edgeR_osc', gm)
      end if
      return
      end

! Pack the values gm_rv leaves in COMMON (and gmsim) into v(1:n): the values of test_rv.for and the dur4n block.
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
      v(34) = ane_dur4n_trms
      v(35) = anz_dur4n_trms
      v(36) = pk_rms_cl_eq68_dur4n_trms
      v(37) = pk_cl_eq68_dur4n_trms
      v(38) = pk_rms_dk_2_dur4n_trms
      v(39) = pk_dk_2_dur4n_trms
      v(40) = dur4n
      n = 40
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
