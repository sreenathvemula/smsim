! Driver for the spectrum routines. One run handles one params file:
!   test_spect.exe <label> <params file>
! It calls get_params, then for a grid of magnitude and distance calls the original rmod_calc,
! spect_scale, const_am0_gsprd, spect_amp and each factor spect_amp multiplies, on 100 log-spaced
! frequencies, and writes ../data/spect_<label>.txt as "name value(s)" lines (es17.9e3, REAL
! round-trips). One process per params file is needed because q keeps first-call SAVE values.
! The cases are listed in test_spect.cases (label and path under SMSIM_DIR, one per line).
      program test_spect
      character label*60, pfile*400, outf*400
      call get_command_argument(1, label)
      call get_command_argument(2, pfile)
      call get_params(trim(pfile), .true.)
      outf = '../data/spect_'//trim(label)//'.txt'
      open(unit=20, file=trim(outf), status='replace')
      call run_grid(20)
      close(20)
      stop
      end

      subroutine run_grid(nu)
      parameter (nm=4, nr=6, nf=100)
      real mags(nm), dists(nr), fr(nf), h4, mech, tr1, trref
      real v(nf,8), a1(nf), a2(nf), a3(nf), a4(nf), a5(nf)
      real dursource, durpath, rmod_calc, spect_amp, spect_shape
      real crustal_amp_factor, buttrlcf, high_cut_filter, dimin, q
      real gsprd_freq
      character name*40
      data mags /3.5, 5.0, 6.0, 7.5/
      data dists /1.0, 10.0, 20.0, 50.0, 150.0, 400.0/
      include 'bt12osc.fi'
      include 'smsim.fi'

      do i = 1, nf
        fr(i) = 10.0**(-2.0 + 4.0*float(i-1)/float(nf-1))
      end do
      write(nu,'(a,1x,*(i0,1x))') 'dims', nm, nr, nf
      call wr(nu, 'mags', mags, nm)
      call wr(nu, 'dists', dists, nr)
      call wr(nu, 'freqs', fr, nf)

      do im = 1, nm
        do ir = 1, nr
          amag = mags(im)
          rjb = dists(ir)
          mech = 1.0
          call h4rjb2rrup_f(rjb, amag, 1, mech, 3.75, 8.0, 7.5, 0.0,
     :                      0.0, -1.706666667, 0.303407407, h4)
          h4rjb2rrup = h4
          rrup = sqrt(rjb**2 + h4**2)
          r = rrup
          rmod = rmod_calc(r, amag, iflag_f_ff, nlines_f_ff,
     :       c1_log10_f_ff, c2_log10_f_ff, mh_f_ff,
     :       c3_log10_f_ff, c4_log10_f_ff, m1t_f_ff, m2t_f_ff,
     :       c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff, f_ff)
          call spect_scale()
          dursource_calc = dursource(w_fa, fa, w_fb, fb)
          durpath_calc = durpath(rmod, nknots, rdur, dur, slast,
     :                           numsource, amag)
          call const_am0_gsprd()

          write(name,'(a,i0,a,i0)') 'scal_', im, '_', ir
          v(1,1) = h4
          v(2,1) = rrup
          v(3,1) = rmod
          v(4,1) = f_ff
          v(5,1) = am0
          v(6,1) = stress
          v(7,1) = fa
          v(8,1) = fb
          v(9,1) = am0b_m0
          v(10,1) = dursource_calc
          v(11,1) = durpath_calc
          v(12,1) = const
          v(13,1) = freq_indep_factor
          v(14,1) = gsprd
          v(15,1) = slope
          call wr(nu, name, v(1,1), 15)

          iaorins = 1
          idva = 2
          do i = 1, nf
            a1(i) = spect_amp(fr(i))
            v(i,1) = buttrlcf(fr(i), fcut, norder)
            v(i,2) = high_cut_filter(fr(i))
            v(i,3) = spect_shape(fr(i), fa, fb, pf_a, pd_a, pf_b, pd_b,
     :                           am0b_m0, numsource)
            v(i,4) = crustal_amp_factor(fr(i), namps, famp, amp, 2)
            v(i,5) = dimin(fr(i))
            v(i,6) = q(fr(i))
            v(i,7) = 1.0
            if (i_gsprd_option > 0 .and. i_gsprd_option < 6) then
              tr1 = r1_dmb_gsprd
              trref = r_ref
              v(i,7) = gsprd_freq(fr(i), rmod, trref, i_gsprd_option,
     :           tr1, pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf,
     :           pgsprd_r_gt_r1, ft1_dmb_gsprd, ft2_dmb_gsprd)
            end if
            v(i,8) = kappa_f(amag)
          end do
          write(name,'(a,i0,a,i0)') 'amp_', im, '_', ir
          call wr(nu, name, a1, nf)
          write(name,'(a,i0,a,i0)') 'butt_', im, '_', ir
          call wr(nu, name, v(1,1), nf)
          write(name,'(a,i0,a,i0)') 'hcut_', im, '_', ir
          call wr(nu, name, v(1,2), nf)
          write(name,'(a,i0,a,i0)') 'shape_', im, '_', ir
          call wr(nu, name, v(1,3), nf)
          write(name,'(a,i0,a,i0)') 'crust_', im, '_', ir
          call wr(nu, name, v(1,4), nf)
          write(name,'(a,i0,a,i0)') 'dimin_', im, '_', ir
          call wr(nu, name, v(1,5), nf)
          write(name,'(a,i0,a,i0)') 'q_', im, '_', ir
          call wr(nu, name, v(1,6), nf)
          write(name,'(a,i0,a,i0)') 'gsf_', im, '_', ir
          call wr(nu, name, v(1,7), nf)
          write(name,'(a,i0,a,i0)') 'kappa_', im, '_', ir
          call wr(nu, name, v(1,8), 1)

! instrument options and idva, at M 6 and 20 km only
          if (im == 3 .and. ir == 3) then
            iaorins = 1
            do idva = 0, 1
              do i = 1, nf
                a1(i) = spect_amp(fr(i))
              end do
              write(name,'(a,i0)') 'amp_i1_d', idva
              call wr(nu, name, a1, nf)
            end do
            iaorins = 2
            fosc = 1.0
            damp = 0.05
            do idva = 0, 2
              do i = 1, nf
                a1(i) = spect_amp(fr(i))
              end do
              write(name,'(a,i0)') 'amp_i2_d', idva
              call wr(nu, name, a1, nf)
            end do
            iaorins = 3
            idva = 2
            do i = 1, nf
              a1(i) = spect_amp(fr(i))
            end do
            call wr(nu, 'amp_i3', a1, nf)
            iaorins = 4
            idva = 2
            do i = 1, nf
              a1(i) = spect_amp(fr(i))
            end do
            call wr(nu, 'amp_i4', a1, nf)
            iaorins = 1
            idva = 2
          end if
        end do
      end do
      return
      end

! Write "name v1 v2 ..." with n values.
      subroutine wr(nu, name, a, n)
      character name*(*)
      real a(*)
      write(nu,'(a,1x,*(es17.9e3,1x))') trim(name), (a(i), i=1,n)
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
