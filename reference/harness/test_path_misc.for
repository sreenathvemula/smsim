! Driver for small routines with their own input grids: h4rjb2rrup_f (cases 0, 1, 2 with both
! mechanisms), locate (interior, edge and tie values), harmoscf (idva 0, 1, 2), poles_zeros_response
! (Wood-Anderson poles), gsprd_func and gsprd_sub (three segments, magnitude-dependent slope), and
! gsprd_generalized_stafford. Output: ../data/path_misc.txt.
      program test_path_misc
      parameter (nm=8, nx=12, nf=40, nrr=9)
      real mags(nm), h(nm), xx(5), xs(nx), j4(nx), fr(nf), rr(nrr)
      real out(nf), rlow(3), a_s(3), b_s(3), m_s(3), slope, gs, g2(nrr)
      real mech, hh, amp, phase, harmoscf, gsprd_func
      complex sp(2)
      integer jj
      data mags /3.0, 3.75, 4.5, 5.5, 6.0, 7.0, 7.5, 8.0/
      data xx /1.0, 2.0, 4.0, 8.0, 16.0/
      data xs /1.0, 1.5, 2.0, 3.9, 4.0, 4.1, 8.0, 12.0, 15.9, 16.0,
     :         2.0001, 7.9999/
      data rr /0.5, 1.0, 3.0, 5.0, 12.0, 30.0, 75.0, 120.0, 500.0/
      data rlow /1.0, 10.0, 70.0/
      data a_s /-1.0, 0.0, -0.5/
      data b_s /0.1, 0.05, 0.0/
      data m_s /6.0, 6.0, 6.0/

      open(unit=20, file='../data/path_misc.txt', status='replace')
      call wr(20, 'mags', mags, nm)

      do icase = 0, 2
        do imech = 1, 2
          mech = 1.0
          if (imech == 2) mech = 3.0
          do i = 1, nm
            call h4rjb2rrup_f(10.0, mags(i), icase, mech, 3.75, 8.0,
     :           7.5, 0.0, 0.0, -1.706666667, 0.303407407, hh)
            h(i) = hh
          end do
          call wr(20, 'h4_'//char(48+icase)//char(48+imech), h, nm)
        end do
      end do

      call wr(20, 'xx', xx, 5)
      call wr(20, 'xs', xs, nx)
      do i = 1, nx
        call locate(xx, 5, xs(i), jj)
        j4(i) = float(jj)
      end do
      call wr(20, 'locate', j4, nx)

      do i = 1, nf
        fr(i) = 10.0**(-1.0 + 2.0*float(i-1)/float(nf-1))
      end do
      call wr(20, 'freqs', fr, nf)
      do idva = 0, 2
        do i = 1, nf
          out(i) = harmoscf(fr(i), 1.3, 0.05, idva)
        end do
        call wr(20, 'harmoscf_'//char(48+idva), out, nf)
      end do

      sp(1) = cmplx(-5.41925, -5.68479)
      sp(2) = cmplx(-5.41925, +5.68479)
      do idva = 0, 2
        do i = 1, nf
          call poles_zeros_response(fr(i), 2.5, 2, 2, sp, idva,
     :                              amp, phase)
          out(i) = amp
        end do
        call wr(20, 'pz_amp_'//char(48+idva), out, nf)
        do i = 1, nf
          call poles_zeros_response(fr(i), 2.5, 2, 2, sp, idva,
     :                              amp, phase)
          out(i) = phase
        end do
        call wr(20, 'pz_phase_'//char(48+idva), out, nf)
      end do

      call wr(20, 'rr', rr, nrr)
      do im = 1, nm
        do i = 1, nrr
          out(i) = gsprd_func(rr(i), 1.0, 3, rlow, a_s, b_s, m_s,
     :                        mags(im))
          call gsprd_sub(rr(i), 1.0, 3, rlow, a_s, b_s, m_s, mags(im),
     :                   slope, gs)
          out(nrr+i) = gs
          out(2*nrr+i) = slope
          call gsprd_generalized_stafford(rr(i), 1.0, -1.16, 50.0,
     :                                    -0.5, 2.0, g2(i))
          out(3*nrr+i) = g2(i)
        end do
        call wr(20, 'gsprd_'//char(48+im), out, 4*nrr)
      end do
      close(20)
      stop
      end

      subroutine wr(nu, name, a, n)
      character name*(*)
      real a(*)
      write(nu,'(a,1x,*(es17.9e3,1x))') trim(name), (a(i), i=1,n)
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
