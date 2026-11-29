! Driver for the stand-alone random-vibration routines: cl68_numrcl_int (qromb, trapzd, polint),
! qmidpnt (midpnt), PF_DK80eq2PDF, DK80eq2PDF, get_fup, bt12osc_eval_eq, drms_dex_f and
! bt12_td_rv_for_pga_or_pgv_f (ENA and WNA tables). Writes ../data/rv_units.txt, one
! "name value(s)" line per case (es17.9e3 for REAL). ENA_ABS_PARAMS (set by build_all.sh) names the
! params file that get_params reads with tdflag = .false. to load the BT tables.
      program test_rv_units
      character f*400
      call get_environment_variable('ENA_ABS_PARAMS', f)
      call get_params(trim(f), .false.)
      open(unit=20, file='../data/rv_units.txt', status='replace')
      call run_units(20)
      close(20)
      stop
      end

      subroutine run_units(nu)
      parameter (nan=9, nxi=6, nanz=7, nq=7)
      real ans(nan), xis(nxi), anzs(nanz), qs(nq)
      real v(60), zup, res, pf, tol, aa, bb
      real cl68_numrcl_int, DK80eq2PDF, drms_dex_f, bt12osc_eval_eq
      real bt12_td_rv_for_pga_or_pgv_f
      real xa(5), ya(5), y, dy, fup
      integer na
      character name*40
      external cl68_integrand
      common /clint/ xic, anc
      data ans /1.002, 2.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0, 5000.0/
      data xis /0.1, 0.5, 0.8, 0.95, 0.99, 0.999/
      data anzs /1.33, 2.0, 5.0, 20.0, 100.0, 500.0, 3000.0/
      data qs /0.001, 0.05, 0.1, 0.2, 0.5, 0.9, 1.0/
      include 'bt12osc.fi'
      include 'smsim.fi'

! cl68_numrcl_int: result and the (possibly reset) zup
      do i = 1, nan
        do j = 1, nxi
          zup = 10.0
          res = cl68_numrcl_int(ans(i), xis(j), zup)
          write(name,'(a,i0,a,i0)') 'cl68_', i, '_', j
          v(1) = ans(i)
          v(2) = xis(j)
          v(3) = res
          v(4) = zup
          call wr(nu, name, v, 4)
        end do
      end do
! zup input other than 10
      do k = 1, 3
        zup = 3.0*float(k)
        res = cl68_numrcl_int(50.0, 0.9, zup)
        write(name,'(a,i0)') 'cl68zup_', k
        v(1) = 3.0*float(k)
        v(2) = res
        v(3) = zup
        call wr(nu, name, v, 3)
      end do

! cl68_integrand at points (common set by the last cl68_numrcl_int call: an=50, xi=0.9)
      do k = 1, 8
        v(k) = cl68_integrand(0.5*float(k))
      end do
      call wr(nu, 'integrand_an50_xi0.9', v, 8)

! qmidpnt on the same integrand
      do i = 1, 3
        do j = 1, 3
          zup = 10.0
          res = cl68_numrcl_int(ans(2*i+1), xis(2*j), zup)
          call qmidpnt(cl68_integrand, 0.0, 5.0, s)
          write(name,'(a,i0,a,i0)') 'qmidpnt_', i, '_', j
          v(1) = ans(2*i+1)
          v(2) = xis(2*j)
          v(3) = s
          call wr(nu, name, v, 3)
        end do
      end do

! polint: cubic-ish data, extrapolate to 0
      do i = 1, 5
        xa(i) = 1.0/4.0**(i-1)
        ya(i) = 2.0 + 3.0*xa(i) - 0.5*xa(i)**2 + 0.1*xa(i)**3 + 0.01*xa(i)**4
      end do
      call polint(xa, ya, 5, 0.0, y, dy)
      v(1) = y
      v(2) = dy
      call polint(xa, ya, 5, 0.3, y, dy)
      v(3) = y
      v(4) = dy
      call wr(nu, 'polint', v, 4)

! PF_DK80eq2PDF and DK80eq2PDF
      do i = 1, nanz
        do j = 1, nq
          do it = 1, 3
            tol = 10.0**(-3.0 - float(it))
            call PF_DK80eq2PDF(anzs(i), qs(j), tol, na, pf)
            write(name,'(a,i0,a,i0,a,i0)') 'pf_', i, '_', j, '_', it
            v(1) = anzs(i)
            v(2) = qs(j)
            v(3) = tol
            v(4) = float(na)
            v(5) = pf
            call wr(nu, name, v, 5)
          end do
          write(name,'(a,i0,a,i0)') 'pdf_', i, '_', j
          do k = 1, 12
            v(k) = DK80eq2PDF(0.5*float(k), qs(j), anzs(i))
          end do
          call wr(nu, name, v, 12)
        end do
      end do

! get_fup (output goes to a scratch unit)
      open(unit=77, status='scratch')
      do i = 1, 3
        do j = 1, 3
          do k = 1, 3
            fm = 10.0*float(i)
            if (i == 3) fm = 0.0
            akap = 0.03*float(j-1)
            amc = 10.0**(-float(k))
            call get_fup(fm, akap, amc, 77, fup)
            write(name,'(a,i0,a,i0,a,i0)') 'fup_', i, '_', j, '_', k
            v(1) = fm
            v(2) = akap
            v(3) = amc
            v(4) = fup
            call wr(nu, name, v, 4)
          end do
        end do
      end do
      close(77)

! BT tables: dimensions and the grids, then evaluations
      v(1) = float(nm4BT12ena)
      v(2) = float(nr4BT12ena)
      v(3) = float(nm4BT12wna)
      v(4) = float(nr4BT12wna)
      call wr(nu, 'bt_dims', v, 4)

! bt12osc_eval_eq at a few coefficient sets and per_dex, damp
      do i = 1, 6
        aa = 0.1*float(i)
        do k = 1, 7
          v(k) = bt12osc_eval_eq(0.01*10.0**(0.5*float(k)), 0.05,
     :       1.0+aa, -0.3*aa, 2.0, 0.5, 0.7, 1.5, 0.4, twopi)
        end do
        write(name,'(a,i0)') 'evaleq_', i
        call wr(nu, name, v, 7)
      end do

! drms_dex_f and bt12_td_rv: M from below the table to above, R from below to above.
      do iw = 1, 2
        do im = 1, 9
          amm = 3.8 + 0.5*float(im-1)
          if (im == 1) amm = 3.0
          do ir = 1, 8
            rr = 1.0*10.0**(0.4*float(ir-1))
            if (ir == 8) rr = 3000.0
            do id = 1, 2
              dmp = 0.02 + 0.03*float(id-1)
              do ip = 1, 5
                pd = 0.003*10.0**(float(ip-1))
                if (iw == 1) then
                  dd = drms_dex_f(pd, amm, rr, dmp, twopi, -9.99,
     :               nm4bt12ena, nr4bt12ena, m4bt12ena, logr4bt12ena,
     :               c1bt12ena, c2bt12ena, c3bt12ena, c4bt12ena,
     :               c5bt12ena, c6bt12ena, c7bt12ena)
                else
                  dd = drms_dex_f(pd, amm, rr, dmp, twopi, -9.99,
     :               nm4bt12wna, nr4bt12wna, m4bt12wna, logr4bt12wna,
     :               c1bt12wna, c2bt12wna, c3bt12wna, c4bt12wna,
     :               c5bt12wna, c6bt12wna, c7bt12wna)
                end if
                write(name,'(a,i0,a,i0,a,i0,a,i0,a,i0)') 'drms_', iw, '_',
     :             im, '_', ir, '_', id, '_', ip
                v(1) = pd
                v(2) = amm
                v(3) = rr
                v(4) = dmp
                v(5) = dd
                call wr(nu, name, v, 5)
              end do
            end do
            if (iw == 1) then
              t1 = bt12_td_rv_for_pga_or_pgv_f(amm, rr, -9.99,
     :           nm4bt12ena, nr4bt12ena, m4bt12ena, logr4bt12ena,
     :           td_rv_pga_ena)
              t2 = bt12_td_rv_for_pga_or_pgv_f(amm, rr, -9.99,
     :           nm4bt12ena, nr4bt12ena, m4bt12ena, logr4bt12ena,
     :           td_rv_pgv_ena)
            else
              t1 = bt12_td_rv_for_pga_or_pgv_f(amm, rr, -9.99,
     :           nm4bt12wna, nr4bt12wna, m4bt12wna, logr4bt12wna,
     :           td_rv_pga_wna)
              t2 = bt12_td_rv_for_pga_or_pgv_f(amm, rr, -9.99,
     :           nm4bt12wna, nr4bt12wna, m4bt12wna, logr4bt12wna,
     :           td_rv_pgv_wna)
            end if
            write(name,'(a,i0,a,i0,a,i0)') 'tdrv_', iw, '_', im, '_', ir
            v(1) = amm
            v(2) = rr
            v(3) = t1
            v(4) = t2
            call wr(nu, name, v, 4)
          end do
        end do
      end do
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
