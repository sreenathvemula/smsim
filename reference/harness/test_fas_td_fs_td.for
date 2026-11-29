! Driver for fs_td (fs_td.for) called as fas_td_drvr calls it. Three params files (3 simulations, one
! simulation, numsource 11), M and R as in the arguments of the data statements, three response periods.
! Standard input holds the three file names that fs_td asks for. Writes ../data/fas_td_fs_td.txt with
! "name values" lines (es17.9e3): per case the scalar results, psvsim, psvsim_std, the first 12 and the
! sums of acc_save and the FAS arrays are in the column files written by fs_td itself.
      program test_fas_td_fs_td
      character f_params*60, files(3)*40
      character date*8, tm*10
      logical tdflag
      real per(400), psvsim(400), psvsim_std(400)
      real, allocatable :: acc_save(:), vel_save(:), dis_save(:)
      real amags(3), rs(3)
      character psvcalc*1
      data files /'../data/drv1_params/ena.params', 
     :            '../data/drv1_params/ena_n1.params', 
     :            '../data/drv1_params/ena_src11.params'/
      data amags /5.0, 6.0, 5.5/
      data rs /20.0, 50.0, 8.0/
      include 'smsim.fi'
      open(unit=30, file='../data/fas_td_fs_td.txt', status='replace')
      per(1) = 0.1
      per(2) = 0.5
      per(3) = 2.0
      nper = 3
      damp = 0.05
      psvcalc = 'Y'
      tdflag = .true.
      do k = 1, 3
        f_params = files(k)
        call get_params(f_params, tdflag)
        amag = amags(k)
        r = rs(k)
        am0 = 10.**(1.5*amag + 16.05)
        rmod = rmod_calc(r, amag, 
     :                  iflag_f_ff, nlines_f_ff,
     :                  c1_log10_f_ff, c2_log10_f_ff, mh_f_ff, 
     :                  c3_log10_f_ff, c4_log10_f_ff, 
     :                  m1t_f_ff, m2t_f_ff, 
     :                  c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff,
     :                                                          f_ff)       
        nacc_save = 2
        if (k == 2) nacc_save = 1
        new_mr = .true.
        call Get_Npts_for_TD_Calcs(nstart, nstop, npw2, te, ntaper)  
        allocate (acc_save(npw2), vel_save(npw2), dis_save(npw2))
        call fs_td(per, nper, psvsim, psvsim_std, pgasim, pgasim_std,
     :   pgvsim, pgvsim_std, pgdsim, pgdsim_std, arias, arias_std,
     :   psvcalc, nacc_save, acc_save, vel_save, dis_save,
     :   nstart, nstop, npw2, te, ntaper, f_params)
        write(30, '(a,1x,i3)') 'case', k
        write(30, '(a, 1x, i8)') 'npw2', npw2
        write(30, '(a, 12(1x,es17.9e3))') 'scalars', pgasim, pgasim_std,
     :   pgvsim, pgvsim_std, pgdsim, pgdsim_std, arias, arias_std
        write(30, '(a, 3(1x,es17.9e3))') 'psvsim', (psvsim(i), i=1,3)
        write(30, '(a, 3(1x,es17.9e3))') 'psvsim_std', 
     :       (psvsim_std(i), i=1,3)
        write(30, '(a, 12(1x,es17.9e3))') 'acc_save', 
     :       (acc_save(i), i=1,12)
        write(30, '(a, 3(1x,es17.9e3))') 'sums', sum(acc_save), 
     :       sum(vel_save), sum(dis_save)
        deallocate (acc_save, vel_save, dis_save)
      end do
      close(30)
      stop
      end

      include 'fs_td.for'
      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
