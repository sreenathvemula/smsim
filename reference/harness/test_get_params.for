! Driver for get_params: reads several params files with the original routine and writes every
! COMMON value it sets to ../data/get_params_<case>.txt, one "name value(s)" line each.
! Environment (set by build_all.sh): REFERENCE_DATA_DIR (for the labelled call), and ENA_ABS_PARAMS for the tdflag=.false. case
! (a copy of ena.params whose pars-file names are relative to this folder, the working folder of the run).
      program test_get_params
      character smsim*300, f*400, outf*400, label*40, dumpdir*300
      integer istat
      logical tdflag
      character cases(7)*40, files(7)*200
      logical tdf(7)
      data cases /'ena_td','ena_rv','stafford_opt_td','stafford_conv_td',
     :            'ofr_td','wna_acr_td','wna_xfff_td'/
      data files /'run_ena/ena.params',
     :  'set by ENA_ABS_PARAMS',
     :  'params_and_pars_files/stafford.optimal_model.params',
     :  'params_and_pars_files/stafford.convenience_model.params',
     :  'params_and_pars_files/ofr.params',
     :  'params_and_pars_files/wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params',
     :  'params_and_pars_files/wna.scf.xfff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params'/
      data tdf /.true.,.false.,.true.,.true.,.true.,.true.,.true./

! With arguments (label, params file, T or F, working folder) only that file is read; the working folder is
! where the Trms4osc pars files are looked for. Used by build_get_params_variants.sh for every params variant.
      call get_environment_variable('REFERENCE_DATA_DIR', dumpdir)
      dumpdir = trim(dumpdir)//'/'
      call get_command_argument(1, label)
      if (len_trim(label) > 0) then
        call get_command_argument(2, f)
        call get_command_argument(3, outf)
        tdflag = (outf(1:1) == 'T')
        call get_command_argument(4, outf)
        istat = chdir(trim(outf))
        call zero_state()
        call get_params(trim(f), tdflag)
        outf = trim(dumpdir)//'get_params_'//trim(label)//'.txt'
        open(unit=20, file=trim(outf), status='replace')
        call dump_params(20, tdflag)
        close(20)
        stop
      end if
      smsim = '../data/smsim_inputs'
      do icase = 1, 7
        label = cases(icase)
        f = ' '
        f = trim(smsim)//'/'//trim(files(icase))
        if (icase == 2) call get_environment_variable('ENA_ABS_PARAMS', f)
        tdflag = tdf(icase)
        call zero_state()
        call get_params(f, tdflag)
        outf = '../data/get_params_'//trim(label)//'.txt'
        open(unit=20, file=trim(outf), status='replace')
        call dump_params(20, tdflag)
        close(20)
      end do
      stop
      end

! Reset the values get_params only sets under some options, so a case does not inherit them
! from the previous case (Python defaults for these fields are 0).
      subroutine zero_state()
      include 'bt12osc.fi'
      include 'smsim.fi'
      stressc = 0.0
      dlsdm = 0.0
      amagc = 0.0
      fbdfa = 0.0
      mag4eps1 = 0.0
      g1_gsprd = 0.0
      rt_gsprd = 0.0
      g2_gsprd = 0.0
      xi_gsprd = 0.0
      grat_gsprd = 0.0
      return
      end

      subroutine dump_params(nu, tdflag)
      logical tdflag
      character wna_trms4osc_pars_file_name*200,
     :          ena_trms4osc_pars_file_name*200
      common /trms4osc_files/wna_trms4osc_pars_file_name,
     :                       ena_trms4osc_pars_file_name
      include 'bt12osc.fi'
      include 'smsim.fi'
 1    format(a,1x,es17.9e3)
 2    format(a,1x,i0)
 3    format(a,1x,*(es17.9e3,1x))
      write(nu,'(a,1x,a)') 'title', trim(title)
      write(nu,1) 'rho', rho
      write(nu,1) 'beta', beta
      write(nu,1) 'prtitn', prtitn
      write(nu,1) 'rtp', rtp
      write(nu,1) 'fs', fs
      write(nu,2) 'numsource', numsource
      write(nu,1) 'pf_a', pf_a
      write(nu,1) 'pd_a', pd_a
      write(nu,1) 'pf_b', pf_b
      write(nu,1) 'pd_b', pd_b
      write(nu,2) 'istress_model', istress_model
      write(nu,1) 'scoeff01', scoeff01
      write(nu,1) 'scoeff02', scoeff02
      write(nu,1) 'scoeff03', scoeff03
      write(nu,1) 'scoeff04', scoeff04
      write(nu,1) 'scoeff05', scoeff05
      write(nu,1) 'stressc', stressc
      write(nu,1) 'dlsdm', dlsdm
      write(nu,1) 'amagc', amagc
      write(nu,1) 'fbdfa', fbdfa
      write(nu,1) 'c1_fa', c1_fa
      write(nu,1) 'c2_fa', c2_fa
      write(nu,1) 'amagc4fa', amagc4fa
      write(nu,1) 'c1_eps', c1_eps
      write(nu,1) 'c2_eps', c2_eps
      write(nu,1) 'amagc4eps', amagc4eps
      write(nu,1) 'mag4eps1', mag4eps1
      write(nu,2) 'iflag_f_ff', iflag_f_ff
      write(nu,2) 'nlines_f_ff', nlines_f_ff
      write(nu,1) 'c1_log10_f_ff', c1_log10_f_ff
      write(nu,1) 'c2_log10_f_ff', c2_log10_f_ff
      write(nu,1) 'c3_log10_f_ff', c3_log10_f_ff
      write(nu,1) 'c4_log10_f_ff', c4_log10_f_ff
      write(nu,1) 'dm_f_ff', dm_f_ff
      write(nu,1) 'mh_f_ff', mh_f_ff
      write(nu,1) 'm1t_f_ff', m1t_f_ff
      write(nu,1) 'm2t_f_ff', m2t_f_ff
      write(nu,1) 'c0t_f_ff', c0t_f_ff
      write(nu,1) 'c1t_f_ff', c1t_f_ff
      write(nu,1) 'c2t_f_ff', c2t_f_ff
      write(nu,1) 'c3t_f_ff', c3t_f_ff
      write(nu,2) 'i_gsprd_option', i_gsprd_option
      write(nu,1) 'r_ref', r_ref
      write(nu,2) 'nsprd_segs', nsprd_segs
      if (i_gsprd_option /= 6 .and. i_gsprd_option /= 7) then
        write(nu,3) 'rlow', (rlow(i), i=1,nsprd_segs)
        write(nu,3) 'a_s', (a_s(i), i=1,nsprd_segs)
        write(nu,3) 'b_s', (b_s(i), i=1,nsprd_segs)
        write(nu,3) 'm_s', (m_s(i), i=1,nsprd_segs)
      end if
      write(nu,1) 'r1_dmb_gsprd', r1_dmb_gsprd
      write(nu,1) 'pgsprd_r_le_r1_lf', pgsprd_r_le_r1_lf
      write(nu,1) 'pgsprd_r_le_r1_hf', pgsprd_r_le_r1_hf
      write(nu,1) 'pgsprd_r_gt_r1', pgsprd_r_gt_r1
      write(nu,1) 'ft1_dmb_gsprd', ft1_dmb_gsprd
      write(nu,1) 'ft2_dmb_gsprd', ft2_dmb_gsprd
      write(nu,1) 'g1_gsprd', g1_gsprd
      write(nu,1) 'rt_gsprd', rt_gsprd
      write(nu,1) 'g2_gsprd', g2_gsprd
      write(nu,1) 'xi_gsprd', xi_gsprd
      write(nu,1) 'grat_gsprd', grat_gsprd
      write(nu,1) 'fr1', fr1
      write(nu,1) 'qr1', qr1
      write(nu,1) 's1', s1
      write(nu,1) 'ft1', ft1
      write(nu,1) 'ft2', ft2
      write(nu,1) 'fr2', fr2
      write(nu,1) 'qr2', qr2
      write(nu,1) 's2', s2
      write(nu,1) 'c_q', c_q
      write(nu,1) 'w_fa', w_fa
      write(nu,1) 'w_fb', w_fb
      write(nu,2) 'nknots', nknots
      write(nu,3) 'rdur', (rdur(i), i=1,nknots)
      write(nu,3) 'dur', (dur(i), i=1,nknots)
      write(nu,1) 'slast', slast
      write(nu,2) 'namps', namps
      write(nu,3) 'famp', (famp(i), i=1,namps)
      write(nu,3) 'amp', (amp(i), i=1,namps)
      write(nu,1) 'fm', fm
      write(nu,1) 'akappa', akappa
      write(nu,1) 'dkappadmag', dkappadmag
      write(nu,1) 'amagkref', amagkref
      write(nu,1) 'fcut', fcut
      write(nu,2) 'norder', norder
      write(nu,2) 'itype_hcfilt', itype_hcfilt
      write(nu,1) 'fhc1', fhc1
      write(nu,1) 'fhc2', fhc2
      write(nu,1) 'eta_hcfilt', eta_hcfilt
      write(nu,1) 'zup', zup
      write(nu,1) 'eps_int', eps_int
      write(nu,1) 'amp_cutoff', amp_cutoff
      write(nu,2) 'osc_crrctn', osc_crrctn
      write(nu,'(a,1x,a)') 'wna_trms4osc_pars_file_name',
     :   trim(adjustl(wna_trms4osc_pars_file_name))
      write(nu,'(a,1x,a)') 'ena_trms4osc_pars_file_name',
     :   trim(adjustl(ena_trms4osc_pars_file_name))
      if (tdflag) then
        write(nu,2) 'indxwind', indxwind
        write(nu,1) 'taper', taper
        write(nu,1) 'eps_w', eps_w
        write(nu,1) 'eta_w', eta_w
        write(nu,1) 'f_tb2te', f_tb2te
        write(nu,1) 'f_te_xtnd', f_te_xtnd
        write(nu,1) 'dur_fctr', dur_fctr
        write(nu,1) 'dt', dt
        write(nu,1) 'tshift', tshift
        write(nu,1) 'seed', seed
        write(nu,2) 'nsims', nsims
        write(nu,2) 'iran_type', iran_type
      else if (osc_crrctn >= 3 .and. osc_crrctn <= 5) then
        write(nu,2) 'wna_nm', nm4bt12wna
        write(nu,2) 'wna_nr', nr4bt12wna
        write(nu,3) 'wna_m', (m4bt12wna(j), j=1,nm4bt12wna)
        write(nu,3) 'wna_logr', (logr4bt12wna(i), i=1,nr4bt12wna)
        call dump_tbl(nu,'wna_c1',c1bt12wna,nm4bt12wna,nr4bt12wna)
        call dump_tbl(nu,'wna_c2',c2bt12wna,nm4bt12wna,nr4bt12wna)
        call dump_tbl(nu,'wna_c3',c3bt12wna,nm4bt12wna,nr4bt12wna)
        call dump_tbl(nu,'wna_c4',c4bt12wna,nm4bt12wna,nr4bt12wna)
        call dump_tbl(nu,'wna_c5',c5bt12wna,nm4bt12wna,nr4bt12wna)
        call dump_tbl(nu,'wna_c6',c6bt12wna,nm4bt12wna,nr4bt12wna)
        call dump_tbl(nu,'wna_c7',c7bt12wna,nm4bt12wna,nr4bt12wna)
        call dump_tbl(nu,'wna_pga',td_rv_pga_wna,nm4bt12wna,nr4bt12wna)
        call dump_tbl(nu,'wna_pgv',td_rv_pgv_wna,nm4bt12wna,nr4bt12wna)
        write(nu,2) 'ena_nm', nm4bt12ena
        write(nu,2) 'ena_nr', nr4bt12ena
        write(nu,3) 'ena_m', (m4bt12ena(j), j=1,nm4bt12ena)
        write(nu,3) 'ena_logr', (logr4bt12ena(i), i=1,nr4bt12ena)
        call dump_tbl(nu,'ena_c1',c1bt12ena,nm4bt12ena,nr4bt12ena)
        call dump_tbl(nu,'ena_c2',c2bt12ena,nm4bt12ena,nr4bt12ena)
        call dump_tbl(nu,'ena_c3',c3bt12ena,nm4bt12ena,nr4bt12ena)
        call dump_tbl(nu,'ena_c4',c4bt12ena,nm4bt12ena,nr4bt12ena)
        call dump_tbl(nu,'ena_c5',c5bt12ena,nm4bt12ena,nr4bt12ena)
        call dump_tbl(nu,'ena_c6',c6bt12ena,nm4bt12ena,nr4bt12ena)
        call dump_tbl(nu,'ena_c7',c7bt12ena,nm4bt12ena,nr4bt12ena)
        call dump_tbl(nu,'ena_pga',td_rv_pga_ena,nm4bt12ena,nr4bt12ena)
        call dump_tbl(nu,'ena_pgv',td_rv_pgv_ena,nm4bt12ena,nr4bt12ena)
      end if
      return
      end

! Write the filled nm x nr part of a table, magnitude index fastest (Fortran order).
      subroutine dump_tbl(nu, name, a, nm, nr)
      character name*(*)
      real a(13,15)
      write(nu,'(a,1x,*(es17.9e3,1x))') name,
     :   ((a(j,i), j=1,nm), i=1,nr)
      return
      end

      include 'td_subs_from_make_file.for'
      include 'smsim_util_subs.for'
