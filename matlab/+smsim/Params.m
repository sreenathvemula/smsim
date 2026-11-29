function p = Params()
%PARAMS  A parameters struct with the zero-initialised Fortran COMMON values (the Params dataclass of params.py).
%   Field names are those of the Python dataclass. Arrays (rlow, a_s, b_s, m_s, rdur, dur, famp, amp) are column
%   vectors. bt12wna and bt12ena are [] or the struct of smsim.read_bt12. Numbers are doubles; the REAL values of
%   the params file are held as read (double), and each routine rounds them to single where Fortran does.
p.title = '';
% /const_params/
p.rho = 0; p.beta = 0; p.prtitn = 0; p.rtp = 0; p.fs = 0;
% /source_shape_params/
p.numsource = 0; p.pf_a = 0; p.pd_a = 0; p.pf_b = 0; p.pd_b = 0;
% /stress_specification_params/
p.istress_model = 0; p.scoeff01 = 0; p.scoeff02 = 0; p.scoeff03 = 0; p.scoeff04 = 0; p.scoeff05 = 0;
p.stressc = 0; p.dlsdm = 0;
% /source_scale_params/
p.amagc = 0; p.fbdfa = 0; p.c1_fa = 0; p.c2_fa = 0; p.amagc4fa = 0;
p.c1_eps = 0; p.c2_eps = 0; p.amagc4eps = 0; p.mag4eps1 = 0;
% /f_ff_params/
p.iflag_f_ff = 0; p.nlines_f_ff = 0;
p.c1_log10_f_ff = 0; p.c2_log10_f_ff = 0; p.c3_log10_f_ff = 0; p.c4_log10_f_ff = 0;
p.dm_f_ff = 0; p.mh_f_ff = 0; p.m1t_f_ff = 0; p.m2t_f_ff = 0;
p.c0t_f_ff = 0; p.c1t_f_ff = 0; p.c2t_f_ff = 0; p.c3t_f_ff = 0;
% /gsprd_params/
p.i_gsprd_option = 0; p.r_ref = 0; p.nsprd_segs = 0;
p.rlow = zeros(0, 1); p.a_s = zeros(0, 1); p.b_s = zeros(0, 1); p.m_s = zeros(0, 1);
% /dmb_gsprd_params/
p.r1_dmb_gsprd = 0; p.pgsprd_r_le_r1_lf = 0; p.pgsprd_r_le_r1_hf = 0; p.pgsprd_r_gt_r1 = 0;
p.ft1_dmb_gsprd = 0; p.ft2_dmb_gsprd = 0;
% /stafford_gsprd_params/
p.g1_gsprd = 0; p.rt_gsprd = 0; p.g2_gsprd = 0; p.xi_gsprd = 0; p.grat_gsprd = 0;
% /q_params/
p.fr1 = 0; p.qr1 = 0; p.s1 = 0; p.ft1 = 0; p.ft2 = 0; p.fr2 = 0; p.qr2 = 0; p.s2 = 0; p.c_q = 0;
% /source_dur_params/
p.w_fa = 0; p.w_fb = 0;
% /path_dur_params/
p.nknots = 0; p.rdur = zeros(0, 1); p.dur = zeros(0, 1); p.slast = 0;
% /site_amp_params/
p.namps = 0; p.famp = zeros(0, 1); p.amp = zeros(0, 1);
% /site_dimin_params/
p.fm = 0; p.akappa = 0; p.dkappadmag = 0; p.amagkref = 0;
% /lowcut_filter__params/
p.fcut = 0; p.nslope = 0; p.norder = 0;
% /highcut_filter__params/
p.itype_hcfilt = 0; p.fhc1 = 0; p.fhc2 = 0; p.eta_hcfilt = 0;
% /rv/ inputs
p.zup = 0; p.eps_int = 0; p.amp_cutoff = 0; p.osc_crrctn = 0;
% /trms4osc_files/ and the tables read from them
p.wna_trms4osc_pars_file_name = ''; p.ena_trms4osc_pars_file_name = '';
p.bt12wna = []; p.bt12ena = [];
% /wind_params/ (time-domain path only)
p.indxwind = 0; p.taper = 0; p.eps_w = 0; p.eta_w = 0; p.f_tb2te = 0; p.f_te_xtnd = 0;
% /tdsim_params/ (time-domain path only); seed = -999 asks for a clock-based seed
p.dur_fctr = 0; p.dt = 0; p.tshift = 0; p.seed = 0; p.nsims = 0; p.iran_type = 0;
end
