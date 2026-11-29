function write_params(fid, p, tdflag)
%WRITE_PARAMS  Write the parameters held in p to the open text file fid in the layout of the params file.
%   Ports write_params. Writes line for line what the Fortran write_params writes to unit nout, so that a summary
%   file starts with the same text as the Fortran one. tdflag false stops after the random-vibration parameters
%   (and the Trms4osc file names); true continues with the window and timing parameters of the time-domain method.
f_ = @smsim.f_; es_ = @smsim.es_; i_ = @smsim.i_;
w = @(s) fprintf(fid, '%s\n', s);
w(' !Title:');
t = p.title;
t = [t repmat(' ', 1, 70 - numel(t))];
w(['    ' t(1:70)]);

w(' !rho, beta, prtitn, rtp, fs:');
w(['  ' f_(5, 2, p.rho) ' ' f_(5, 2, p.beta) ' ' f_(5, 3, p.prtitn) ' ' f_(4, 2, p.rtp) ' ' f_(4, 2, p.fs)]);

w(' !spectral shape: source number, pf_a, pd_a, pf_b, pd_b');
w([' !  (1=Single Corner;2=Joyner;3=A93;...;8=Jena;9=AS00;10=A05;' ...
    '11=Generalized multiplicative 2-corner; 12=Generalized additive 2-corner)']);
w(' !  pf, pd (1-corner spectrum = 1/(1+(f/fc)**pf)**pd; 0.0 otherwise)');
w(' !  (usual model: pf=2.0,pd=1.0; Butterworth: pf=4.0,pd=0.5)');
w(' !  (Note: power of high freq decay --> pf*pd)');
w(' !  NOTE: see a params file for more complete description of parameters');
s = ['  ' i_(2, p.numsource)];
for v = [p.pf_a p.pd_a p.pf_b p.pd_b], s = [s ' ' f_(4, 2, v)]; end %#ok<AGROW>
w(s);

w(' ! stress specification:  istress_model, scoeff01, scoeff02, scoeff03, scoeff04, scoeff05');
w(' !  (see params file for meaning of params)');
s = [' ' i_(2, p.istress_model)];
for v = [p.scoeff01 p.scoeff02 p.scoeff03 p.scoeff04 p.scoeff05], s = [s ' ' es_(11, 4, v)]; end %#ok<AGROW>
w(s);

w(' ! spectral scaling:  c1_fa, c2_fa, amagc4fa, c1_eps, c2_eps, amagc4eps, mag4eps1');
w(' !  (fbdfa, amagc for Joyner model, usually 4.0, 7.0)');
w(' !  (not used for srce 3, but placeholders still needed)');
w(' !  NOTE: see ofr.params for more complete description of parameters');
w([' ' es_(10, 3, p.c1_fa) ' ' es_(10, 3, p.c2_fa) ' ' f_(5, 2, p.amagc4fa) ' ' es_(10, 3, p.c1_eps) ...
    ' ' es_(10, 3, p.c2_eps) ' ' f_(5, 2, p.amagc4eps) f_(5, 2, p.mag4eps1)]);

w(' !');
w(' !finite_fault factor specification:');
w('DeltaM (0 0 0 0 0 0 0 if a finite-fault factor is not to be used)');   % a comment line splits the source string
w(' !');
w('');   % write(nout,'(a)') with no item: the text after it is a comment
w(' !    If iflag_f_ff = 1: rps = sqrt(r^2 + f_ff^2))');
w(' !    If iflag_f_ff = 2: rps =  r + f_ff');
w(' !   Use rps in the calculations (this variable is called rmod in the code; it should be changed to rps to');
w(' !   reflect my current preferred terminology.  I do not have time to do this now).');
w(' !  Specification of the finite-fault factor h:');
w(' !    If nlines = 1');
w(' !      log10(f_ff) = c1 + c2*amag');
w(' !    If nlines = 2');
w(' !      log10(f_ff) = c1 + c2*amag  for amag<Mh');
w(' !      log10(f_ff) = c3 + c4*amag  for amag>=Mh');
w(' !      where Mh is determined by the intersection of the two lines');
w(' !      (this is computed in the program)');
w(' !    If nlines = 3');
w(' !      log10(f_ff) = c1 + c2*amag  for amag<Mh-DeltaM/2');
w(' !      log10(f_ff) = c3 + c4*amag  for amag>=Mh+DeltaM/2');
w(' !      log10(f_ff) given by a cubic in amag between the two lines (this');
w(' !        produces a smooth transition over the magnitude range DeltaM');
w([' !    If nlines = 999, uses a single equation approximation of the nlines=3 spreading function, as discussed' ...
    ' in generalize_boore-thompson_2015_finite-fault_factor.v3.pdf, included in the SMSIM distribution file']);
w([' !    If nlines = 1000, implements Staffords equation, with h_a = c1, h_b = c2, h_g = c3, h_d = c4, and' ...
    ' h_e = DeltaM']);

w(smsim.ld_line(int32(p.iflag_f_ff), int32(p.nlines_f_ff), p.c1_log10_f_ff, p.c2_log10_f_ff, p.c3_log10_f_ff, ...
    p.c4_log10_f_ff, p.dm_f_ff));
s = ['    ' ' mh_f_ff, m1t_f_ff, m2t_f_ff = '];
for v = [p.mh_f_ff p.m1t_f_ff p.m2t_f_ff], s = [s ' ' f_(5, 2, v)]; end %#ok<AGROW>
w(s);
s = ['    ' ' c0t_f_ff, c1t_f_ff, c2t_f_ff, c3t_f_ff = '];
for v = [p.c0t_f_ff p.c1t_f_ff p.c2t_f_ff p.c3t_f_ff], s = [s ' ' es_(10, 3, v)]; end %#ok<AGROW>
w(s);

w([' i_gsprd_option = ' ' ' i_(1, p.i_gsprd_option)]);
w('  r1_dmb_gsprd, pgsprd_r_le_r1_lf, pgsprd_r_le_r1_hf, pgsprd_r_gt_r1, ft1_dmb_gsprd, ft2_dmb_gsprd = ');
s = [' ' f_(6, 2, p.r1_dmb_gsprd)];
for v = [p.pgsprd_r_le_r1_lf p.pgsprd_r_le_r1_hf p.pgsprd_r_gt_r1 p.ft1_dmb_gsprd p.ft2_dmb_gsprd]
    s = [s ' ' f_(5, 2, v)]; %#ok<AGROW>
end
w(s);

if p.i_gsprd_option == 6
    w(' gsprd: r_ref, g1_gsprd, rt_gsprd, g2_gsprd, grat_gsprd, xi_gsprd  (Usually set r_ref = 1.0 km)');
    w(['  ' f_(7, 3, p.r_ref)]);
    wrap4(fid, [p.g1_gsprd p.rt_gsprd p.g2_gsprd p.grat_gsprd p.xi_gsprd]);
elseif p.i_gsprd_option == 7
    w(' gsprd: r_ref, g1_gsprd, rt_gsprd, gf_gsprd  (Usually set r_ref = 1.0 km)');
    w(['  ' f_(7, 3, p.r_ref)]);
    wrap4(fid, [p.g1_gsprd p.rt_gsprd p.g2_gsprd]);
else
    w(' gsprd: r_ref, nsegs, (rlow(i), a_s, b_s, m_s(i))  (Usually set r_ref = 1.0 km)');
    w(['  ' f_(6, 2, p.r_ref)]);
    w(['  ' i_(3, p.nsprd_segs)]);
    for i = 1:p.nsprd_segs
        w(['  ' f_(7, 2, p.rlow(i)) ' ' es_(10, 3, p.a_s(i)) ' ' es_(10, 3, p.b_s(i)) ' ' f_(4, 2, p.m_s(i))]);
    end
end

if p.fr1 < 0
    w(' q: fr1, Q0, eta_a, eta_b, eta_g, c_q');
    s = [' ' f_(6, 4, p.fr1) ' ' f_(7, 2, p.qr1)];
    for v = [p.s1 p.ft1 p.ft2], s = [s ' ' f_(6, 4, v)]; end %#ok<AGROW>
    w([s ' ' f_(4, 2, p.c_q)]);
else
    w(' q: fr1, Qr1, s1, ft1, ft2, fr2, qr2, s2, c_q');
    s = ['  ' f_(7, 3, p.fr1) ' ' f_(7, 2, p.qr1) ' ' f_(6, 3, p.s1)];
    for v = [p.ft1 p.ft2 p.fr2], s = [s ' ' f_(7, 3, v)]; end %#ok<AGROW>
    w([s ' ' f_(7, 2, p.qr2) ' ' f_(6, 3, p.s2) ' ' f_(4, 2, p.c_q)]);
end

w(' source duration: weights of 1/fa, 1/fb');
w(['  ' f_(4, 2, p.w_fa) ' ' f_(4, 2, p.w_fb)]);

w(' path duration: nknots, (rdur(i), dur(i), slope of last segment');
w(['  ' i_(3, p.nknots)]);
for i = 1:p.nknots
    w(['  ' f_(6, 1, p.rdur(i)) ' ' f_(6, 2, p.dur(i))]);
end
w(['  ' es_(10, 3, p.slast)]);

w(' site amplification: namps, (famp(i), amp(i))');
w(['  ' i_(3, p.namps)]);
for i = 1:p.namps
    w(['  ' f_(7, 3, p.famp(i)) ' ' f_(6, 3, p.amp(i))]);
end

w(' site diminution parameters: fm, akappa, dkappadmag, amagkref');
w(['  ' f_(7, 3, p.fm) ' ' es_(10, 3, p.akappa) ' ' es_(10, 3, p.dkappadmag) ' ' f_(4, 2, p.amagkref)]);

w(' low-cut filter parameters: fcut, nslope');
w(['  ' f_(7, 3, p.fcut) ' ' i_(2, 2 * p.norder)]);

w(' high-cut filter parameters: ');
w('   itype_hcfilt');
w('     0=no high-cut filter (but the other parameters are needed as placeholders)');
w('     1=raised half cycle of cosine');
w('     2= quarter cycle of a cosine');
w('     fhc1, fhc2 (low and high frequency');
w('     eta_hcfilt (power of cosine)');
w(smsim.ld_line(int32(p.itype_hcfilt), p.fhc1, p.fhc2, p.eta_hcfilt));

if ~tdflag
    w(' parameters for rv calcs: zup, eps_int, amp_cutoff, osc_crrctn');
    w(['  ' f_(6, 2, p.zup) ' ' es_(10, 3, p.eps_int) ' ' es_(10, 3, p.amp_cutoff) ' ' i_(2, p.osc_crrctn)]);
    if p.osc_crrctn >= 3 && p.osc_crrctn <= 5
        w([' WNA Trms4osc coefficients from file ' strip_blanks(p.wna_trms4osc_pars_file_name)]);
        w([' ENA Trms4osc coefficients from file ' strip_blanks(p.ena_trms4osc_pars_file_name)]);
    end
    return
end

w(' window params: indxwind(0=box,1=exp),  taper, eps_w, eta_w, f_tb2te, f_te_xtnd');
w(['  ' i_(1, p.indxwind) ' ' f_(4, 2, p.taper) ' ' f_(5, 2, p.eps_w) ' ' f_(6, 3, p.eta_w) ' ' f_(4, 1, p.f_tb2te) ' ' f_(4, 1, p.f_te_xtnd)]);
w(' timing stuff: dur_fctr, dt, tshift, seed, nsims, iran_type');
w(['  ' f_(4, 2, p.dur_fctr) ' ' f_(6, 4, p.dt) ' ' f_(6, 2, p.tshift) ' ' f_(6, 1, p.seed) ' ' i_(4, p.nsims) ' ' i_(1, p.iran_type)]);
end

function wrap4(fid, vals)
% Format 4(1x,4x,f6.2): four values per record, the format starts a new record for the rest.
for k = 1:4:numel(vals)
    s = '';
    for v = vals(k:min(k + 3, numel(vals))), s = [s '     ' smsim.f_(6, 2, v)]; end %#ok<AGROW>
    fprintf(fid, '%s\n', s);
end
end

function t = strip_blanks(s)
t = regexprep(s, '^[ 	]+|[ 	]+$', '');
end
