function tmrsk_loop_td_drvr(ctl_name, workdir)
%TMRSK_LOOP_TD_DRVR  MATLAB equivalent of tmrsk_loop_td_drvr.for: PGA, PGV and response spectra from time-domain
%   FAST VERSION of examples/tmrsk_loop_td_drvr.m: the simulations come from smsim.fast.gm_td (batched, fft, vectorised oscillator).
%   Same inputs and output files. Put matlab/examples/fast on the path before matlab/examples (or cd into it) to use it.
%   simulations for loops over kappa_0, stress, magnitude and distance.
%   tmrsk_loop_td_drvr(ctl_name, workdir) with the control file ctl_name (default 'tmrsk_loop_td_drvr.ctl') in the
%   folder workdir (default '.'). The control file is that of the Fortran program (revision date 03/03/23): the summary
%   file name, a comment, the params file, the column file, the subset-output flag, the column tag (the Fortran read skips
%   the first character), damping, periods, magnitudes, k0 values, distances, the Rjb-to-Rrup case and the stress values.
%   Periods must be positive, because PGA and PGV are always computed (nper = 0 gives PGA and PGV only). File names are
%   relative to workdir. Every (kappa, stress, M, R) point gets the Fortran sequence: rmod_calc, Get_Npts_for_TD_Calcs,
%   gm_td (with the seed from the params file, so every point uses the same noise), then the PGV, PGA and
%   response-spectrum lines of the column file, and a block in the summary file. Where Fortran STOPs, the message is
%   printed and an MException with identifier smsim:FortranStop:Value is thrown after the files are closed. The file
%   SD_sims.out that gm_td writes (the last point's spectral displacements per simulation, see smsim.write_sd_sims) is
%   written too. Differences: the control file name is an argument, not a prompt. Elapsed times are from the MATLAB clock.
if nargin < 1 || isempty(ctl_name), ctl_name = 'tmrsk_loop_td_drvr.ctl'; end
if nargin < 2 || isempty(workdir), workdir = '.'; end
DATE_CTL_CORRECT = '03/03/23';
f_ctl = smsim.trim_text(char(ctl_name));
if is_abs(f_ctl), ctl_path = f_ctl; else, ctl_path = fullfile(workdir, f_ctl); end
if ~isfile(ctl_path)
    smsim.fstop(' ******* FILE DOES NOT EXIST ******* ENTER A VALID FILE NAME ******* ');
end
ctl = smsim.Records.from_file(ctl_path);
files = smsim.TdFiles(workdir);   % closes the files when the run ends or stops
wr = @(fid, t) fprintf(fid, '%s\n', t);

ctl.skipcmnt();
date_in = smsim.trim_text(ctl.read_a(30));
if ~strcmp(date_in, DATE_CTL_CORRECT)
    smsim.fstop([' The control file has the wrong date (' date_in '); the proper date is ' DATE_CTL_CORRECT newline ' STOP!']);
end
ctl.skipcmnt();
f_sum = smsim.trim_text(ctl.read_a(300));
ctl.skipcmnt();
message = smsim.trim_text(ctl.read_a(80));
ctl.skipcmnt();
f_params = smsim.trim_text(ctl.read_a(300));
if ~isfile(fullfile(workdir, f_params))
    smsim.fstop([' ******* PARAMS FILE ' f_params ' DOES NOT EXIST, QUITTING !!! ******* ']);
end
if strcmp(first(upper(f_sum), 200), first(upper(f_params), 200)), f_sum = [f_sum '.sum']; end
nu_sum = files.open(f_sum);
smsim.banner(nu_sum);
wr(nu_sum, [' Summary file: ' f_sum]);
wr(nu_sum, [' Control file: ' f_ctl]);
wr(nu_sum, message);
wr(nu_sum, [' Parameter file: ' f_params]);

ctl.skipcmnt();
f_col = smsim.trim_text(ctl.read_a(300));
if strcmp(first(upper(f_col), 200), first(upper(f_params), 200)), f_col = [f_col '.col']; end

ctl.skipcmnt();
less_output = upper1(smsim.trim_text(ctl.read_a(80))) == 'Y';

ctl.skipcmnt();
line = ctl.read_a(1000);
tag_out = smsim.td_driver_text('tag_out_of', smsim.trim_text(line(2:min(11, numel(line)))));

ctl.skipcmnt();
v = ctl.read_list('f'); damp = v{1};

ctl.skipcmnt();
v = ctl.read_list('i'); iperflag = v{1};
if iperflag == 0
    ctl.skipcmnt();
    v = ctl.read_list('iff'); nper = v{1}; per_start = v{2}; per_stop = v{3};
    if per_start <= 0
        smsim.fstop(' per_start <= 0.0, which is not allowed--pga and pgv are always computed; QUITTING');
    end
    per = smsim.td_logspace(per_start, per_stop, nper);
else
    ctl.skipcmnt();
    [nper, per] = ctl.read_count_list();
    for k = 1:numel(per)
        if per(k) <= 0
            smsim.fstop(' per <= 0.0, which is not allowed--pga and pgv are always computed; QUITTING');
        end
    end
end
per = single(per(:)).';

ctl.skipcmnt();
v = ctl.read_list('i'); imagflag = v{1};
ctl.skipcmnt();
if imagflag == 1
    [nmag, amag_in] = ctl.read_count_list();
else
    v = ctl.read_list('fff');
    [nmag, amag_in] = smsim.td_linspace_m(v{1}, v{2}, v{3});
end

ctl.skipcmnt();
v = ctl.read_list('i'); ik0flag = v{1};
wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a,1x,i4)', ' ik0flag = ', int32(ik0flag)));

wr(nu_sum, '');
ctl.skipcmnt();
if ik0flag < 0
    use_k0_from_params_file = true;
    nk0 = 1;
    ctl.skip(1);
    k0_in = [];
elseif ik0flag == 0
    v = ctl.read_list('iff'); nk0 = v{1}; k0_start = v{2}; k0_stop = v{3};
    wr(nu_sum, '');
    wr(nu_sum, ' log_spaced_k0, nk0, k0_start, k0_stop:');
    wr(nu_sum, smsim.ld_line(true, int32(nk0), single(k0_start), single(k0_stop)));
    if k0_start <= 0
        smsim.fstop(' k0_start <= 0.0, which is not allowed ; QUITTING');
    end
    use_k0_from_params_file = false;
    k0_in = smsim.td_logspace(k0_start, k0_stop, nk0);
else
    [nk0, k0_in] = ctl.read_count_list();
    wr(nu_sum, '');
    wr(nu_sum, ' nk0, (k0_in(ik0), ik0 = 1, nk0):');
    wr(nu_sum, ldv(nk0, k0_in));
    wr(nu_sum, '');
    use_k0_from_params_file = false;
end

ctl.skipcmnt();
v = ctl.read_list('i'); idistflag = v{1};
if idistflag == 0
    ctl.skipcmnt();
    v = ctl.read_list('iff'); nr = v{1}; r_start = v{2}; r_stop = v{3};
    if r_start <= 0
        smsim.fstop(' r_start = 0.0, which is not allowed;  use a small nonzero number instead; QUITTING');
    end
    r_in = smsim.td_logspace(r_start, r_stop, nr);
else
    ctl.skipcmnt();
    [nr, r_in] = ctl.read_count_list();
end

ctl.skipcmnt();
v = ctl.read_list('i'); case_h4 = v{1};
wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a, 1x,i2)', ' case_h4rjb2rrup = ', int32(case_h4)));
wr(nu_sum, '');

ctl.skipcmnt();
v = ctl.read_list('f'); mech = v{1};
ctl.skipcmnt();
v = ctl.read_list('fffffff');
m1 = v{1}; h1 = v{2}; c1 = v{3}; c2 = v{4}; c3 = v{5}; m2 = v{6}; h2 = v{7};
wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a, 7(1x,es10.3))', ' m1, h1, c1, c2, c3, m2, h2 = ', m1, h1, c1, c2, c3, m2, h2));
wr(nu_sum, '');

ctl.skipcmnt();
v = ctl.read_list('i'); istressflag = v{1};
wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a,1x,i4)', ' istressflag = ', int32(istressflag)));
wr(nu_sum, '');

wr(nu_sum, '');
ctl.skipcmnt();
stress_start = 0; stress_stop = 0;
if istressflag < 0
    use_stress_from_params_file = true;
    nstress = 1;
    stress_in = 0;
elseif istressflag == 0
    v = ctl.read_list('iff'); nstress = v{1}; stress_start = v{2}; stress_stop = v{3};
    wr(nu_sum, '');
    wr(nu_sum, ' log_spaced_stresses, nstress, stress_start, stress_stop:');
    wr(nu_sum, smsim.ld_line(true, int32(nstress), single(stress_start), single(stress_stop)));
    wr(nu_sum, '');
    if stress_start <= 0
        smsim.fstop(' stress_start <= 0.0, which is not allowed ; QUITTING');
    end
    stress_in = smsim.td_logspace(stress_start, stress_stop, nstress);
    use_stress_from_params_file = false;
else
    [nstress, stress_in] = ctl.read_count_list();
    wr(nu_sum, '');
    wr(nu_sum, ' nstress, (stress_in(istress), istress = 1, nstress):');
    wr(nu_sum, ldv(nstress, stress_in));
    wr(nu_sum, '');
    use_stress_from_params_file = false;
end

wr(nu_sum, ' *** Results computed using tmrsk_loop_td_drvr ***');
t_begin = tic;

p = smsim.read_params(fullfile(workdir, f_params), true);
smsim.write_params(nu_sum, p, true);

if use_k0_from_params_file
    nk0 = 1;
    k0_in = single(p.akappa);
    wr(nu_sum, smsim.ffmt('(1x,a, 1x,i3, 1x,f6.4)', ' Obtain k0 from params file; nk0, k0 = ', int32(nk0), k0_in(1)));
end

wr(nu_sum, smsim.ffmt('(a, 1x,l1)', ' use_stress_from_params_file = ', use_stress_from_params_file));

if ~use_stress_from_params_file
    if 2 < p.numsource && p.numsource < 11
        smsim.fstop(smsim.ffmt('(a,1x,i2,a)', ' Cannot specify stress for source number ', int32(p.numsource), '; QUITTING'));
    elseif istressflag == 0
        stress_in = smsim.td_logspace(stress_start, stress_stop, nstress);
    else
        wr(nu_sum, ' stressc /= 0.0, istressflag /= 0,  so stress_in has been entered from the control file.');
    end
    wr(nu_sum, '');
    wr(nu_sum, smsim.ffmt('(3x,a, 4x,a)', 'i', 'stress_in'));
    for i = 1:nstress
        wr(nu_sum, smsim.ffmt('(1x,i3, 1x,es12.5)', int32(i), single(stress_in(i))));
    end
    wr(nu_sum, '');
end

nu_col = files.open(f_col);
wr(nu_col, [' Parameter file: ' f_params]);
smsim.td_loop_helpers('write_case_h4', nu_col, case_h4, m1, h1, c1, c2, c3, m2, h2);
t = tag_out;
HEAD_LESS = '(2x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 4x,a, 5x,a, 5x,a, 1x,a, 3x,a, 2x,a, 1x,a)';
HEAD_FULL = ['(2x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 4x,a, 5x,a, 5x,a, 1x,a, 3x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a,' ...
    ' 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a,' ...
    ' 3x,a, 6x,a, 3x,a, 8x,a)'];
if less_output
    wr(nu_col, smsim.ffmt(HEAD_LESS, 'damp', ['T:' t], ['F:' t], 'M', 'Rjb', 'h', 'Rrup', 'F_FF', 'Rps', 'k0', ...
        'numsource', ['S:' t], 'gmim_dk80(g)', 'gmim_dk80(cgs)'));
else
    wr(nu_col, smsim.ffmt(HEAD_FULL, 'damp', ['T:' t], ['F:' t], 'M', 'Rjb', 'h', 'Rrup', 'F_FF', 'Rps', 'k0', 'numsource', ...
        ['S:' t], ['psa(cgs):' t], ['psa(g):' t], ['psv(cgs):' t], ['sd(cgs):' t], ['fa:' t], ['fb:' t], ...
        ['Arias(cgs):' t], ['dur_75_05:' t], ['dur_95_05:' t], ['psagm(cgs):' t], ['psagm(g):' t], ...
        ['psvgm(cgs):' t], ['sdgm(cgs):' t], ['Ariasgm(cgs):' t], ['dur_75_05gm:' t], ['dur_95_05gm:' t], ...
        ['sd_am_sdev:' t], ['sd_gm_fctr:' t], 'log(psa(cgs))', 'log(psa(g))', 'DurSource', 'DurPath', 'DurEx', ...
        'gmim(g)', 'gmim(cgs)', 'Q'));
end

damp32 = single(damp);
sdpath = fullfile(workdir, 'SD_sims.out');
for ik0 = 1:nk0
    p.akappa = double(single(k0_in(ik0)));
    p.dkappadmag = 0;
    p.amagkref = 0;
    for istress = 1:nstress
        if ~use_stress_from_params_file
            p = smsim.td_loop_helpers('stress_from_control', p, stress_in(istress));
        end
        for imag = 1:nmag
            amag = single(amag_in(imag));
            for ir = 1:nr
                t_r = tic;
                rjb = single(r_in(ir));
                h4 = single(smsim.h4rjb2rrup_f(rjb, amag, case_h4, mech, m1, h1, m2, h2, c1, c2, c3));
                rrup = sqrt(rjb * rjb + h4 * h4);
                run_ = smsim.setup_run(p, double(amag), double(rrup), 'rjb', double(rjb), 'rrup', double(rrup), ...
                    'h4rjb2rrup', double(h4));
                rmod = single(run_.rmod); f_ff = single(run_.f_ff);
                grid = smsim.get_npts_for_td_calcs(p, run_);
                rng = smsim.fast.new_stream(p);   % gm_td seeds its generator from the params file
                npsv = max(nper, 0);
                [g, run_] = smsim.fast.gm_td(p, run_, grid, rng, per(1:npsv), damp32, nper > 0, 0, p.nsims, sdpath);
                p = run_.params;
                p = smsim.td_loop_helpers('update_stressc', p, double(amag));
                stress = run_.scale.stress;
                fa = run_.scale.fa; fb = run_.scale.fb;
                common = struct('damp', damp32, 'amag', amag, 'rjb', rjb, 'h', h4, 'rrup', rrup, 'f_ff', f_ff, ...
                    'rmod', rmod, 'akappa', p.akappa, 'numsource', int32(p.numsource), 'stress', stress, 'fa', fa, 'fb', fb);
                durs = [grid.dursource, grid.durpath, grid.dursource + grid.durpath];
                write_td_lines(nu_col, less_output, common, g, per(1:npsv), run_, p, durs);

                wr(nu_sum, '');
                wr(nu_sum, ' damp, nper, amag, rjb, h4rjb2rrup, rrup, f_ff, rmod, stress = ');
                wr(nu_sum, smsim.ld_line(damp32, int32(nper), amag, rjb, h4, rrup, single(f_ff), single(rmod), single(p.stressc)));
                wr(nu_sum, smsim.ffmt('(a,1x,es10.3)', ' Elapsed time (sec): ', single(toc(t_r))));
            end
        end
    end
end

wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a,1x,es10.3)', ' Total elapsed time (sec): ', single(toc(t_begin))));
end

function write_td_lines(nu_col, less_output, c, g, per, run_, p, durs)
% The column-file lines of one point: PGV (perosc = -1), PGA (0), then one line per period.
S = @single;
dum = -999.9;
dursource = durs(1); durpath = durs(2); durex = durs(3);
amag = c.amag; damp = c.damp;
common = {amag, c.rjb, c.h, c.rrup, c.f_ff, c.rmod, c.akappa, c.numsource, c.stress};
HEAD_NEG = '1x,f5.3, 1x,es11.4, 1x,es11.4, ';
HEAD_POS = '1x,f5.3, 1x,es11.5, 1x,es11.5, ';
MID = '1x,f6.3, 1x,f7.2, 1x,f5.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f6.4, 8x,i2, 1x,f8.2, ';
TAIL = ['4x,es10.3, 2x,es10.3, 4x,es10.3, 3x,es10.3, 1x,f7.3, 1x,f7.3, 6x,es10.3, 5x,es10.3, 5x,es10.3, ' ...
    '6x,es10.3, 4x,es10.3, 6x,es10.3, 5x,es10.3, 8x,es10.3, 7x,es10.3, 7x,es10.3, 6x,es10.3, 6x,es10.3, ' ...
    '4x,es10.3, 2x,es10.3, 3x,f7.3, 1x,f7.3, 1x,f7.3, 1x,es13.6, 2x,es13.6, 1x,f8.2)'];
ROW_LESS_NEG = ['(' HEAD_NEG MID '1x,es13.6, 2x,es13.6)'];
ROW_LESS_POS = ['(' HEAD_POS MID '1x,es13.6, 2x,es13.6)'];
ROW_FULL_NEG = ['(' HEAD_NEG MID TAIL];
ROW_FULL_POS = ['(' HEAD_POS MID TAIL];

    function emit(perosc, freqosc, neg, vals_less, vals_full)
        if less_output
            if neg, spec = ROW_LESS_NEG; else, spec = ROW_LESS_POS; end
            args = [{damp, perosc, freqosc}, common, vals_less];
        else
            if neg, spec = ROW_FULL_NEG; else, spec = ROW_FULL_POS; end
            args = [{damp, perosc, freqosc}, common, vals_full];
        end
        fprintf(nu_col, '%s\n', smsim.ffmt(spec, args{:}));
    end

arias_etc = {g.arias, g.dur_75_05, g.dur_95_05};
gm_etc = {g.ariasgm, g.dur_75_05gm, g.dur_95_05gm};
fa = c.fa; fb = c.fb;
% PGV
psv = g.pgvsim;
emit(-1, -1, true, {psv, psv}, [{dum, dum, psv, dum, fa, fb}, arias_etc, {dum, dum, g.pgvsimgm, dum}, gm_etc, ...
    {dum, dum, dum, dum, dursource, durpath, durex, psv, psv, -999.0}]);
% PGA
psa = S(g.pgasim);
psag = psa / S(981);
if psa <= 0
    log_psa = -999.9; log_psag = -999.9;
else
    log_psa = smsim.log10f(psa); log_psag = smsim.log10f(psag);
end
psagm = S(g.pgasimgm);
emit(0, 999.99, false, {psag, psa}, [{psa, psag, dum, dum, fa, fb}, arias_etc, {psagm, psagm / S(981), dum, dum}, gm_etc, ...
    {dum, dum, log_psa, log_psag, dursource, durpath, durex, psag, psa, -999.0}]);
% response spectra
Sq = smsim.Spect32(run_);
twopi = S(smsim.constants().TWOPI);
for i = 1:numel(per)
    perosc = S(per(i));
    freqosc = S(1) / perosc;
    if perosc <= 0, q4t = -999.0; else, q4t = double(Sq.q(freqosc)); end
    omega = twopi / perosc;
    psv = S(g.psvsim(i));
    psa = omega * psv;
    psag = psa / S(981);
    if psa <= 0
        log_psa = -999.9; log_psag = -999.9;
    else
        log_psa = smsim.log10f(psa); log_psag = smsim.log10f(psag);
    end
    sd = psv / omega;
    psvgm = S(g.psvsimgm(i));
    psagm = omega * psvgm;
    psagmg = psagm / S(981);
    sdgm = psvgm / omega;
    emit(perosc, freqosc, false, {psag, psa}, [{psa, psag, psv, sd, fa, fb}, arias_etc, {psagm, psagmg, psvgm, sdgm}, ...
        gm_etc, {S(g.psvsim_std(i)) / omega, g.psvsimgm_fctr(i), log_psa, log_psag, dursource, durpath, durex, ...
        psag, psa, q4t}]);
end
end

function tf = is_abs(f)
tf = ~isempty(f) && (f(1) == '/' || f(1) == '\' || (numel(f) > 1 && f(2) == ':'));
end

function s = first(s, n)
s = s(1:min(n, numel(s)));
end

function c = upper1(s)
if isempty(s), c = ' '; else, c = upper(s(1)); end
end

function s = ldv(n, a)
% list-directed record of an integer and the elements of an array (Fortran: n, (a(i), i = 1, n))
c = num2cell(single(a(:)).');
s = smsim.ld_line(int32(n), c{:});
end
