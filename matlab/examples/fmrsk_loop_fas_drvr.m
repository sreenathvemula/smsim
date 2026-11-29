function fmrsk_loop_fas_drvr(ctl_name, workdir)
%FMRSK_LOOP_FAS_DRVR  MATLAB equivalent of fmrsk_loop_fas_drvr.for: Fourier amplitude spectra of ground motion (not of an
%   oscillator) for loops over kappa_0, stress, magnitude, distance and frequency (or period).
%   fmrsk_loop_fas_drvr(ctl_name, workdir) with the control file ctl_name (default 'fmrsk_loop_fas_drvr.ctl') in the
%   folder workdir (default '.'). The control file is that of the Fortran program (revision date 01/24/21): the summary
%   file name, a comment, the params file, the column file, the column tag (the Fortran read skips the first character),
%   whether the predictor variables are frequencies (Y) or periods (N), log-spaced or listed predictor values, magnitudes,
%   k0 values, distances, the Rjb-to-Rrup case (this program has no line for the CY14 mechanism and uses 1, strike slip)
%   and the stress values. The column file has, for every point, the frequency, period, M, Rjb, h, Rrup, F_FF, Rps, k0,
%   numsource, stress, the Fourier displacement spectrum (cm-s), the acceleration spectrum (cm/s) and (g-s), gsprd, Q and
%   the product gsprd*exp(-pi f Rps/(Q c_q)). Listed periods are converted to frequencies and written in reverse order,
%   as in Fortran. Where Fortran STOPs, the message is printed and an MException with identifier smsim:FortranStop:Value
%   is thrown after the files are closed. Elapsed time is from the MATLAB clock.
if nargin < 1 || isempty(ctl_name), ctl_name = 'fmrsk_loop_fas_drvr.ctl'; end
if nargin < 2 || isempty(workdir), workdir = '.'; end
DATE_CTL_CORRECT = '01/24/21';
f_ctl = smsim.trim_text(char(ctl_name));
if is_abs(f_ctl), ctl_path = f_ctl; else, ctl_path = fullfile(workdir, f_ctl); end
if ~isfile(ctl_path)
    smsim.fstop([' ******* FILE ' f_ctl ' DOES NOT EXIST, ENTER A VALID FILE NAME ******* ']);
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
f_sum = smsim.trim_text(ctl.read_a(200));
ctl.skipcmnt();
message = smsim.trim_text(ctl.read_a(80));
ctl.skipcmnt();
f_params = smsim.trim_text(ctl.read_a(200));
if ~isfile(fullfile(workdir, f_params))
    smsim.fstop([' ******* FILE ' f_params ' DOES NOT EXIST, QUITTING ******* ']);
end
ctl.skipcmnt();
if strcmp(upper(f_sum), upper(f_params)), f_sum = [f_sum '.sum']; end
nu_sum = files.open(f_sum);
smsim.banner(nu_sum);
wr(nu_sum, [' summary file: ' f_sum]);
wr(nu_sum, [' control file: ' f_ctl]);
wr(nu_sum, [' parameter file: ' f_params]);
wr(nu_sum, message);

f_col = smsim.trim_text(ctl.read_a(200));
ctl.skipcmnt();
line = ctl.read_a(1000);
tag_out = smsim.td_driver_text('tag_out_of', smsim.trim_text(line(2:min(11, numel(line)))));
if strcmp(upper(f_col), upper(f_params)), f_col = [f_col '.col']; end

ctl.skipcmnt();
predvar_freq = upper1(smsim.trim_text(ctl.read_a(200))) == 'Y';

ctl.skipcmnt();
v = ctl.read_list('i'); ilogpredvarflag = v{1};
if ilogpredvarflag == 0
    ctl.skipcmnt();
    v = ctl.read_list('iff'); npredvar = v{1}; predvar_start = v{2}; predvar_stop = v{3};
    if predvar_start <= 0
        smsim.fstop(' predvar_start <= 0.0, which is not allowed for log-spaced predictor variables. QUITTING');
    end
    nfreq = npredvar;
    if predvar_freq
        freq_start = predvar_start; freq_stop = predvar_stop;
    else
        freq_stop = single(1) / single(predvar_start);
        freq_start = single(1) / single(predvar_stop);
    end
    freq = smsim.td_logspace(freq_start, freq_stop, nfreq);
else
    ctl.skipcmnt();
    [npredvar, predvar] = ctl.read_count_list();
    nfreq = npredvar;
    freq = zeros(1, 0, 'single');
    if predvar_freq
        for ifreq = 1:nfreq
            pv = predvar(npredvar - ifreq + 1);
            if pv < 0
                smsim.fstop(smsim.ffmt('(a,1x,es10.3,1x,a)', ' frequency = ', pv, 'is not allowed; QUITTING!!!'));
            end
            freq(end + 1) = single(predvar(ifreq)); %#ok<AGROW>
        end
    else
        for ifreq = 1:nfreq
            pv = predvar(npredvar - ifreq + 1);
            if pv <= 0
                smsim.fstop(smsim.ffmt('(a,1x,es10.3,1x,a)', ' period = ', pv, 'is not allowed; QUITTING!!!'));
            end
            freq(end + 1) = single(1) / single(pv); %#ok<AGROW>
        end
    end
end

ctl.skipcmnt();
v = ctl.read_list('i'); imagflag = v{1};
ctl.skipcmnt();
if imagflag == 1
    [nmag, amag_in] = ctl.read_count_list();
else
    v = ctl.read_list('fff');
    [nmag, amag_in] = smsim.td_linspace_m(v{1}, v{2}, v{3});
end
av = num2cell(single(amag_in));
wr(nu_sum, smsim.ffmt('(a, 1x,i2, 30(1x,f5.2))', ' nmag, amag_in = ', int32(nmag), av{:}));

ctl.skipcmnt();
v = ctl.read_list('i'); ik0flag = v{1};
wr(nu_sum, '');
wr(nu_sum, smsim.ffmt('(a,1x,i4)', ' ik0flag = ', int32(ik0flag)));
wr(nu_sum, '');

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
    wr(nu_sum, '');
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

ctl.skipcmnt();
stress_start = 0; stress_stop = 0;
if istressflag < 0
    use_stress_from_params_file = true;
    nstress = 1;
    stress_in = 0;
elseif istressflag == 0
    v = ctl.read_list('iff'); nstress = v{1}; stress_start = v{2}; stress_stop = v{3};
    if stress_start <= 0
        smsim.fstop(' stress_start <= 0.0, which is not allowed ; QUITTING');
    end
    stress_in = zeros(1, nstress);   % computed after get_params; zero (unset) in the DEBUG lines before
    use_stress_from_params_file = false;
else
    [nstress, stress_in] = ctl.read_count_list();
    wr(nu_sum, '');
    wr(nu_sum, ' DEBUG: nstress, stress_in:');
    for i = 1:nstress
        wr(nu_sum, smsim.ld_line(int32(nstress), single(stress_in(i))));
    end
    wr(nu_sum, '');
    use_stress_from_params_file = false;
end

wr(nu_sum, ' *** Results computed using fmrs_loop_fas_drvr ***');
[date_text, time_begin] = smsim.date_and_time();
wr(nu_sum, '');
wr(nu_sum, [' Date: ' date_text(1:4) '/' date_text(5:6) '/' date_text(7:8)]);
wr(nu_sum, [' Time Start: ' time_begin(1:2) ':' time_begin(3:4) ':' time_begin(5:10)]);
wr(nu_sum, '');

p = smsim.read_params(fullfile(workdir, f_params), false);
smsim.write_params(nu_sum, p, false);

if use_k0_from_params_file
    nk0 = 1;
    k0_in = single(p.akappa);
    wr(nu_sum, smsim.ffmt('(1x,a, 1x,i3, 1x,f6.4)', ' Obtain k0 from params file; nk0, k0 = ', int32(nk0), k0_in(1)));
end

wr(nu_sum, '');
wr(nu_sum, ' DEBUG: After call get_params: numsource, stressc = ');
wr(nu_sum, smsim.ld_line(int32(p.numsource), single(p.stressc)));
if ~use_stress_from_params_file
    wr(nu_sum, ' DEBUG: nstress, stress_in:');
    for i = 1:nstress
        wr(nu_sum, smsim.ld_line(int32(nstress), single(stress_in(i))));
    end
end
wr(nu_sum, '');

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
wr(nu_col, ['! Parameter file: ' f_params]);
smsim.td_loop_helpers('write_case_h4', nu_col, case_h4, m1, h1, c1, c2, c3, m2, h2);
t = tag_out;
HEAD = '(6x,a, 6x,a, 6x,a, 6x,a, 5x,a, 5x,a, 4x,a, 6x,a, 5x,a, 1x,a, 7x,a, 1x,a, 1x,a, 1x,a, 7x,a, 11x,a, 3x,a)';
wr(nu_col, smsim.ffmt(HEAD, ['f:' t], ['T:' t], 'M', 'Rjb', 'h', 'Rrup', 'F_FF', 'Rps', 'k0', 'numsource', ['S:' t], ...
    ['fds(cm-s):' t], ['fas(cm/s):' t], ['fas(g-s):' t], 'gsprd', 'Q', 'gsprd*Qop'));
ROW = ['(1x,es11.4, 1x,es11.4, 1x,f6.3, 1x,f8.3, 1x,f5.2, 1x,f8.3, 1x,f7.2, 1x,f8.3, 1x,f6.4, 8x,i2, 1x,es12.5, ' ...
    '1x,es14.7, 1x,es14.7, 1x,es13.6, 1x,es11.4, 1x,es11.4, 1x,es11.4)'];

mech = 1.0;   % SS: this program sets it
S = @single;
pi_ = smsim.f32_pi();
twopi = S(smsim.constants().TWOPI);
for ik0 = 1:nk0
    p.akappa = double(single(k0_in(ik0)));
    p.dkappadmag = 0;
    p.amagkref = 0;
    for istress = 1:nstress
        if ~use_stress_from_params_file
            p = smsim.td_loop_helpers('stress_from_control', p, stress_in(istress));
        end
        for imag = 1:nmag
            amag = S(amag_in(imag));
            for ir = 1:nr
                rjb = S(r_in(ir));
                h4 = S(smsim.h4rjb2rrup_f(rjb, amag, case_h4, mech, m1, h1, m2, h2, c1, c2, c3));
                wr(nu_sum, '');
                wr(nu_sum, ' case_h4rjb2rrup, h4rjb2rrup = ');
                wr(nu_sum, smsim.ld_line(int32(case_h4), h4));
                rrup = sqrt(rjb * rjb + h4 * h4);
                % smsimfas calls spect_scale and const_am0_gsprd, then spect_amp for each frequency
                run_ = smsim.setup_run(p, double(amag), double(rrup), 'rjb', double(rjb), 'rrup', double(rrup), ...
                    'h4rjb2rrup', double(h4), 'iaorins', 1, 'idva', 0);
                Sq = smsim.Spect32(run_);   % q does not depend on r_ref or const
                for ifreq = 1:nfreq
                    fr = S(freq(ifreq));
                    % smsimfas runs const_am0_gsprd with the r_ref that COMMON holds now: spect_amp sets r_ref = 1 for
                    % gsprd option 2, so only the first frequency of a params file uses the r_ref of the file
                    run_.params = p;
                    run_.gs = smsim.const_am0_gsprd(p, run_.scale.am0, run_.amag, run_.rmod, run_.rrup);
                    fds = S(smsim.smsimfas(double(fr), run_));
                    run_ = smsim.gsprd_freq_side_effects(run_);
                    p = run_.params;
                    fas = ((twopi * fr) * (twopi * fr)) * fds;
                    if fr == 0, per4output = S(9999); else, per4output = S(1) / fr; end
                    if fr <= 0
                        q4out = S(-999); gsprd_times_qop = S(-999);
                    else
                        q4out = Sq.q(fr);
                        gsprd_times_qop = S(run_.gs.gsprd) * smsim.expf(-pi_ * fr * S(run_.rmod) / (q4out * S(p.c_q)));
                    end
                    if any(p.numsource == [1 2 11 12 13]), stress_out = S(run_.scale.stress); else, stress_out = S(0); end
                    wr(nu_col, smsim.ffmt(ROW, fr, per4output, S(run_.amag), rjb, h4, rrup, S(run_.f_ff), S(run_.rmod), ...
                        p.akappa, int32(p.numsource), stress_out, fds, fas, fas / S(981), S(run_.gs.gsprd), q4out, ...
                        gsprd_times_qop));
                end
                p = smsim.td_loop_helpers('update_stressc', p, double(amag));
            end
        end
    end
end

wr(nu_sum, '');
[~, time_end] = smsim.date_and_time();
wr(nu_sum, smsim.ffmt('(a,1x,1pe10.3)', ' Total elapsed time (sec): ', smsim.time_diff(time_begin, time_end)));
end

function tf = is_abs(f)
tf = ~isempty(f) && (f(1) == '/' || f(1) == '\' || (numel(f) > 1 && f(2) == ':'));
end

function c = upper1(s)
if isempty(s), c = ' '; else, c = upper(s(1)); end
end

function s = ldv(n, a)
% list-directed record of an integer and the elements of an array (Fortran: n, (a(i), i = 1, n))
c = num2cell(single(a(:)).');
s = smsim.ld_line(int32(n), c{:});
end
