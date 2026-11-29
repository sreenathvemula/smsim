function ratios_of_loop_program_output(ctl_name, workdir)
%RATIOS_OF_LOOP_PROGRAM_OUTPUT  MATLAB equivalent of ratios_of_loop_program_output.for: ratios of the ground-motion
%   FAST VERSION of examples/ratios_of_loop_program_output.m: the column files are read with smsim.fast.NumberRecords (sscanf when every
%   line is plain numbers, else smsim.Records) and the output lines are formatted with sprintf where that gives the Fortran text.
%   Same inputs, output files and messages. Put matlab/examples/fast on the path before matlab/examples (or cd into it).
%   intensity measures in two column files written by the same loop program (tmrsk_loop_rv_drvr, tmrsk_loop_td_drvr or
%   fmrsk_loop_fas_drvr).
%   ratios_of_loop_program_output(ctl_name, workdir) with the control file ctl_name (default
%   'ratios_of_loop_program_output.ctl') in the folder workdir (default '.'). The control file (revision date 03/03/16)
%   names the summary and output files, the relative accuracy of periods (and, in the same test, of Rjb and Rps) for two
%   records to match, the program that wrote the files (1 tmrsk_loop_rv_drvr, 2 tmrsk_loop_td_drvr, 3
%   fmrsk_loop_fas_drvr), the lines to skip, the columns to read and the column holding the ground-motion intensity
%   measure for each file, and the two column files. Every pair of records gives one output line with both files' values
%   and the ratios f1/f2 and f2/f1 and their squares. The program stops at the first pair whose periods, magnitudes, Rjb
%   or Rps differ (message on the screen, no error). The two input files are read with list-directed READ(unit,*) as the
%   Fortran program reads them (smsim.Records.read_reals: blank, comma and tab separators, null values, r*c repeats, "/"
%   ends the read, a short record continues on the next one, the rest of a record is dropped).
%   A missing control file, a wrong date or an invalid program number stops with the Fortran message
%   (smsim:FortranStop:Value). Where Fortran fails at run time, MATLAB throws smsim:Records:eof (end of file in a SKIP or
%   in a control-file read). The input files are opened with status='unknown', so a missing file is created empty and the
%   first SKIP then fails with end of file. Where the Fortran program has undefined behaviour (ncol4gmim below 1 or above
%   the length of dum) MATLAB throws ratios:ncol4gmim. dum holds max(60, ncols2read) values, not the 60 of Fortran.
if nargin < 1 || isempty(ctl_name), ctl_name = 'ratios_of_loop_program_output.ctl'; end
if nargin < 2 || isempty(workdir), workdir = '.'; end
DATE_CTL_CORRECT = '03/03/16';
F = @single;
f_ctl = smsim.trim_text(char(ctl_name));
if isempty(f_ctl), f_ctl = 'ratios_of_loop_program_output.ctl'; end
if is_abs(f_ctl), ctl_path = f_ctl; else, ctl_path = fullfile(workdir, f_ctl); end
if ~isfile(ctl_path)
    smsim.fstop(' ******* FILE DOES NOT EXIST ******* ');
end
files = smsim.rv_Files();
cleanup = onCleanup(@() files.closeall()); %#ok<NASGU>
    function fid = openw(name)
        fid = files.open(fullfile(workdir, name));
    end
    function rd = open_input(name)
        pth = fullfile(workdir, name);
        if ~isfile(pth), fclose(fopen(pth, 'w')); end   % OPEN(status='unknown') creates a missing file
        rd = smsim.fast.NumberRecords.from_file(pth);   % plain numbers: sscanf; anything else: smsim.Records
    end
ctl = smsim.Records.from_file(ctl_path);

ctl.skipcmnt();
date_in = smsim.trim_text(ctl.read_a(30));
if ~strcmp(date_in, DATE_CTL_CORRECT)
    smsim.fstop(' The control file has the wrong date; update your control file and rerun the program!');
end

ctl.skipcmnt();
f_sum = smsim.trim_text(ctl.read_a(200));
nu_sum = openw(f_sum);
wsum = @(t) fprintf(nu_sum, '%s\n', t);
wsum(' Output of program ratios_from_rv_td_loop_drvr:');
wsum(['   Control file = ' f_ctl]);

ctl.skipcmnt();
f_out = smsim.trim_text(ctl.read_a(200));
nu_out = openw(f_out);
wout = @(t) fprintf(nu_out, '%s\n', t);
wsum(['   Output file = ' f_out]);

ctl.skipcmnt();
v = ctl.read_list('f'); per_epsilon = F(v{1});
wsum(smsim.ffmt('(a, 1x,es10.3)', ' Relative accuracy of periods for equality = ', per_epsilon));

ctl.skipcmnt();
v = ctl.read_list('i'); which_program = v{1};
ctl.skipcmnt();
v = ctl.read_list('ii'); nskip_f1 = v{1}; nskip_f2 = v{2};
ctl.skipcmnt();
v = ctl.read_list('iiii'); ncols_f1 = v{1}; ncol4_f1 = v{2}; ncols_f2 = v{3}; ncol4_f2 = v{4};
ctl.skipcmnt();

f_f1 = smsim.trim_text(ctl.read_a(200));
f1 = open_input(f_f1);
wsum(['   Input file 1 = ' f_f1]);
wout(['   Input file 1 = ' f_f1]);
f_f2 = smsim.trim_text(ctl.read_a(200));
f2 = open_input(f_f2);
wsum(['   Input file 2 = ' f_f2]);
wout(['   Input file 2 = ' f_f2]);

if any(which_program == [1 2 3])
    wout(smsim.ffmt(['(2x,a, 10x,a, 9x,a, 4x,a, 2x,a, 2x,a, 4x,a, 4x,a, 1x,a, 1x,a, 2x,a, 2x,a, 2x,a, 2x,a, 1x,a, 1x,a, ' ...
        '1x,a, 1x,a, 2x,a, 2x,a, 9x,a, 9x,a, 6x,a, 6x,a, 2x,a, 2x,a)'], ...
        'damp', 'per', 'freq', 'm', 'Rjb_f1', 'Rjb_f2', 'h_f1', 'h_f2', 'Rrup_f1', 'Rrup_f2', 'FFF_f1', 'FFF_f2', 'Rps_f1', ...
        'Rps_f2', 'k0_f1', 'k0_f2', 'numsrc_f1', 'numsrc_f2', 'stress_f1', 'stress_f2', 'y_f1', 'y_f2', 'f1/f2', 'f2/f1', ...
        '(f1/f2)^2', '(f2/f1)^2'));
else
    smsim.fstop(smsim.ffmt('(a, 1x,i3)', ' Incorrect value of which_program; QUITTING; which_program = ', int32(which_program)));
end
for pair = [ncol4_f1 ncols_f1; ncol4_f2 ncols_f2]'
    if ~(1 <= pair(1) && pair(1) <= max(60, pair(2)))
        error('ratios:ncol4gmim', 'ncol4gmim indexes dum out of bounds');
    end
end

f1.skip(nskip_f1);
f2.skip(nskip_f2);

ROW = ['(1x,f5.3, 1x,es12.5, 1x,es12.5, 1x,f4.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f7.2, ' ...
    '1x,f7.2, 1x,f7.2, 1x,f7.2, 1x,f5.3, 1x,f5.3, 8x,i2, 8x,i2, 4x,f7.2, 4x,f7.2, 1x,es12.5, 1x,es12.5, ' ...
    '2x,f9.4, 2x,f9.4, 2x,f9.4, 2x,f9.4)'];
rowspec = compile_row(ROW);
n_tmrs = 0;
while true
    [dum, ok] = f1.read_reals(ncols_f1);
    if ~ok, break, end
    a = record_of(dum, which_program, ncol4_f1);
    [dum, ok] = f2.read_reals(ncols_f2);
    if ~ok, break, end
    b = record_of(dum, which_program, ncol4_f2);
    n_tmrs = n_tmrs + 1;
    pa = F(a.per); pb = F(b.per);
    if pa <= 0.0 || pb <= 0.0
        per_bad = pa ~= pb;
    else
        per_bad = abs(pb - pa) / pb > per_epsilon;
    end
    if per_bad
        msg = smsim.ld_line(' ERROR:  per_f2, per_f1 not equal; QUIT');
        fprintf('%s\n', msg);
        wsum(msg);
        wsum(smsim.ld_line(' n_tmrs, per_f2, per_f1 = ', int32(n_tmrs), b.per, a.per));
        break
    end
    if F(b.m) ~= F(a.m)
        fprintf('%s\n', smsim.ld_line(' ERROR:  m_f2, m_f1  not equal; QUIT'));
        fprintf('%s\n', smsim.ld_line(' n_tmrs, m_f2, m_f1 = ', int32(n_tmrs), b.m, a.m));
        break
    end
    if abs(F(b.rjb) - F(a.rjb)) / F(b.rjb) > per_epsilon
        fprintf('%s\n', smsim.ld_line(' ERROR:  rjb_f2, rjb_f1  not epsilon; QUIT'));
        fprintf('%s\n', smsim.ld_line(' n_tmrs, rjb_f2, rjb_f1 = ', int32(n_tmrs), b.rjb, a.rjb));
        break
    end
    if abs(F(b.rps) - F(a.rps)) / F(b.rjb) > per_epsilon   % divides by Rjb, as Fortran does
        fprintf('%s\n', smsim.ld_line(' ERROR:  rps_f2, rps_f1  not within epsilon; QUIT'));
        fprintf('%s\n', smsim.ld_line(' n_tmrs, rps_f2, rps_f1 = ', int32(n_tmrs), b.rps, a.rps));
        break
    end
    rr = smsim.ratio_row(a, b);
    wout(fast_row(rowspec, ROW, {a.damp, a.per, a.freq, a.m, a.rjb, b.rjb, a.h, b.h, a.rrup, b.rrup, a.fff, b.fff, a.rps, b.rps, ...
        a.k0, b.k0, int32(a.numsrc), int32(b.numsrc), a.stress, b.stress, a.y, b.y, rr(1), rr(2), rr(3), rr(4)}));
end
end

function r = record_of(dum, which_program, ncol4gmim)
%RECORD_OF  Unpack one record (dum is 1-based) into the quantities the program uses.
d = @(i) dum(i);
if which_program == 1 || which_program == 2
    r = struct('damp', d(1), 'per', d(2), 'freq', d(3), 'm', d(4), 'rjb', d(5), 'h', d(6), 'rrup', d(7), 'fff', d(8), ...
        'rps', d(9), 'k0', d(10), 'numsrc', to_int(d(11)), 'stress', d(12));
else   % fmrsk_loop_fas_drvr: no damping column
    r = struct('damp', single(9.999), 'freq', d(1), 'per', d(2), 'm', d(3), 'rjb', d(4), 'h', d(5), 'rrup', d(6), 'fff', d(7), ...
        'rps', d(8), 'k0', d(9), 'numsrc', to_int(d(10)), 'stress', d(11));
end
r.y = d(ncol4gmim);
end

function n = to_int(x)
%TO_INT  INT(real): truncation toward zero; gfortran on x86 gives -2**31 for NaN, Infinity and values out of range.
if isnan(x) || abs(x) >= 2147483648.0
    n = -2147483648;
else
    n = fix(x);
end
end

function tf = is_abs(f)
tf = ~isempty(f) && (f(1) == '/' || f(1) == '\' || (numel(f) > 1 && f(2) == ':'));
end

function spec = compile_row(fmt)
%COMPILE_ROW  The edit descriptors of a format of nx, fw.d, esw.d and iw items: a struct array (skip, type, w, d).
items = strtrim(strsplit(strtrim(fmt(2:end - 1)), ','));
spec = struct('skip', {}, 'type', {}, 'w', {}, 'd', {});
skip = 0;
for k = 1:numel(items)
    t = items{k};
    if endsWith(t, 'x'), skip = str2double(t(1:end - 1)); continue, end
    tok = regexp(t, '^(f|es|i)(\d+)\.?(\d*)$', 'tokens', 'once');
    d = 0; if numel(tok) > 2 && ~isempty(tok{3}), d = str2double(tok{3}); end
    spec(end + 1) = struct('skip', skip, 'type', tok{1}, 'w', str2double(tok{2}), 'd', d); %#ok<AGROW>
    skip = 0;
end
end

function txt = fast_row(spec, fmt, vals)
%FAST_ROW  The line smsim.ffmt(fmt, vals{:}) gives, by sprintf where that is certain to be the same text: a finite value that fits
%   its field, that is not within 1e-6 of a rounding tie of the last digit, and an exponent of two digits. Otherwise smsim.ffmt.
parts = cell(1, numel(spec));
for k = 1:numel(spec)
    s = spec(k); v = double(vals{k});
    f = one_field(s, v);
    if isempty(f), txt = smsim.ffmt(fmt, vals{:}); return, end
    parts{k} = [repmat(' ', 1, s.skip) f];
end
txt = [parts{:}];
end

function out = one_field(s, v)
out = '';
if ~isfinite(v), return, end
switch s.type
    case 'i'
        t = sprintf('%d', v);
        if numel(t) > s.w, return, end
        out = [repmat(' ', 1, s.w - numel(t)) t];
    case 'f'
        x = abs(v) * 10 ^ s.d;
        if abs(x - floor(x) - 0.5) < 1e-6 || x > 1e15, return, end
        t = sprintf(['%.' int2str(s.d) 'f'], v);
        if numel(t) > s.w, return, end
        out = [repmat(' ', 1, s.w - numel(t)) t];
    case 'es'
        if v ~= 0
            e = floor(log10(abs(v)));
            x = abs(v) / 10 ^ e * 10 ^ s.d;
            if abs(x - floor(x) - 0.5) < 1e-6 || abs(e) > 90, return, end
        end
        t = sprintf(['%.' int2str(s.d) 'E'], v);
        if ~isempty(regexp(t, 'E[+-]\d{3}$', 'once')) || numel(t) > s.w, return, end
        out = [repmat(' ', 1, s.w - numel(t)) t];
end
end
