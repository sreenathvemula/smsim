function out = crustal_amps_interpolate(ctl_file, workdir)
%CRUSTAL_AMPS_INTERPOLATE  The SMSIM program crustal_amps_interpolate: interpolate a tabulated crustal amplification.
%   out = crustal_amps_interpolate(ctl_file, workdir)
%   Reads the control file (format of control_files/crustal_amps_interpolate.ctl, date 02/10/15): comment lines, the
%   date, the table file, velocity and density of the table and of the modified amplification, the frequency flag
%   (0: log spaced, then nfreqs, freq_start, freq_stop; 1: listed, then nfreqs and the frequencies), the
%   interpolation type (1 linear f and A, 2 linear f and log A, 3 log f and linear A, 4 log f and log A) and the output
%   file. The output file lists f, log10 f, the amplification and the amplification times
%   sqrt(vel_out dens_out/(vel_in dens_in)), as the Fortran program writes it (ES11.4, CRLF line ends).
%   ctl_file defaults to crustal_amps_interpolate.ctl (the Fortran program prompts for it, Enter taking that name).
%   File names in the control file are taken relative to workdir (default: the current folder), as Fortran takes them
%   relative to the working folder. Returns a struct with famp, amp, freq, amp_in and amp_modified (singles), or [] if
%   the control file does not exist (the Fortran program prompts again).
%   Stops as the Fortran program does (smsim:FortranStop:Value after the message): wrong control file date,
%   freq_start <= 0 for log-spaced frequencies, an interpolation type outside 1 to 4 (the output file then holds the
%   header up to the line that says the type is not valid). A control file whose frequency line holds a non-integer
%   nfreqs (as the shipped file does) is a Fortran read error: smsim:Records:bad.
if nargin < 1 || isempty(ctl_file), ctl_file = 'crustal_amps_interpolate.ctl'; end
if nargin < 2 || isempty(workdir), workdir = '.'; end
F = @single;
out = [];
if ~isfile(ctl_file)
    fprintf(' ******* CONTROL FILE %s DOES NOT EXIST ******* \n', ctl_file);
    return
end
ctl = smsim.Records.from_file(ctl_file);
ctl.skipcmnt();
[date_in, ~] = smsim.trim_c(pad(ctl.read_a(30), 30));
if ~strcmp(regexprep(date_in, ' +$', ''), '02/10/15')
    fprintf(' The control file has the wrong date (date_ctl_in(1:nc_date_ctl_in))\n');
    smsim.fstop(' The correct date is (date_ctl_correct(1:nc_date_ctl_correct)); STOP!', 'value');
end
ctl.skipcmnt();
[f_amps, ~] = smsim.trim_c(pad(ctl.read_a(200), 200));
f_amps = regexprep(f_amps, ' +$', '');
fprintf('%s\n', smsim.ld_line([' Working on file ' f_amps]));
tab = smsim.Records.from_file(fullpath(f_amps, workdir));
tab.skipcmnt();
v = tab.read_list('i'); namps = v{1};
fprintf('%s\n', smsim.ld_line('  namps = ', int32(namps)));
famp = zeros(namps, 1, 'single'); amp = zeros(namps, 1, 'single');
for i = 1:namps
    v = tab.read_list('ff');
    famp(i) = v{1}; amp(i) = v{2};
end
ctl.skipcmnt();
v = ctl.read_list('ff'); vel_in = F(v{1}); dens_in = F(v{2});
ctl.skipcmnt();
v = ctl.read_list('ff'); vel_out = F(v{1}); dens_out = F(v{2});
ctl.skipcmnt();
v = ctl.read_list('i'); ifreqflag = v{1};
ctl.skipcmnt();
if ifreqflag == 0
    v = ctl.read_list('iff'); nfreqs = v{1}; freq_start = F(v{2}); freq_stop = F(v{3});
    if freq_start <= 0
        smsim.fstop(smsim.ld_line(' freq_start <= 0.0, which is not allowed for log-spaced frequencies. QUITTING'), 'value');
    end
    if nfreqs == 1
        dlogfreq = F(0);
    else
        dlogfreq = smsim.log10f(freq_stop / freq_start) / F(nfreqs - 1);
    end
    freq_out = zeros(nfreqs, 1, 'single');
    for i = 1:nfreqs
        freq_out(i) = freq_start * smsim.powf(F(10), F(i - 1) * dlogfreq);
    end
else
    % one read statement: nfreqs and then nfreqs frequencies, possibly over several records
    tok = regexp(ctl.lines{ctl.pos}, '[^ \t,]+', 'match', 'once');
    if isempty(regexp(tok, '^[+-]?\d+$', 'once'))
        error('smsim:Records:bad', 'bad integer %s in list-directed read', tok);
    end
    nfreqs = str2double(tok);
    v = ctl.read_list(['i' repmat('f', 1, nfreqs)]);
    freq_out = F(cell2mat(v(2:end)));
    freq_out = freq_out(:);
end
ctl.skipcmnt();
v = ctl.read_list('i'); interp_type = v{1};
ctl.skipcmnt();
[f_out, ~] = smsim.trim_c(pad(ctl.read_a(200), 200));
f_out = regexprep(f_out, ' +$', '');

texts = {'; linear f, linear A', '; linear f, log A', '; log f, linear A', '; log f, log A'};
lines = {['! Interpolating crustal amps file: ' f_amps], ...
    ['! vel, dens for input amps = ' ' ' smsim.f_(4, 2, vel_in) ' ' smsim.f_(4, 2, dens_in)], ...
    ['! vel, dens for modified amps = ' ' ' smsim.f_(4, 2, vel_out) ' ' smsim.f_(4, 2, dens_out)]};
ok = any(interp_type == 1:4);
amp_in = zeros(nfreqs, 1, 'single'); amp_mod = zeros(nfreqs, 1, 'single');
if ok
    lines{end+1} = ['!  interp_type = ' ' ' smsim.i_(1, interp_type) texts{interp_type}];
    lines{end+1} = ['! namps_in, namps_out = ' ' ' smsim.i_(4, namps) ' ' smsim.i_(4, nfreqs)];
    lines{end+1} = ['           f        logf         amp amp-modified'];
    scale = smsim.sqrtf((vel_out * dens_out) / (vel_in * dens_in));
    for i = 1:nfreqs
        f = freq_out(i);
        a = F(smsim.crustal_amps_interpolate_function(f, famp, amp, interp_type));
        am = scale * a;
        amp_in(i) = a; amp_mod(i) = am;
        lines{end+1} = [' ' smsim.es_(11, 4, f) ' ' smsim.es_(11, 4, smsim.log10f(f)) ' ' smsim.es_(11, 4, a) '  ' smsim.es_(11, 4, am)]; %#ok<AGROW>
    end
else
    lines{end+1} = ['!  interp_type =' ' ' smsim.i_(1, interp_type) '; not valid--QUIT'];
end
fid = fopen(fullpath(f_out, workdir), 'w');
if fid < 0, error('smsim:crustal_amps:open', 'cannot open %s', f_out); end
for k = 1:numel(lines), fprintf(fid, '%s\r\n', lines{k}); end
fclose(fid);
if ~ok
    throw(MException('smsim:FortranStop:Value', 'interp_type = %d is not valid', interp_type));
end
out = struct('famp', famp, 'amp', amp, 'freq', freq_out, 'amp_in', amp_in, 'amp_modified', amp_mod);
end

function s = pad(s, n)
s = [s(1:min(n, numel(s))) repmat(' ', 1, n - min(n, numel(s)))];
end

function p = fullpath(name, workdir)
if ~isempty(regexp(name, '^([A-Za-z]:|[\\/])', 'once')), p = name; else, p = fullfile(workdir, name); end
end
