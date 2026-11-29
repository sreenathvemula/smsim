function fas_drvr(lines, workdir, echo)
%FAS_DRVR  MATLAB equivalent of FAS_DRVR.FOR: Fourier amplitude spectra (displacement, velocity, acceleration and
%   oscillator response) of the stochastic model at chosen frequencies, written to a column file.
%   fas_drvr(lines, workdir, echo) reads the same answers the Fortran program reads from standard input, one line per
%   prompt and in the same order (lines is a cellstr, or the name of a text file that holds them), so a control file made
%   for FAS_DRVR works here. workdir is the folder of the input and output files (default '.'), echo true prints the
%   prompts (default false). The prompts, in order (a prompt marked [..] is asked only under that condition):
%     message line
%     params file name                              (blank = fas_drvr.params; re-asked until the file exists)
%     summary file name                             (blank = fas_drvr.<params stem>.sum)
%     individual frequencies? (y/n)
%         [y] nfreq, then nfreq frequencies         (list-directed)
%         [n] freqlow, freqhigh, nfreq              (log-spaced; a zero ends the program)
%     compute response spectrum? (y/n)
%         [y] individual periods? (y/n)
%             [y] damping, nper, then nper periods
%             [n] damping, perlow, perhigh, nper    (nper > 4 ends the program)
%     Rrup                                          list-directed
%     amag                                          list-directed
%     column file name                              (blank = <params stem>.mMMMMrps<Rps>_fs.col)
%     compute results for another r and M?          (blank or n ends; anything else returns to Rrup)
%   The suggested names are built from the params file name exactly as in the Fortran. Output as in Fortran: the summary
%   file (banner, message, date, the write_params echo, and for each M and R the source parameters and the elapsed time)
%   and the column file (columns M Rrup F_FF Rps Freq Per fds fvs fas ln_fas and, for each oscillator period, FAS_OSCD,
%   FAS_OSCV, FAS_OSCA). The driver calls get_params with tdflag = .false. and leaves rrup = 0, as the Fortran does.
if nargin < 2 || isempty(workdir), workdir = '.'; end
if nargin < 3, echo = false; end
if ischar(lines) || isstring(lines)
    lines = regexp(fileread(char(lines)), '\r?\n', 'split');
    if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end
end
con = smsim.Console(lines, echo);
txt = @(varargin) smsim.td_driver_text(varargin{:});
NPERMAX = 4;
pi_ = smsim.f32_pi();

con.prompt(' Enter a message, if desired: ');
message = con.read_line();
message = message(1:min(80, numel(message)));

while true
    con.prompt(' Enter name of file with parameters ("Enter" = fas_drvr.params; ctl-brk to quit): ');
    f_params = smsim.trim_text(cut(con.read_line(), 300));
    if isempty(f_params), f_params = 'fas_drvr.params'; end
    if isfile(fullfile(workdir, f_params)) || isfile(f_params), break, end
    con.prompt(' ******* FILE DOES NOT EXIST ******* ');
end
if isfile(fullfile(workdir, f_params)), pfile = fullfile(workdir, f_params); else, pfile = f_params; end
indexp = txt('index_last_dot', f_params, -1);   % indexp = -1 when there is no '.'

f_suggest = smsim.trim_text(['fas_drvr.' f_params(1:max(indexp, 0)) 'sum']);
con.prompt([' Enter name of summary file ("Enter" = ' f_suggest '):']);
f_sum = cut(con.read_line(), 400);
if txt('is_blank4', f_sum), f_sum = f_suggest; else, f_sum = smsim.trim_text(f_sum); end
files = smsim.TdFiles(workdir);   % closes the files when the run ends or stops, so a stop keeps the lines written
nout = files.open(f_sum);
wsum = @(t) fprintf(nout, '%s\n', t);

smsim.banner(nout);
wsum(message);
wsum([' output file: ' f_sum]);
wsum(' *** Results computed using FAS_DRVR ***');
[date, time_start] = smsim.date_and_time();
wsum('');
dl = txt('date_lines', date, time_start);
wsum(dl{1}); wsum(dl{2});
wsum('');

freq = zeros(0, 1, 'single');
con.prompt(' Enter individual frequencies? (y/n): ');
if txt('upper1', con.read_line()) == 'Y'
    con.prompt(' Enter nfreqs: ');
    nfreq = con.read_ints(1);
    freq = zeros(nfreq, 1, 'single');
    for i = 1:nfreq
        con.prompt('    Enter frequency for FAS: ');
        freq(i) = single(con.read_list(1));
    end
else
    con.prompt(' Enter freqlow, freqhigh, nfreq (freq .ne. 0!): ');
    v = con.read_list(3);
    nfreq = fix(v(3));
    freqlow = single(v(1)); freqhigh = single(v(2));
    if freqlow == 0 || freqhigh == 0
        con.prompt(' ******* FREQ = 0 NOT ALLOWED; ABORTING!! *******');
        fclose(nout);
        return
    end
    freq = zeros(nfreq, 1, 'single');
    for i = 1:nfreq
        if nfreq ~= 1, expo = single(i - 1) / single(nfreq - 1); else, expo = single(NaN); end
        freq(i) = freqlow * smsim.powf(freqhigh / freqlow, expo);
    end
end

per = zeros(0, 1, 'single');
damp = 0;
con.prompt(' Compute response spectrum? (y/n): ');
psvcalc = txt('upper1', con.read_line());
if psvcalc == 'Y'
    con.prompt(' Enter individual periods? (y/n): ');
    if txt('upper1', con.read_line()) == 'Y'
        con.prompt(sprintf(' Enter fractional damping, nperiods (max of %2d): ', NPERMAX));
        v = con.read_list(2);
        damp = v(1); nper = fix(v(2));
        per = zeros(nper, 1, 'single');
        for i = 1:nper
            con.prompt('    Enter oscillator period: ');
            per(i) = single(con.read_list(1));
        end
    else
        con.prompt(sprintf(' Enter fractional damping, perlow, perhigh, nperiods (max of %2d): ', NPERMAX));
        v = con.read_list(4);
        damp = v(1); nper = fix(v(4));
        perlow = single(v(2)); perhigh = single(v(3));
        if nper > NPERMAX
            con.prompt(sprintf(' *** ERROR ****** nper = %4d >  %3d; QUITTING!!!!', nper, NPERMAX));
            fclose(nout);
            return
        end
        per = zeros(nper, 1, 'single');
        for i = 1:nper
            if nper == 1
                per(i) = perlow;
            else
                per(i) = perlow * smsim.powf(perhigh / perlow, single(i - 1) / single(nper - 1));
            end
        end
    end
else
    nper = 0;
end
damp = single(damp);

p = smsim.read_params(pfile, false);   % get_params(f_params, .false.)
smsim.write_params(nout, p, false);

while true
    con.prompt(' Rrup: ');
    r = single(con.read_list(1));
    con.prompt(' amag: ');
    amag = single(con.read_list(1));
    base = smsim.setup_run(p, double(amag), double(r), 'rrup', 0, 'iaorins', 1, 'idva', 0);   % rrup stays 0 in COMMON
    rmod = single(base.rmod); f_ff = single(base.f_ff);

    f_suggest = txt('mag_dist_name', f_params, indexp, '.mxxxxrps000000_fs.col', amag, rmod, ...
        [10 12 14 3 1; 100 11 14 4 1; 1000 10 14 5 1; Inf 9 14 6 1]);
    con.prompt([' Enter name of column file for FAS results ("Enter" = ' f_suggest '):']);
    f_col = cut(con.read_line(), 400);
    if txt('is_blank4', f_col), f_col = f_suggest; else, f_col = smsim.trim_text(f_col); end
    ncol = files.open(f_col);
    fprintf(ncol, '%s\n', [' Parameter file: ' f_params]);

    colfds = txt('stem_head', 'fds:', f_col, 12);
    colfvs = txt('stem_head', 'fvs:', f_col, 12);
    colfas = txt('stem_head', 'fas:', f_col, 12);
    big = repmat(' ', 1, 350);
    segs = {5, 5, 'M'; 10, 13, 'Rrup'; 17, 20, 'F_FF'; 26, 28, 'Rps'; 31, 38, 'Freq(Hz)'; 43, 48, 'Per(s)'; ...
        50, 61, colfds; 63, 74, colfvs; 76, 87, colfas; 91, 97, 'ln_fas'};
    for k = 1:size(segs, 1), big = txt('place', big, segs{k, 1}, segs{k, 2}, segs{k, 3}); end
    iseg = 43;
    for iper = 1:nper
        iseg = iseg + 54;
        per_c = smsim.trim_text(smsim.f_(7, 3, per(iper)));
        n = numel(per_c);
        buf_c = ' FAS_OSCD_T0000000 FAS_OSCV_T0000000 FAS_OSCA_T0000000';
        buf_c = txt('place', buf_c, 19 - n, 18, per_c);
        buf_c = txt('place', buf_c, 37 - n, 36, per_c);
        buf_c = txt('place', buf_c, 55 - n, 54, per_c);
        big = txt('place', big, iseg + 1, iseg + 54, buf_c);
    end
    irecord_length = 97 + 54 * nper;
    fprintf(ncol, '%s\n', big(1:irecord_length));

    [date, time_start] = smsim.date_and_time(); %#ok<ASGLU>
    fds = single(smsim.smsimfas(freq(1:nfreq), base));   % iaorins = 1, idva = 0
    % spect_amp leaves r_ref = 1 in COMMON (gsprd option 2), so each later setup_run uses the changed Params
    if nfreq > 0, base = smsim.gsprd_freq_side_effects(base); end
    p = base.params;
    last = base;   % the run whose spect_scale and const_am0_gsprd values stay in COMMON
    psv = zeros(nper, nfreq, 'single');
    for iper = 1:nper
        perosc = per(iper);
        fosc = single(1) / perosc;
        runosc = smsim.setup_run(p, double(amag), double(r), 'rrup', 0, 'iaorins', 2, 'idva', 0, ...
            'fosc', double(fosc), 'damp', double(damp));
        psv(iper, :) = single(smsim.smsimfas(freq(1:nfreq), runosc)).';
        if nfreq > 0, runosc = smsim.gsprd_freq_side_effects(runosc); end
        p = runosc.params;
        last = runosc;
    end

    wsum('');
    wsum(' *********** NEW R AND M ***********');
    vals = {r, f_ff, rmod, amag, smsim.kappa_f(double(amag), p)};
    t = ' Rrup, f_ff, Rps, amag, kappa = ';
    for k = 1:numel(vals), t = [t ' ' smsim.es_(10, 3, vals{k})]; end %#ok<AGROW>
    wsum(t);
    sc = last.scale;
    wsum(['  const=  ' smsim.es_(10, 3, last.gs.const)]);   % const of the last smsimfas call
    if any(p.numsource == [1 2 11])
        vals = {amag, sc.stress, sc.fa, sc.fb};
        t = '  amag, stress, fa, fb= ';
    else
        vals = {amag, sc.fa, sc.fb};
        t = '  amag, fa, fb= ';
    end
    for k = 1:numel(vals), t = [t ' ' smsim.es_(10, 3, vals{k})]; end %#ok<AGROW>
    wsum(t);
    t = '  am0, am0b_m0fa= ';
    vals = {sc.am0, sc.am0b_m0};
    for k = 1:numel(vals), t = [t ' ' smsim.es_(10, 3, vals{k})]; end %#ok<AGROW>
    wsum(t);

    xmin = single(1.0e-30);
    twopi = single(2) * pi_;
    for i = 1:nfreq
        fr = freq(i);
        per4freq = single(1.0e10);
        if fr ~= 0, per4freq = single(1) / fr; end
        if fds(i) < xmin, fds4output = single(0); else, fds4output = fds(i); end
        fvs = (twopi * fr) * fds(i);
        if fvs < xmin, fvs = single(0); end
        fas = (twopi * fr) * fvs;
        if fas < xmin
            fas = single(0);
            alogfas = single(-99.9);
        else
            alogfas = smsim.logf(fas);
        end
        row = [' ' smsim.f_(4, 2, amag) ' ' smsim.f_(7, 2, r) ' ' smsim.f_(6, 2, f_ff) ' ' smsim.f_(7, 2, rmod) ...
            smsim.es_(10, 3, fr) smsim.es_(10, 3, per4freq) ' ' smsim.es_(12, 5, fds4output) ' ' smsim.es_(12, 5, fvs) ...
            ' ' smsim.es_(12, 5, fas) smsim.f_(9, 4, alogfas)];
        big = [row repmat(' ', 1, max(0, 350 - numel(row)))];
        iseg = 43;
        for iper = 1:nper
            iseg = iseg + 54;
            if psv(iper, i) < xmin
                fas_oscd = single(0); fas_oscv = single(0); fas_osca = single(0);
            else
                perosc = per(iper);
                fas_oscd = psv(iper, i) / (single(2) * pi_ / perosc);
                radfreq = single(2) * pi_ * fr;
                fas_oscv = radfreq * fas_oscd;
                fas_osca = radfreq * fas_oscv;
            end
            seg = ['       ' smsim.es_(11, 4, fas_oscd) '       ' smsim.es_(11, 4, fas_oscv) '       ' smsim.es_(11, 4, fas_osca)];
            big = txt('place', big, iseg + 1, iseg + 54, seg);
        end
        fprintf(ncol, '%s\n', big(1:irecord_length));
    end
    fclose(ncol);

    wsum('');
    [~, time_stop] = smsim.date_and_time();
    wsum('');
    wsum(txt('stop_line', time_stop));
    wsum([' Elapsed time (sec):  ' smsim.es_(10, 3, smsim.time_diff(time_start, time_stop))]);

    con.prompt(' Compute results for another r and M (y/n;"Enter"=quit)? ');
    if ~con.at_eof(), buf = con.read_line(); else, buf = ''; end
    if txt('is_blank4', buf) || (~isempty(buf) && any(buf(1) == 'nN')), break, end
end
fclose(nout);
end

function s = cut(s, n)
s = s(1:min(n, numel(s)));
end
