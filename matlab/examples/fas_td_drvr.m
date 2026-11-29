function fas_td_drvr(lines, workdir, echo)
%FAS_TD_DRVR  MATLAB equivalent of fas_td_drvr.for: Fourier spectra, PGA, PGV, PGD, Arias intensity and response spectra
%   from time-domain stochastic simulations (arithmetic means only), using smsim.fs_td (the port of fs_td.for).
%   fas_td_drvr(lines, workdir, echo) reads the same answers the Fortran program reads from standard input, one line per
%   prompt and in the same order (lines is a cellstr, or the name of a text file that holds them). Note that fs_td itself
%   asks for the Fourier-spectra file name, after the simulations. workdir is the folder of the input and output files
%   (default '.'), echo true prints the prompts (default false). The prompts, in order (a prompt marked [..] is asked
%   only under that condition):
%     message line
%     params file name                           (blank line quits; re-asked until the file exists)
%     summary file name                          (blank = <params stem>.fas_td_drvr.sum)
%     compute response spectra? (y/n)
%     [y] individual periods? (y/n)
%         [y] damping, nper, then nper periods   (list-directed, one period per read)
%         [n] standard 91 periods? (y/n)
%             [y] damping
%             [n] damping, perlow, perhigh, nper (log-spaced)
%     amag                                       list-directed
%     dist                                       list-directed
%     [y] column file name for the response spectra   (blank = <stem>.fas_td_drvr_rs.col)
%         [not individual periods] write pga, pgv, pgd to a column file? (y/n)
%             [y] its name                       (blank = <stem>.fas_td_drvr_pga_pgv_pgd.col)
%     save acc and vel time series? (y/n)
%         [y] which simulation, then the file name (blank = fas_td_drvr_avd_time_series.col)
%     column file name for the Fourier spectra   (asked inside fs_td; blank = <stem>.mMMMMrRRRRR_fs.td.col)
%     compute another r and M? (blank or n quits; anything else returns to amag)
%   Output files as in Fortran: the summary file (banner, write_params echo, one block per M and R), the response spectra
%   column file, the pga/pgv/pgd file, the time series file (T A V D) and the Fourier-spectra column file. rrup stays 0,
%   as in the Fortran drivers. fs_td starts the random generator again from the seed for every M and R, so the same M and
%   R give the same series. Unlike gm_td, fs_td writes no SD_sims.out.
if nargin < 2 || isempty(workdir), workdir = '.'; end
if nargin < 3, echo = false; end
if ischar(lines) || isstring(lines)
    lines = regexp(fileread(char(lines)), '\r?\n', 'split');
    if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end
end
units = smsim.FortranUnits();   % the units of the Fortran run: the time-series file is never closed (smsim.FortranUnits)
files = smsim.TdFiles(workdir);   % closes the files when the run ends or stops, so a stop keeps the lines written
cleanup = onCleanup(@() finish_run(files, units)); %#ok<NASGU>
con = smsim.Console(lines, echo);
txt = @(varargin) smsim.td_driver_text(varargin{:});
c = smsim.constants();
twopi = single(c.TWOPI);
per = smsim.td_standard_periods();

con.prompt(' Enter a message, if desired: ');
message = cut(con.read_line(), 80);

while true
    con.prompt(' Enter name of file with parameters ("Enter" to quit): ');
    f_params = smsim.trim_text(cut(con.read_line(), 200));
    if isempty(f_params), return, end
    if isfile(fullfile(workdir, f_params)) || isfile(f_params), break, end
    con.prompt(' ******* FILE DOES NOT EXIST ******* ');
end
if isfile(fullfile(workdir, f_params)), pfile = fullfile(workdir, f_params); else, pfile = f_params; end
indexp = txt('index_last_dot', f_params, 1);

f_suggest = smsim.trim_text([f_params(1:indexp) 'fas_td_drvr.sum']);
con.prompt([' Enter name of summary file ("Enter" = ' f_suggest '):']);
f_out = cut(con.read_line(), 2200);
if txt('is_blank4', f_out), f_out = f_suggest; else, f_out = smsim.trim_text(f_out); end
nout = files.open(f_out);
u_nout = units.open_unit();
wsum = @(t) fprintf(nout, '%s\n', t);

smsim.banner(nout);
wsum(message);
wsum([' summary file: ' f_out]);
wsum(' *** Results computed using fas_td_drvr ***');
[date, time_start] = smsim.date_and_time();
wsum('');
dl = txt('date_lines', date, time_start);
wsum(dl{1}); wsum(dl{2});
wsum('');
wsum([' file with parameters: ' f_params]);

con.prompt(' Compute response spectrum? (y/n): ');
psvcalc = txt('upper1', con.read_line());
indvidper = ' ';
damp = 0;
if psvcalc == 'Y'
    con.prompt(' Enter individual periods? (y/n): ');
    indvidper = txt('upper1', con.read_line());
    if indvidper == 'Y'
        con.prompt(' Enter fractional damping, nperiods: ');
        v = con.read_list(2);
        damp = v(1); nper = fix(v(2));
        per = zeros(nper, 1, 'single');
        for i = 1:nper
            con.prompt('    Enter oscillator period: ');
            per(i) = single(con.read_list(1));
        end
    else
        con.prompt(' Use standard set of 91 periods? (y/n): ');
        standard = txt('upper1', con.read_line());
        nper = 91;
        if standard == 'Y'
            con.prompt(' Enter fractional damping: ');
            damp = con.read_list(1);
        else
            con.prompt(' Enter fractional damping, perlow, perhigh, nper: ');
            v = con.read_list(4);
            damp = v(1); nper = fix(v(4));
            perlow = single(v(2)); perhigh = single(v(3));
            per = zeros(nper, 1, 'single');
            for i = 1:nper
                if nper == 1
                    per(i) = perlow;
                else
                    per(i) = perlow * smsim.powf(perhigh / perlow, single(i - 1) / single(nper - 1));
                end
            end
        end
    end
else
    nper = 0;
end
damp = single(damp);

p = smsim.read_params(pfile, true);
smsim.write_params(nout, p, true);

while true
    con.prompt(' amag: ');
    amag = single(con.read_list(1));
    con.prompt(' dist: ');
    r = single(con.read_list(1));
    run = smsim.setup_run(p, double(amag), double(r), 'rrup', 0);
    rmod = single(run.rmod); f_ff = single(run.f_ff);

    f_col = ''; ncol = -1; npavd = -1;
    write_avd = 'N';
    t_pgd = []; t_pgv = []; t_pga = [];
    if psvcalc == 'Y'
        f_suggest = smsim.trim_text([f_params(1:indexp) 'fas_td_drvr_rs.col']);
        con.prompt([' Enter name of column file to contain response spectra: ("Enter" = ' f_suggest '):']);
        f_col = cut(con.read_line(), 80);
        if txt('is_blank4', f_col), f_col = f_suggest; else, f_col = smsim.trim_text(f_col); end
        ncol = files.open(f_col);
        u_ncol = units.open_unit();
        fprintf(ncol, '%s\n', ' Program file: FAS_TD_DRVR');
        fprintf(ncol, '%s\n', [' Parameter file: ' f_params]);
        colsd = txt('stem_head', 'sd:', f_col, 11, true);
        colpsv = txt('stem_head', 'psv:', f_col, 12, true);
        colsem = txt('stem_head', 'sem/psv:', f_col, 16, true);
        colpsa = txt('stem_head', 'psa:', f_col, 12, true);
        colpsag = txt('stem_head', 'psa(g):', f_col, 15, true);
        fprintf(ncol, '%s\n', ['    M      r   f_ff   rmod      per     freq ' colsd ' ' colpsv ' ' colpsa ' ' colpsag ' ' colsem]);
        if indvidper ~= 'Y'
            con.prompt(' Write pga, pgv, pgd to a column file? (y/n): ');
            write_avd = txt('upper1', con.read_line());
            if write_avd == 'Y'
                f_suggest = smsim.trim_text([f_params(1:indexp) 'fas_td_drvr_pga_pgv_pgd.col']);
                con.prompt([' Enter name of column file to contain pga, pgv, pgd: (cr = ' f_suggest '):']);
                f_pavd = cut(con.read_line(), 80);
                if txt('is_blank4', f_pavd), f_pavd = f_suggest; else, f_pavd = smsim.trim_text(f_pavd); end
                npavd = files.open(f_pavd);
                u_npavd = units.open_unit();
                tl = per(1); th = per(nper);
                tdiv = smsim.powf(th / tl, single(0.25));
                t_pga = [tl, tl * tdiv];
                t_pgv = [sqrt(th * tl / tdiv), sqrt(th * tl * tdiv)];
                t_pgd = [th / tdiv, th];
                line = '';
                cols = [4 17 26 36 45 56 69 78 86 96 108 121];
                names = {'t_pgd', 'pgd', 'w*pgd', 'w2*pgd', 't_pgv', 'pgv/w', 'pgv', 'w*pgv', 't_pga', 'pga/w2', 'pga/w', 'pga'};
                for k = 1:numel(cols), line = smsim.at_col(line, cols(k), names{k}); end
                fprintf(npavd, '%s\n', line);
            end
        end
    end

    con.prompt(' Save acc & vel time series? (y/n): ');
    save_avd = txt('upper1', con.read_line());
    nacc_save = 0;
    f_avd = '';
    if save_avd == 'Y'
        con.prompt(sprintf('    Save which simulation (out of %4d)? ', p.nsims));
        nacc_save = con.read_ints(1);
        con.prompt('    Enter file name for time series (cr=fas_td_drvr_avd_time_series.col): ');
        f_avd = cut(con.read_line(), 80);
        if strcmp(pad_to(f_avd(1:min(3, numel(f_avd))), 3), '   ')
            f_avd = 'fas_td_drvr_avd_time_series.col';
        else
            f_avd = smsim.trim_text(f_avd);
        end
    end

    [date, time_start] = smsim.date_and_time(); %#ok<ASGLU>
    grid = smsim.get_npts_for_td_calcs(p, run);
    [res, run] = smsim.fs_td(p, run, grid, per(1:nper), damp, psvcalc == 'Y', nacc_save, p.nsims, f_params, con, workdir);
    p = run.params;   % COMMON changes of acc_ts persist for the next M and R
    units.close_unit(units.open_unit());   % fs_td opens and closes the file of Fourier spectra

    dt = single(p.dt);
    if save_avd == 'Y'
        rec = cell(grid.npw2 + 1, 1);
        rec{1} = smsim.at_col(smsim.at_col(smsim.at_col(smsim.at_col('', 12, 'T'), 24, 'A'), 36, 'V'), 48, 'D');
        for i = 1:grid.npw2
            rec{i + 1} = [' ' smsim.f_(11, 6, single(i - 1) * dt) ' ' smsim.es_(11, 4, res.acc_save(i)) ' ' ...
                smsim.es_(11, 4, res.vel_save(i)) ' ' smsim.es_(11, 4, res.dis_save(i))];
        end
        units.write_series(units.open_unit(), fullfile(workdir, f_avd), rec);   % never closed in Fortran
    end

    nsims = p.nsims;
    sqn = sqrt(single(nsims));
    sc = run.scale;
    s1 = @(x) single(x);
    wsum('');
    wsum(' *********** NEW R AND M ***********');
    wsum([' r, f_ff, rmod, amag, kappa = ' ' ' smsim.es_(10, 3, r) ' ' smsim.es_(10, 3, f_ff) ' ' smsim.es_(10, 3, rmod) ' ' ...
        smsim.es_(10, 3, amag) ' ' smsim.es_(10, 3, smsim.kappa_f(double(amag), p))]);
    wsum(['  Time Start:  ' time_start]);
    if psvcalc == 'Y', wsum(['  Column file with RS: ' f_col]); end
    wsum(['  const=  ' smsim.es_(10, 3, run.gs.const)]);
    durex = single(grid.durex);
    if any(p.numsource == [1 2 11])
        wsum(['  amag, stress, fa, fb, durex= ' smsim.f_(6, 3, amag) smsim.es_(9, 2, sc.stress) smsim.es_(10, 3, sc.fa) ...
            smsim.es_(10, 3, sc.fb) smsim.es_(9, 2, durex)]);
    else
        wsum(['  amag, fa, fb, durex= ' smsim.f_(6, 3, amag) smsim.es_(10, 3, sc.fa) smsim.es_(10, 3, sc.fb) ...
            smsim.es_(9, 2, durex)]);
    end
    wsum(['  am0, am0b_m0fa= ' ' ' smsim.es_(10, 3, sc.am0) ' ' smsim.es_(10, 3, sc.am0b_m0)]);
    wsum(['  npw2, dt, total duration = ' smsim.i_(6, grid.npw2) smsim.f_(8, 5, dt) smsim.f_(6, 1, single(grid.npw2) * dt)]);
    wsum('    pgd(cm)   sem/pgd  pgv(cm/s)  sem/pgv  pga(cm/s2)  sem/pga');
    vals = {s1(res.pgdsim), (s1(res.pgdsim_std) / sqn) / s1(res.pgdsim), s1(res.pgvsim), ...
        (s1(res.pgvsim_std) / sqn) / s1(res.pgvsim), s1(res.pgasim), (s1(res.pgasim_std) / sqn) / s1(res.pgasim)};
    t = '';
    for k = 1:numel(vals), t = [t ' ' smsim.es_(10, 2, vals{k})]; end %#ok<AGROW>
    wsum(t);
    wsum(' Arias intensity(cm/s)  sem/Arias');
    wsum(['           ' ' ' smsim.es_(10, 2, s1(res.arias)) ' ' smsim.es_(10, 2, (s1(res.arias_std) / sqn) / s1(res.arias))]);

    if psvcalc == 'Y'
        wsum(['  Fractional oscillator damping = ' smsim.f_(6, 3, damp)]);
        wsum('    M      r   f_ff   rmod     per     freq  psv(cm/s)    sem/psv  psa(cm/s2)   psa(g)     psd(cm)');
        for i = 1:nper
            pr = per(i);
            w = twopi / pr;
            psv = s1(res.psvsim(i));
            sem = (s1(res.psvsim_std(i)) / sqn) / psv;
            wsum([' ' smsim.f_(4, 2, amag) ' ' smsim.f_(6, 2, r) ' ' smsim.f_(6, 2, f_ff) ' ' smsim.f_(6, 2, rmod) ' ' ...
                smsim.f_(8, 4, pr) ' ' smsim.f_(8, 3, single(1) / pr) ' ' smsim.es_(10, 3, psv) ' ' smsim.es_(10, 3, sem) ...
                ' ' smsim.es_(10, 3, w * psv) ' ' smsim.es_(10, 3, w * psv / single(981)) ' ' smsim.es_(10, 3, psv / w)]);
            fprintf(ncol, '%s\n', [' ' smsim.f_(4, 2, amag) ' ' smsim.f_(6, 2, r) ' ' smsim.f_(6, 2, f_ff) ' ' ...
                smsim.f_(6, 2, rmod) ' ' smsim.f_(7, 3, pr) ' ' smsim.f_(8, 3, single(1) / pr) '  ' smsim.es_(10, 3, psv / w) ...
                '   ' smsim.es_(10, 3, psv) '   ' smsim.es_(10, 3, w * psv) '      ' smsim.es_(10, 3, w * psv / single(981)) ...
                '       ' smsim.es_(10, 3, sem)]);
        end
        fclose(ncol);
        units.close_unit(u_ncol);
        if write_avd == 'Y'
            pgd = s1(res.pgdsim); pgv = s1(res.pgvsim); pga = s1(res.pgasim);
            for i = 1:2
                tpgd = t_pgd(i); tpgv = t_pgv(i); tpga = t_pga(i);
                parts = {tpgd, pgd, pgd * (twopi / tpgd), pgd * ((twopi / tpgd) * (twopi / tpgd)); ...
                    tpgv, pgv / (twopi / tpgv), pgv, pgv * (twopi / tpgv); ...
                    tpga, pga / ((twopi / tpga) * (twopi / tpga)), pga / (twopi / tpga), pga};
                t = '';
                for k = 1:3
                    t = [t ' ' smsim.f_(7, 3, parts{k, 1}) ' ' smsim.es_(10, 3, parts{k, 2}) ' ' ...
                        smsim.es_(10, 3, parts{k, 3}) ' ' smsim.es_(10, 3, parts{k, 4})]; %#ok<AGROW>
                end
                fprintf(npavd, '%s\n', t);
            end
            fclose(npavd);
            units.close_unit(u_npavd);
        end
    end

    wsum('');
    [~, time_stop] = smsim.date_and_time();
    wsum('');
    wsum([' Time Stop: ' time_stop(1:2) ':' time_stop(3:4) ':' time_stop(5:10)]);
    wsum([' Elapsed time (sec):  ' smsim.es_(10, 3, smsim.time_diff(time_start, time_stop))]);

    con.prompt(' Compute results for another r and M (y/n;"Enter"=quit)? ');
    if ~con.at_eof(), buf = con.read_line(); else, buf = ''; end
    if txt('is_blank4', buf) || (~isempty(buf) && any(buf(1) == 'nN')), break, end
end
fclose(nout);
units.close_unit(u_nout);
end

function finish_run(files, units)
% the files are closed first, then the buffers of the unclosed units are written (STOP or normal end)
files.closeall();
units.finish();
end

function s = cut(s, n)
s = s(1:min(n, numel(s)));
end

function s = pad_to(s, n)
s = char(s);
if numel(s) > n, s = s(1:n); else, s = [s repmat(' ', 1, n - numel(s))]; end
end
