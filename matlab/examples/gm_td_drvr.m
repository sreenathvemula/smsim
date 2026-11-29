function gm_td_drvr(lines, workdir, echo)
%GM_TD_DRVR  MATLAB equivalent of gm_td_drvr.for: PGA, PGV, PGD, Arias intensity, durations and response spectra from
%   time-domain stochastic simulations (arithmetic and geometric means over the simulations of the params file).
%   gm_td_drvr(lines, workdir, echo) reads the same answers the Fortran program reads from standard input, one line per
%   prompt and in the same order (lines is a cellstr, or the name of a text file that holds them), so a control file made
%   for gm_td_drvr works here. workdir is the folder of the input and output files (default '.'), echo true prints the
%   prompts (default false). The prompts, in order (a prompt marked [..] is asked only under that condition):
%     message line
%     params file name                           (blank line quits; re-asked until the file exists)
%     summary file name                          (blank = <params stem>.gmtd.sum)
%     compute response spectra? (y/n)
%     [y] individual periods? (y/n)
%         [y] damping, nper, then nper periods   (list-directed, one period per read)
%         [n] standard 91 periods? (y/n)
%             [y] damping
%             [n] damping, perlow, perhigh, nper (log-spaced)
%     amag                                       list-directed
%     dist                                       list-directed
%     [y] column file name for the response spectra   (blank = suggested name, uses rmod)
%         [not individual periods] write pga, pgv, pgd to a column file? (y/n)
%             [y] its name                       (blank = suggested name, uses r)
%     save acc and vel time series? (y/n)
%         [y] which simulation, then the file name (blank = suggested name, uses rmod)
%     compute another r and M? (blank or n quits; anything else returns to amag)
%   Output files as in Fortran: the summary file (banner, write_params echo, one block per M and R), the response spectra
%   column file, the pga/pgv/pgd column file, the time series file (T A V D) and SD_sims.out (written by gm_td when
%   response spectra are computed; see smsim.write_sd_sims for its column quirk). File names are relative to workdir.
%   rrup is not set by the Fortran driver (0), as in a_ts_drvr. The random generator is started again from the seed of
%   the params file for every M and R, because gm_td does so.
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
R_SLOTS = [10 9 11 3 1; 100 8 11 4 1; Inf 7 11 5 1];
per = smsim.td_standard_periods();

con.prompt(' Enter a message, if desired: ');
message = cut(con.read_line(), 80);

while true
    con.prompt(' Enter name of file with parameters (press "Enter" to quit): ');
    f_params = smsim.trim_text(cut(con.read_line(), 200));
    if isempty(f_params), return, end
    if isfile(fullfile(workdir, f_params)) || isfile(f_params), break, end
    con.prompt(' ******* FILE DOES NOT EXIST ******* ');
end
if isfile(fullfile(workdir, f_params)), pfile = fullfile(workdir, f_params); else, pfile = f_params; end
indexp = txt('index_last_dot', f_params, 1);

f_suggest = smsim.trim_text([f_params(1:indexp) 'gmtd.sum']);
con.prompt([' Enter name of summary file ("Enter" = ' f_suggest '):']);
f_out = cut(con.read_line(), 200);
if txt('is_blank4', f_out), f_out = f_suggest; else, f_out = smsim.trim_text(f_out); end
nout = files.open(f_out);
u_nout = units.open_unit();
wsum = @(t) fprintf(nout, '%s\n', t);

smsim.banner(nout);
wsum(message);
wsum([' summary file: ' pad_to(f_out(1:min(20, numel(f_out))), 20)]);
wsum(' *** Results computed using gm_td_drvr ***');
[date, time_start] = smsim.date_and_time();
wsum('');
dl = txt('date_lines', date, time_start);
wsum(dl{1}); wsum(dl{2});
wsum('');
wsum([' file with parameters: ' f_params]);

con.prompt(' Compute response spectra? (y/n): ');
psvcalc = txt('upper1', smsim.trim_text(con.read_line()));
indvidper = ' ';
damp = 0;
if psvcalc == 'Y'
    con.prompt(' Enter individual periods? (y/n): ');
    indvidper = txt('upper1', smsim.trim_text(con.read_line()));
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
        standard = txt('upper1', smsim.trim_text(con.read_line()));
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
    write_pavd = ' ';
    t_pgd = []; t_pgv = []; t_pga = [];
    if psvcalc == 'Y'
        f_suggest = txt('mag_dist_name', f_params, indexp, '.mxxxxr00000_rs.td.col', amag, double(rmod), R_SLOTS);
        con.prompt([' Enter name of column file to contain response spectra ("Enter" = ' f_suggest '):']);
        f_col = cut(con.read_line(), 200);
        if txt('is_blank4', f_col), f_col = f_suggest; else, f_col = smsim.trim_text(f_col); end
        ncol = files.open(f_col);
        u_ncol = units.open_unit();
        fprintf(ncol, '%s\n', [' Parameter file: ' f_params]);
        colsd = txt('stem_head', ' sd:', f_col, 12);
        colpsv = txt('stem_head', 'psv:', f_col, 12);
        colpsa = txt('stem_head', 'psa:', f_col, 12);
        colsem = txt('stem_head', 'sem/psv:', f_col, 16);
        colsdgm = txt('stem_head', ' sdgm:', f_col, 14);
        colpsvgm = txt('stem_head', 'psvgm:', f_col, 14);
        colpsagm = txt('stem_head', 'psagm:', f_col, 14);
        colsemgm = txt('stem_head', 'sem_psvgm:', f_col, 18);
        fprintf(ncol, '%s\n', ['  damp      per     freq      M       R    F_FF    Rmod numsource  stress ' ...
            colsd ' ' colpsv ' ' colpsa ' ' colsem ' ' colsdgm ' ' colpsvgm ' ' colpsagm ' ' colsemgm]);
        if indvidper ~= 'Y'
            con.prompt(' Write pga, pgv, pgd to a column file? (y/n): ');
            write_pavd = txt('upper1', smsim.trim_text(con.read_line()));
            if write_pavd == 'Y'
                f_suggest = txt('mag_dist_name', f_params, indexp, '.mxxxxr00000_pavd.td.col', amag, double(r), R_SLOTS);
                con.prompt([' Enter name of column file for to contain pga, pgv, pgd ("Enter" = ' f_suggest '):']);
                f_pavd = cut(con.read_line(), 200);
                if txt('is_blank4', f_pavd), f_pavd = f_suggest; else, f_pavd = smsim.trim_text(f_pavd); end
                npavd = files.open(f_pavd);
                u_npavd = units.open_unit();
                tl = per(1); th = per(nper);
                tdiv = smsim.powf(th / tl, single(0.25));
                t_pga = [tl, tl * tdiv];
                t_pgv = [sqrt(th * tl / tdiv), sqrt(th * tl * tdiv)];
                t_pgd = [th / tdiv, th];
                line = '';
                cols = [4 15 24 34 45 54 67 76 86 94 106 119];
                names = {'t_pgd', 'pgdgm', 'w*pgdgm', 'w2*pgdgm', 't_pgv', 'pgvgm/w', 'pgvgm', 'w*pgvgm', 't_pga', ...
                    'pgagm/w2', 'pgagm/w', 'pgagm'};
                for k = 1:numel(cols), line = smsim.at_col(line, cols(k), names{k}); end
                fprintf(npavd, '%s\n', line);
            end
        end
    end

    con.prompt(' Save acc & vel time series? (y/n): ');
    save_avd = txt('upper1', smsim.trim_text(con.read_line()));
    nacc_save = 0;
    f_avd = '';
    if save_avd == 'Y'
        con.prompt(sprintf('    Save which simulation (out of %4d)? ', p.nsims));
        nacc_save = con.read_ints(1);
        f_suggest = txt('mag_dist_name', f_params, indexp, '.mxxxxr00000_avd.td.col', amag, double(rmod), R_SLOTS);
        con.prompt(['    Enter file name for time series ("Enter" = ' f_suggest '):']);
        f_avd = cut(con.read_line(), 200);
        if strcmp(pad_to(f_avd(1:min(3, numel(f_avd))), 3), '   '), f_avd = f_suggest; else, f_avd = smsim.trim_text(f_avd); end
    end

    [date, time_start] = smsim.date_and_time(); %#ok<ASGLU>
    grid = smsim.get_npts_for_td_calcs(p, run);
    rng = smsim.Rng(smsim.iseed_from_seed(p.seed));   % gm_td sets iseed itself
    sdpath = '';
    if psvcalc == 'Y', sdpath = fullfile(workdir, 'SD_sims.out'); end
    [res, run] = smsim.gm_td(p, run, grid, rng, per(1:nper), damp, psvcalc == 'Y', nacc_save, p.nsims, sdpath);
    p = run.params;   % COMMON changes of acc_ts persist for the next M and R
    if psvcalc == 'Y', units.close_unit(units.open_unit()); end   % gm_td opens and closes SD_sims.out

    if save_avd == 'Y'
        dt = single(p.dt);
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
    wsum('');
    wsum(' *********** NEW R AND M ***********');
    % format (a, 1p, 3(1x,e10.3)) holds three values, so the other two go on a second record
    wsum([' r, f_ff, rmod, amag, kappa = ' ' ' smsim.es_(10, 3, r) ' ' smsim.es_(10, 3, f_ff) ' ' smsim.es_(10, 3, rmod)]);
    wsum([' ' smsim.es_(10, 3, amag) ' ' smsim.es_(10, 3, smsim.kappa_f(double(amag), p))]);
    if psvcalc == 'Y'
        wsum(['  File with response spectra: ' pad_to(f_col(1:min(30, numel(f_col))), 30)]);
    else
        wsum('  No response spectra computed');
    end
    wsum(['  const=  ' smsim.es_(10, 3, run.gs.const)]);
    durs = single(grid.dursource); durp = single(grid.durpath); durex = single(grid.durex);
    if any(p.numsource == [1 2])
        wsum(['  amag, stress, fa, fb, dursource, durpath, durex= ' smsim.f_(6, 3, amag) ' ' smsim.es_(9, 2, sc.stress) ...
            ' ' smsim.es_(10, 3, sc.fa) ' ' smsim.es_(10, 3, sc.fb) ' ' smsim.es_(9, 2, durs) ' ' ...
            smsim.es_(9, 2, durp) ' ' smsim.es_(9, 2, durex)]);
    else
        wsum(['  amag, fa, fb, dursource, durpath, durex= ' smsim.f_(6, 3, amag) ' ' smsim.es_(10, 3, sc.fa) ' ' ...
            smsim.es_(10, 3, sc.fb) ' ' smsim.es_(9, 2, durs) ' ' smsim.es_(9, 2, durp) ' ' smsim.es_(9, 2, durex)]);
    end
    wsum(['  am0, am0b_m0fa= ' ' ' smsim.es_(10, 3, sc.am0) ' ' smsim.es_(10, 3, sc.am0b_m0)]);
    dt = single(p.dt);
    wsum(['  npw2, ntaper, dt, te, total duration = ' smsim.i_(6, grid.npw2) ' ' smsim.i_(6, grid.ntaper) ' ' ...
        smsim.f_(8, 5, dt) ' ' smsim.f_(6, 1, single(grid.te)) ' ' smsim.f_(6, 1, single(grid.npw2) * dt)]);

    wsum('  pgdam(cm)  sem/pgdam  pgvam(cm/s)  sem/pgvam  pgaam(cm/s2)  sem/pgaam');
    s1 = @(x) single(x);
    wsum([' ' smsim.es_(10, 3, res.pgdsim) ' ' smsim.es_(10, 3, (s1(res.pgdsim_std) / sqn) / s1(res.pgdsim)) '  ' ...
        smsim.es_(10, 3, res.pgvsim) ' ' smsim.es_(10, 3, (s1(res.pgvsim_std) / sqn) / s1(res.pgvsim)) '   ' ...
        smsim.es_(10, 3, res.pgasim) ' ' smsim.es_(10, 3, (s1(res.pgasim_std) / sqn) / s1(res.pgasim))]);
    wsum('  pgdgm(cm)  sem_pgdgm  pgvgm(cm/s)  sem_pgvgm  pgagm(cm/s2)  sem_pgagm');
    inv = single(1) / sqn;
    wsum([' ' smsim.es_(10, 3, res.pgdsimgm) ' ' smsim.es_(10, 3, smsim.powf(s1(res.pgdsimgm_fctr), inv)) '  ' ...
        smsim.es_(10, 3, res.pgvsimgm) ' ' smsim.es_(10, 3, smsim.powf(s1(res.pgvsimgm_fctr), inv)) '   ' ...
        smsim.es_(10, 3, res.pgasimgm) ' ' smsim.es_(10, 3, smsim.powf(s1(res.pgasimgm_fctr), inv))]);
    wsum(' Arias intensity(cm/s)  sem/Arias');
    wsum(['          ' smsim.es_(10, 3, res.arias) '          ' smsim.es_(10, 3, (s1(res.arias_std) / sqn) / s1(res.arias))]);
    wsum(' Arias intensitygm(cm/s) sem_Ariasgm');
    wsum(['              ' smsim.es_(10, 3, res.ariasgm) '  ' smsim.es_(10, 3, smsim.powf(s1(res.ariasgm_fctr), inv))]);

    if psvcalc == 'Y'
        wsum(['  Fractional oscillator damping = ' smsim.f_(6, 3, damp)]);
        wsum(['    per(s)      freq   psv(cm/s)    sem/psv   psa(cm/s2) psd(cm)  psvgm(cm/s)  psvgm_sem  ' ...
            'psagm(cm/s2) psdgm(cm)']);
        if any(p.numsource == [1 2 11]), stress_out = sc.stress; else, stress_out = single(0); end
        for i = 1:nper
            pr = per(i);
            w = twopi / pr;
            psv = s1(res.psvsim(i)); psvgm = s1(res.psvsimgm(i));
            sem = (s1(res.psvsim_std(i)) / sqn) / psv;
            semgm = smsim.powf(s1(res.psvsimgm_fctr(i)), inv);
            wsum([' ' smsim.f_(9, 4, pr) ' ' smsim.f_(9, 4, single(1) / pr) ' ' smsim.es_(10, 3, psv) ' ' smsim.es_(10, 3, sem) ...
                ' ' smsim.es_(10, 3, w * psv) ' ' smsim.es_(10, 3, psv / w) '  ' smsim.es_(10, 3, psvgm) ' ' ...
                smsim.es_(10, 3, semgm) '  ' smsim.es_(10, 3, w * psvgm) ' ' smsim.es_(10, 3, psvgm / w)]);
            fprintf(ncol, '%s\n', [' ' smsim.f_(5, 3, damp) ' ' smsim.f_(8, 4, pr) ' ' smsim.f_(8, 3, single(1) / pr) ' ' ...
                smsim.f_(6, 3, amag) ' ' smsim.f_(7, 2, r) ' ' smsim.f_(7, 2, f_ff) ' ' smsim.f_(7, 2, rmod) ...
                '        ' smsim.i_(2, p.numsource) ' ' smsim.f_(7, 2, stress_out) ...
                '   ' smsim.es_(10, 3, psv / w) '   ' smsim.es_(10, 3, psv) '   ' smsim.es_(10, 3, w * psv) ...
                '       ' smsim.es_(10, 3, sem) ...
                '     ' smsim.es_(10, 3, psvgm / w) '     ' smsim.es_(10, 3, psvgm) ...
                '     ' smsim.es_(10, 3, w * psvgm) '         ' smsim.es_(10, 3, semgm)]);
        end
        fclose(ncol);
        units.close_unit(u_ncol);
        if write_pavd == 'Y'
            pgd = s1(res.pgdsimgm); pgv = s1(res.pgvsimgm); pga = s1(res.pgasimgm);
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
    wsum([' Elapsed time (sec):  ' smsim.es_(10, 3, smsim.time_diff(time_start, time_stop))]);

    con.prompt(' Compute results for another r and M? (y/n;"Enter"=quit): ');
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
