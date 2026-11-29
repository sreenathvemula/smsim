function gm_rv_drvr(lines, workdir, echo)
%GM_RV_DRVR  MATLAB equivalent of gm_rv_drvr.for: PGD, PGV, PGA and response spectra by random-vibration theory.
%   FAST VERSION of examples/gm_rv_drvr.m: the random-vibration moments and peak factors come from smsim.rv_gm_fast (vectorised double precision), the text output is the exact code.
%   Same inputs and output files. Put matlab/examples/fast on the path before matlab/examples (or cd into it) to use it.
%   gm_rv_drvr(lines, workdir, echo) reads the same answers the Fortran program reads from standard input, one line per
%   prompt and in the same order (lines is a cellstr, or the name of a text file that holds them), so a control file made
%   for gm_rv_drvr works here. workdir is the folder of the input and output files (default '.'), echo true prints the
%   prompts (default false). The prompts, in order (a prompt marked [..] is asked only under that condition):
%     message line
%     params file name                           (blank line quits; re-asked until the file exists)
%     summary file name                          (blank = <params stem>.gmrv.sum)
%     compute response spectra? (y/n)
%     [y] individual periods? (y/n)
%     [y, individual] damping, nper              then nper periods (list-directed, may span lines)
%     [y, not individual] standard 91 periods? (y/n)
%         [y] damping
%         [n] damping, perlow, perhigh, nper     (log-spaced periods)
%     amag                                       list-directed
%     dist                                       list-directed
%     [y] column file name for response spectra  (blank = suggested name)
%     [y, not individual] write pga, pgv, pgd column file? (y/n), then its name
%     compute another r and M? (blank or n quits; anything else goes back to amag)
%   Output files, as in Fortran: the summary file (banner, echo of the params file, tables and headings, line for line as
%   Fortran writes them apart from the date, time and elapsed-time lines), the response spectra column file (.rv.col) and
%   the optional pga/pgv/pgd column file. File names are relative to workdir. Calls rmod_calc, get_fup and gm_rv with
%   rrup = 0, as the Fortran driver does. One smsim.RvCommon carries the values that Fortran leaves in COMMON from one
%   gm_rv call to the next, and the parameters returned by gm_rv carry what gsprd_freq overwrites in COMMON.
if nargin < 2 || isempty(workdir), workdir = '.'; end
if nargin < 3, echo = false; end
if ischar(lines) || isstring(lines)
    lines = regexp(fileread(char(lines)), '\r?\n', 'split');
    if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end
end
con = smsim.Console(lines, echo);
S = @single;
files = smsim.rv_Files();
cleanup = onCleanup(@() files.closeall()); %#ok<NASGU>
    function fid = openw(name)
        fid = files.open(fullfile(workdir, name));
    end
txt = @(varargin) smsim.td_driver_text(varargin{:});

per = [smsim.td_standard_periods().' repmat(S(0.001), 1, 309)];
common = smsim.RvCommon();

con.prompt(' Enter a message, if desired: ');
message = con.read_line();

while true
    con.prompt(' ****** NOTE ******');
    con.prompt(' This program uses the Vanmarcke/Der Kiureghian');
    con.prompt(' rms-to-peak factor.');
    con.prompt(' Enter name of file with parameters (press "Enter" to quit): ');
    f_params = con.read_line();
    if txt('is_blank4', f_params), return, end
    f_params = smsim.trim_text(f_params);
    if isfile(fullfile(workdir, f_params)) || isfile(f_params), break, end
    con.prompt(' ******* FILE DOES NOT EXIST ******* ');
end
if isfile(f_params), pfile = f_params; else, pfile = fullfile(workdir, f_params); end
indexp = txt('index_last_dot', f_params, 1);   % position of the last '.', 1 if there is none

f_suggest = smsim.trim_text([f_params(1:indexp) 'gmrv.sum']);
con.prompt([' Enter name of summary file ("Enter" = ' f_suggest '):']);
f_sum = con.read_line();
if txt('is_blank4', f_sum), f_sum = f_suggest; else, f_sum = smsim.trim_text(f_sum); end
nu_sum = openw(f_sum);
wsum = @(t) fprintf(nu_sum, '%s\n', t);

smsim.banner(nu_sum);
wsum(pad(message, 80));
wsum([' output file: ' f_sum]);
wsum(' *** Results computed using GM_RV_DRVR ***');
[date, time_start] = smsim.date_and_time();
dl = txt('date_lines', date, time_start);
wsum('');
wsum(dl{1});
wsum(dl{2});
wsum('');
wsum([' file with parameters: ' pad(f_params, 20)]);

con.prompt(' Compute response spectra? (y/n): ');
psvcalc = upper(smsim.trim_text(con.read_line()));
indvidper = '';
damp = S(0.0);
if strncmp(psvcalc, 'Y', 1)
    con.prompt(' Enter individual periods? (y/n): ');
    indvidper = upper(smsim.trim_text(con.read_line()));
    if strncmp(indvidper, 'Y', 1)
        con.prompt(' Enter fractional damping, nperiods: ');
        v = con.read_list(2);
        damp = S(v(1)); nper = floor(v(2));
        con.prompt('    Enter oscillator periods (space or comma separated, single or multiple lines): ');
        per(1:nper) = S(con.read_list(nper));
    else
        con.prompt(' Use standard set of 91 periods? (y/n): ');
        standard = upper(smsim.trim_text(con.read_line()));
        nper = 91;
        if strncmp(standard, 'Y', 1)
            con.prompt(' Enter fractional damping: ');
            v = con.read_list(1);
            damp = S(v(1));
        else
            con.prompt(' Enter fractional damping, perlow, perhigh, nper: ');
            v = con.read_list(4);
            damp = S(v(1)); perlow = S(v(2)); perhigh = S(v(3)); nper = floor(v(4));
            for i = 0:nper - 1
                % perlow * (perhigh/perlow)**(float(i-1)/float(nper-1)), all REAL
                if nper == 1
                    per(i + 1) = perlow;
                else
                    per(i + 1) = perlow * smsim.powf(perhigh / perlow, S(i) / S(nper - 1));
                end
            end
        end
    end
else
    nper = 0;
end

p = smsim.read_params(pfile, false);
smsim.write_params(nu_sum, p, false);
fup = smsim.get_fup(p.fm, p.akappa, p.amp_cutoff, nu_sum);

twopi = S(smsim.constants().TWOPI);
while true
    con.prompt(' amag: ');
    v = con.read_list(1); amag = S(v(1));
    con.prompt(' dist: ');
    v = con.read_list(1); r = S(v(1));
    run1 = smsim.setup_run(p, double(amag), double(r), 'rrup', 0.0, 'iaorins', 1, 'idva', 0);   % rrup stays 0 in gm_rv_drvr
    rmod = S(run1.rmod); f_ff = S(run1.f_ff);

    f_col = ''; write_pavd = ''; ncol = []; npavd = [];
    if strncmp(psvcalc, 'Y', 1)
        f_suggest = suggested_name(f_params, indexp, amag, rmod, 'rs', true);
        con.prompt([' Enter name of column file to contain response spectra ("Enter" = ' f_suggest '):']);
        f_col = con.read_line();
        if txt('is_blank4', f_col), f_col = f_suggest; else, f_col = smsim.trim_text(f_col); end
        ncol = openw(f_col);
        fprintf(ncol, '%s\n', [' Parameter file: ' f_params]);
        dot = find(f_col == '.', 1); if isempty(dot), dot = 0; end
        stem = f_col(1:max(min(8, dot - 1), 0));
        colsd = pad([' sd:' stem '________'], 12);
        colpsv = pad(['psv:' stem '________'], 12);
        colpsa = pad(['psa:' stem '________'], 12);
        shape = pad(['psa/pga:' stem '________'], 16);
        fprintf(ncol, '%s\n', smsim.ffmt(FMT_COL_HEAD, 'damp', 'per', 'freq', 'M', 'R', 'F_FF', 'Rmod', 'numsource', 'stress', ...
            colsd, colpsv, colpsa, shape, 'domfrqpsv', 'dursource', 'durpath', 'durex', 'trms'));
        if ~strncmp(indvidper, 'Y', 1)
            con.prompt(' Write pga, pgv, pgd to a column file? (y/n): ');
            write_pavd = upper(smsim.trim_text(con.read_line()));
            if strncmp(write_pavd, 'Y', 1)
                f_suggest = suggested_name(f_params, indexp, amag, rmod, 'pavd', false);
                con.prompt([' Enter name of column file for to contain pga, pgv, pgd ("Enter" = ' f_suggest '):']);
                f_pavd = con.read_line();
                if txt('is_blank4', f_pavd), f_pavd = f_suggest; else, f_pavd = smsim.trim_text(f_pavd); end
                npavd = openw(f_pavd);
                tl = S(per(1)); th = S(per(nper));
                tdiv = smsim.powf(th / tl, S(0.25));
                t_pga = [tl, tl * tdiv];
                t_pgv = [smsim.sqrtf(th * tl / tdiv), smsim.sqrtf(th * tl * tdiv)];
                t_pgd = [th / tdiv, th];
                fprintf('%s\n', [' tl, th, tdiv, t_pgd(1,2)=' smsim.ld_line(tl, th, tdiv, t_pgd(1), t_pgd(2))]);
                fprintf(npavd, '%s\n', smsim.ffmt(FMT_PAVD_HEAD, 't_pgd', 'pgd', 'w*pgd', 'w2*pgd', 't_pgv', 'pgv/w', 'pgv', ...
                    'w*pgv', 't_pga', 'pga/w2', 'pga/w', 'pga'));
            end
        end
    end

    t_start = tic;
    names = {'pgd', 'pgv', 'pga'};
    results = struct();
    for k = 1:3
        what = {'displacement', 'velocity', 'acceleration'};
        fprintf('%s\n', ['  Computing peak ' what{k}]);
        [results.(names{k}), runx] = smsim.rv_gm_fast(smsim.setup_run(p, double(amag), double(r), 'rrup', 0.0, 'iaorins', 1, ...
            'idva', k - 1), fup, 0.0, common);
        p = runx.params;
    end
    arias = results.pga.arias_rv;
    pgasim = results.pga.gmsim; pgvsim = results.pgv.gmsim; pgdsim = results.pgd.gmsim;
    % COMMON values after the last gm_rv call (PGA): the source scaling is that of the last setup_run
    run_last = smsim.setup_run(p, double(amag), double(r), 'rrup', 0.0, 'iaorins', 1, 'idva', 2);
    sc = run_last.scale;
    rr = results.pga;

    wsum('');
    wsum(' *********** NEW R AND M ********** ');
    wsum(smsim.ffmt('(a, 1p, 5(1x,e10.3))', ' r, f_ff, rmod, amag, kappa = ', r, f_ff, rmod, amag, kappa_real(amag, p)));
    if strncmp(psvcalc, 'Y', 1)
        wsum(smsim.ffmt('(2x,2a)', 'File with response spectra: ', pad(f_col, 30)));
    else
        wsum(smsim.ffmt('(2x,a)', 'No response spectra computed'));
    end
    wsum(smsim.ffmt('(2x,a,1x,1pe10.3)', ' const= ', run_last.gs.const));
    if p.numsource == 1 || p.numsource == 2
        wsum(smsim.ffmt(FMT_NUMS12, ' amag, stress, fa, fb, dursource, durpath, durex= ', amag, sc.stress, sc.fa, sc.fb, ...
            rr.dursource_calc, rr.durpath_calc, rr.durex));
    else
        wsum(smsim.ffmt(FMT_NUMS_OTHER, ' amag, fa, fb, dursource, durpath, durex= ', amag, sc.fa, sc.fb, ...
            rr.dursource_calc, rr.durpath_calc, rr.durex));
    end
    wsum(smsim.ffmt('(2x,a,1p,2(1x,e10.3))', ' am0, am0b_m0fa= ', sc.am0, sc.am0b_m0));
    tags = {'pga(cm/s2)', 'pga', pgasim, 30; 'pgv(cm/s)', 'pgv', pgvsim, 31; 'pgd(cm)', 'pgd', pgdsim, 33};
    for k = 1:3
        q = results.(tags{k, 2});
        wsum(smsim.ffmt(sprintf(FMT_PG_HEAD, tags{k, 4}), tags{k, 1}, 'domfreq', 'eps', 'nx', 'nz', 'pk_rms', 'amom0', ...
            'amom1', 'amom2', 'amom4'));
        wsum(smsim.ffmt(FMT_PG_ROW, tags{k, 3}, q.freq20, q.eps_rv, q.ane, q.anz, q.pk_rms_dk80_eq2, q.amom0, q.amom1, ...
            q.amom2, q.amom4));
    end
    wsum(smsim.ffmt('(t19,a)', 'Arias intensity (cm/s)'));
    wsum(smsim.ffmt('(1p, t32, e9.2)', arias));

    if strncmp(psvcalc, 'Y', 1)
        wsum(smsim.ffmt('(2x,a,f6.3)', ' Fractional oscillator damping = ', damp));
        ph_ = PER_HEAD;
        wsum(smsim.ffmt(FMT_PER_HEAD, ph_{:}));
        runosc = smsim.setup_run(p, double(amag), double(r), 'rrup', 0.0, 'iaorins', 2, 'idva', 0, 'damp', double(damp));
        if any(p.numsource == [1 2 11]), stress_out = sc.stress; else, stress_out = 0.0; end
        b = osc_batch(runosc, fup, per(1:nper));   % [] unless all periods can be computed at once
        if ~isempty(b)
            fprintf('%s', sprintf('+ Computing response spectra number %3d out of %3d periods.\n', [1:nper; repmat(nper, 1, nper)]));
            [rows_sum, rows_col, isD] = osc_rows(b, S(per(1:nper)), damp, amag, r, f_ff, rmod, p.numsource, stress_out, pgasim);
            wsum(smsim.ffmt_rows(FMT_PER_ROW, rows_sum, isD));
            fprintf(ncol, '%s\n', smsim.ffmt_rows(FMT_COL_ROW, rows_col));
            common.last = last_result(b);
            smsim.fast.RvLoop.blocks_committed(1);
            nloop = 0;
        else
            nloop = nper;
        end
        for i = 1:nloop
            fprintf('%s\n', sprintf('+ Computing response spectra number %3d out of %3d periods.', i, nper));
            perosc = S(per(i));
            [q, runosc] = smsim.rv_gm_fast(runosc, fup, double(perosc), common);
            p = runosc.params;
            psv = S(q.gmsim);
            w = double(twopi / perosc);   % real*8 w, assigned a REAL quotient
            pk_cl = double(S(q.pk_cl_eq68)); pk_dk = double(S(q.pk_dk_2));
            d4cl = double(S(q.pk_cl_eq68_dur4n_trms)); d4dk = double(S(q.pk_dk_2_dur4n_trms));
            D = @smsim.D;
            durex = S(q.durex); trms = S(q.trms);
            wsum(smsim.ffmt(FMT_PER_ROW, ...
                perosc, S(1.0) / perosc, ...
                D(double(psv) / w), psv, D(w * double(psv)), ...
                q.freq20, ...
                q.eps_rv, q.ane, q.anz, q.pk_rms_dk80_eq2, q.zup_used, ...
                q.deltay, q.deltay_prime, ...
                q.anz_prime, ...
                q.ane, q.ane_dur4n_trms, ...
                q.anz, q.anz_prime, q.anz_dur4n_trms, ...
                q.pk_rms_cl_eq68, q.pk_rms_cl_eq68_dur4n_trms, ...
                q.pk_rms_dk_2, q.pk_rms_dk_2_dur4n_trms, ...
                D(pk_cl / w), D(d4cl / w), ...
                D(pk_dk / w), D(d4dk / w), ...
                pk_cl, q.pk_cl_eq68_dur4n_trms, ...
                pk_dk, q.pk_dk_2_dur4n_trms, ...
                D(pk_cl * w), D(d4cl * w), ...
                D(pk_dk * w), D(d4dk * w), ...
                q.amom0, q.amom1, q.amom2, q.amom4, ...
                q.avib, ...
                q.dursource_calc, q.durpath_calc, q.durex, q.trms, ...
                perosc / durex, ...
                smsim.sqrtf(durex / trms), smsim.sqrtf(trms / durex)));
            wcol = S(twopi / perosc);
            fprintf(ncol, '%s\n', smsim.ffmt(FMT_COL_ROW, ...
                damp, perosc, S(1.0) / perosc, ...
                amag, r, f_ff, rmod, ...
                int32(p.numsource), stress_out, ...
                psv / wcol, psv, wcol * psv, ...
                wcol * psv / S(pgasim), ...
                q.freq20, ...
                q.dursource_calc, q.durpath_calc, q.durex, q.trms));
        end
        files.close(ncol);
        if strncmp(write_pavd, 'Y', 1)
            for i = 1:2
                wp = @(t) S(twopi / t);
                fprintf(npavd, '%s\n', smsim.ffmt('(3(1x,f7.3,3(1x,es10.3)))', ...
                    t_pgd(i), S(pgdsim), S(pgdsim) * wp(t_pgd(i)), S(pgdsim) * (wp(t_pgd(i)) * wp(t_pgd(i))), ...
                    t_pgv(i), S(pgvsim) / wp(t_pgv(i)), S(pgvsim), S(pgvsim) * wp(t_pgv(i)), ...
                    t_pga(i), S(pgasim) / (wp(t_pga(i)) * wp(t_pga(i))), S(pgasim) / wp(t_pga(i)), S(pgasim)));
            end
            files.close(npavd);
        end
    end

    wsum('');
    wsum(smsim.ffmt('(a,1x,1pe10.3)', ' Elapsed time (sec): ', toc(t_start)));
    con.prompt(' Compute results for another r and M? (y/n;"Enter"=quit): ');
    if con.pos <= numel(con.lines), buf = con.read_line(); else, buf = ''; end
    if txt('is_blank4', buf) || (~isempty(buf) && any(buf(1) == 'nN')), break, end
end
end

function b = osc_batch(runosc, fup, per)
%OSC_BATCH  The moments and motion of all oscillators at once (smsim.rv_moments_osc, smsim.rv_motion_osc), or [] when the
%   scalar loop must run: a period that is not positive, damping below 0.05, a gsprd option that changes the parameters between
%   calls, or any period for which the batch code declines (messages, out-of-range tables, values that are not finite).
b = [];
if ~isempty(getenv('SMSIM_NO_BLOCK')), return, end   % for tests: every period through the scalar loop
per = double(per(:));
if isempty(per) || ~all(per > 0 & isfinite(per)), return, end
if ~isequal(smsim.gsprd_freq_side_effects(runosc).params, runosc.params), return, end
m = smsim.rv_moments_osc(runosc, fup, 1 ./ per);
if any(isnan(m(:))), return, end
r = smsim.rv_motion_osc(runosc, per, m);
if r.ok, b = r; end
end

function [rs, rc, isD] = osc_rows(b, perosc, damp, amag, r, f_ff, rmod, numsource, stress_out, pgasim)
%OSC_ROWS  The items of the summary-file row and of the column-file row of every period, one column per period, in the REAL and
%   DOUBLE PRECISION arithmetic of the scalar loop of gm_rv_drvr. isD marks the DOUBLE PRECISION items of the summary row.
S = @single;
n = numel(perosc);
twopi = S(smsim.constants().TWOPI);
perosc = perosc(:);
psv = S(b.gmsim);
w = double(twopi ./ perosc);
pk_cl = double(S(b.pk_cl_eq68)); pk_dk = double(S(b.pk_dk_2));
d4cl = double(S(b.pk_cl_eq68_dur4n_trms)); d4dk = double(S(b.pk_dk_2_dur4n_trms));
durex = S(b.durex); trms = S(b.trms);
dpsv = double(psv);
rs = [double(perosc), double(S(1.0) ./ perosc), ...
    dpsv ./ w, dpsv, w .* dpsv, ...
    b.freq20, b.eps_rv, b.ane, b.anz, b.pk_rms_dk80_eq2, b.zup_used, b.deltay, b.deltay_prime, b.anz_prime, ...
    b.ane, b.ane_dur4n_trms, b.anz, b.anz_prime, b.anz_dur4n_trms, b.pk_rms_cl_eq68, b.pk_rms_cl_eq68_dur4n_trms, ...
    b.pk_rms_dk_2, b.pk_rms_dk_2_dur4n_trms, pk_cl ./ w, d4cl ./ w, pk_dk ./ w, d4dk ./ w, ...
    pk_cl, b.pk_cl_eq68_dur4n_trms, pk_dk, b.pk_dk_2_dur4n_trms, pk_cl .* w, d4cl .* w, pk_dk .* w, d4dk .* w, ...
    b.amom0, b.amom1, b.amom2, b.amom4, b.avib, b.dursource_calc, b.durpath_calc, b.durex, b.trms, ...
    double(perosc ./ durex), double(smsim.sqrtf(durex ./ trms)), double(smsim.sqrtf(trms ./ durex))].';
isD = false(size(rs, 1), 1);
isD([3 5 24:27 32:35]) = true;
wcol = S(twopi ./ perosc);
rc = [repmat(double(damp), n, 1), double(perosc), double(S(1.0) ./ perosc), ...
    repmat([double(amag) double(r) double(f_ff) double(rmod) double(numsource) double(stress_out)], n, 1), ...
    double(psv ./ wcol), double(psv), double(wcol .* psv), double(wcol .* psv ./ S(pgasim)), ...
    b.freq20, b.dursource_calc, b.durpath_calc, b.durex, b.trms].';
end

function res = last_result(b)
%LAST_RESULT  The result struct of the last period, what smsim.RvCommon keeps from the last call.
res = rmfield(b, 'ok');
f = fieldnames(res);
for k = 1:numel(f), res.(f{k}) = res.(f{k})(end); end
end

function k = kappa_real(amag, p)
%KAPPA_REAL  kappa_f in REAL arithmetic: akappa + dkappadmag*(amag - amagkref).
F = @single;
k = F(p.akappa) + F(p.dkappadmag) * (F(amag) - F(p.amagkref));
end

function s = pad(t, n)
%PAD  t blank-padded or cut to n characters (a character*n variable).
t = t(1:min(n, numel(t)));
s = [t repmat(' ', 1, n - numel(t))];
end

function name = suggested_name(f_params, indexp, amag, rmod, tag, with_1000_branch)
%SUGGESTED_NAME  Column-file name suggestion of gm_rv_drvr ('xxxx' and 'r00000' filled by formats).
s = [f_params(1:indexp - 1) sprintf('.mxxxxr00000_%s.rv.col', tag)];
s = put(s, indexp + 2, indexp + 5, smsim.f_(4, 2, amag));
if rmod < 10.0
    s = put(s, indexp + 9, indexp + 11, smsim.f_(3, 1, rmod));
elseif rmod < 100.0
    s = put(s, indexp + 8, indexp + 11, smsim.f_(4, 1, rmod));
elseif rmod < 1000.0 && with_1000_branch
    s = put(s, indexp + 7, indexp + 11, smsim.f_(5, 1, rmod));
elseif rmod < 10000.0
    s = put(s, indexp + 8, indexp + 11, smsim.i_(4, smsim.ifix(rmod)));
else
    s = put(s, indexp + 7, indexp + 11, smsim.i_(5, smsim.ifix(rmod)));
end
name = smsim.trim_text(s);
end

function s = put(s, a, b, t)
% s(a:b) = t, 1-based inclusive
s(a:b) = t;
end

function f = FMT_COL_HEAD
f = ['( 2x,a, 6x,a, 5x,a, 6x,a, 7x,a, 4x,a, 4x,a, 1x,a, 2x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a,' ...
    ' 2x,a, 4x,a, 6x,a, 7x,a )'];
end
function f = FMT_PAVD_HEAD
f = '(t4,a, t17,a, t26,a, t36,a, t45,a, t56,a, t69,a, t78,a, t86,a, t96,a, t108,a, t121,a)';
end
function f = FMT_NUMS12
f = '(2x,a, f6.3, 1p, 1x,e9.2, 2(1x,e10.3), 3(1x,e9.2))';
end
function f = FMT_NUMS_OTHER
f = '(2x,a, f6.3, 1p, 2(1x,e10.3), 3(1x,e9.2))';
end
function f = FMT_PG_HEAD
f = '( %dx,a, 2x,a, 4x,a, 6x,a, 6x,a, 1x,a, 8x,a, 8x,a, 8x,a, 8x,a )';
end
function f = FMT_PG_ROW
f = '( 30x,es10.2, 2x,f7.2, 1x,f6.4, 1x,f7.2, 1x,f7.2, 1x,f6.2, 4(1x,es12.5) )';
end
function f = FMT_PER_HEAD
f = ['( 2x,a, 4x,a, 5x,a, 2x,a, 1x,a, 1x,a, 4x,a, 5x,a, 5x,a, 1x,a, 1x,a, 5x,a, 1x,a, 1x,a, 1x,a, 1x,a,' ...
    ' 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 1x,a, 2x,a, 1x,a, 1x,a, 1x,a, 4x,a, 1x,a, 1x,a, 1x,a,' ...
    ' 2x,a, 1x,a, 8x,a, 8x,a, 8x,a, 8x,a, 7x,a, 2x,a, 4x,a, 6x,a, 7x,a, 4x,a, 1x,a, 1x,a )'];
end
function f = FMT_PER_ROW
f = ['( t2,f7.3, 1x,f7.3, 1x,es10.3, 1x,es10.3, 1x,es10.3, 1x,f7.2, 1x,f6.4, 1x,f6.1, 1x,f6.1, 1x,f6.2,' ...
    ' 2x,f5.2, 1x,es10.3, 3x,es10.3, 4x,f6.1, 2x,f6.1, 9x,f6.1, 2x,f6.1, 4x,f6.1, 9x,f6.1, 9x,f6.2, 20x,f6.2,' ...
    ' 6x,f6.2, 15x,f6.2, 3x,es10.3, 14x,es10.3, 1x,es10.3, 9x,es10.3, 1x,es10.3, 12x,es10.3, 1x,es10.3, 7x,es10.3,' ...
    ' 3x,es10.3, 14x,es10.3, 1x,es10.3, 9x,es10.3, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es12.5, 1x,es10.3,' ...
    ' 4(1x,es10.3), 1x,es12.5, 7x,es10.3, 7x,es10.3 )'];
end
function f = FMT_COL_ROW
f = ['( 1x,f5.3, 1x,f8.4, 1x,f8.3, 1x,f6.3, 1x,f7.2, 1x,f7.2, 1x,f7.2, 8x,i2, 1x,f7.2, 3x,es10.3, 3x,es10.3,' ...
    ' 3x,es10.3, 7x,es10.3, 1x,f9.4, 4(1x,es10.3) )'];
end
function h = PER_HEAD
h = {'per(s)', 'freq', 'sd(cm)', 'psv(cm/s)', 'psa(cm/s2)', 'domfreq', 'eps', 'nx', 'nz', 'pk_rms', 'zupusd', ...
    'deltay', 'deltay_prime', 'anz_prime', 'ane_psv', 'ane_dur4n_trms', 'anz_psv', 'anz_prime', ...
    'anz_dur4n_trms', 'pk_rms_cl_eq68', 'pk_rms_cl_eq68_dur4n_trms', 'pk_rms_dk_2', 'pk_rms_dk_dur4n_trms', ...
    'pk_cl_eq68/w', 'pk_cl_eq68_dur4n_trms/w', 'pk_dk_2/w', 'pk_dk_dur4n_trms/w', 'pk_cl_eq68', ...
    'pk_cl_eq68_dur4n_trms', 'pk_dk_2', 'pk_dk_dur4n_trms', 'pk_cl_eq68*w', 'pk_cl_eq68_dur4n_trms*w', ...
    'pk_dk_2*w', 'pk_dk_dur4n_trms*w', 'amom0', 'amom1', 'amom2', 'amom4', 'avib', 'dursource', ...
    'durpath', 'durex', 'trms', 'per/durex', 'sqrt(durex/trms)', 'sqrt(trms/durex)'};
end
