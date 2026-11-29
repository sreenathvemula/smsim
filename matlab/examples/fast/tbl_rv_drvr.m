function tbl_rv_drvr(lines, workdir, echo)
%TBL_RV_DRVR  MATLAB equivalent of tbl_rv_drvr.for: tables of random-vibration PGA, PGV or response spectra against
%   FAST VERSION of examples/tbl_rv_drvr.m: the random-vibration moments and peak factors come from smsim.rv_gm_fast (vectorised double precision), the text output is the exact code.
%   Same inputs and output files. Put matlab/examples/fast on the path before matlab/examples (or cd into it) to use it.
%   distance and magnitude, with the BJF site-amplification ratio applied.
%   tbl_rv_drvr(lines, workdir, echo) reads the answers the Fortran program reads from standard input (lines is a cellstr,
%   or the name of a text file that holds them). The Fortran program asks only for the name of the control file ("Enter" =
%   tbl_rv_drvr.ctl, re-asked until the file exists). workdir is the folder of the input and output files (default '.'),
%   echo true prints the prompts (default false).
%   Control file (comment lines start with ! or |; each value line follows its comment lines, read as in skipcmnt: the
%   first line of a group is always a comment line):
%     date of the control-file version (must be 08/24/10, otherwise the program stops)
%     summary file name
%     message
%     params file name
%     tag for the table file names (up to 60 characters)
%     V1 V2                       (BJF velocities; the ratio PSV(V2)/PSV(V1) multiplies PGA and PSV, not PGV)
%     amaglow damag nmag
%     rrlow rrhigh ndist          (log-spaced Rxh)
%     i_units                     (0 = cgs, 1 = g, for PGA and PSA)
%     i_type_rs                   (0 = Sd, 1 = PSV, 2 = PSA)
%     damp nper
%     nper lines of  per h        (per < 0: PGV; per = 0: PGA; per > 0: response spectrum; h in km, r = sqrt(Rxh^2 + h^2))
%   Output as in Fortran: the summary file (banner, the control-file comments and values, the write_params echo, fup, one
%   block per period) and one table per period, <tag><per as _pgv, _pga or 0p10>.tbl, with columns Rxh logRxh h R logR
%   f_ff rmod and, for each magnitude, the amplitude and its log10. File names are relative to workdir. A wrong control
%   file date stops with the Fortran message (smsim:FortranStop:Value).
%   Reproduced Fortran behaviour. rmod = rmod_calc(r, amag, ...) is called once per distance BEFORE the loop over
%   magnitudes, so it uses the amag left by the previous call (the last magnitude of the previous distance, or 0 for the
%   first call), and gm_rv uses that rmod for every magnitude of the distance, while the f_ff and rmod columns print the
%   same stale values. With a magnitude-independent finite-fault factor this has no effect. An illegal i_type_rs prints a
%   message but the run continues with the previous unit factor (0 at the start).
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

while true
    con.prompt(' Enter name of control file (cr = tbl_rv_drvr.ctl; ctl-brk to quit): ');
    f_ctl = con.read_line();
    f_ctl = f_ctl(1:min(80, numel(f_ctl)));
    if smsim.td_driver_text('is_blank4', f_ctl), f_ctl = 'tbl_rv_drvr.ctl'; end
    f_ctl = smsim.trim_text(f_ctl);
    if isfile(fullfile(workdir, f_ctl)), break, end
    con.prompt([' ******* CONTROL FILE ' f_ctl ' DOES NOT EXIST, ENTER A VALID FILE NAME ******* ']);
end
txt = regexp(fileread(fullfile(workdir, f_ctl)), '\r?\n', 'split');
if ~isempty(txt) && isempty(txt{end}), txt(end) = []; end
ctl = smsim.Console(txt, false);

ctl.skipcmnt();
date_ctl_in = smsim.trim_text(ctl.read_a(30));
if ~strcmp('08/24/10', date_ctl_in)
    smsim.fstop(' The control file has the wrong date; STOP!');
end

cm = ctl.skipcmnt();
f_sum = smsim.trim_text(ctl.read_a(80));
nu_sum = openw(f_sum);
wsum = @(t) fprintf(nu_sum, '%s\n', t);
smsim.banner(nu_sum);
for k = 1:numel(cm), wsum(cm{k}); end
wsum(f_sum);

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end
message = smsim.trim_text(ctl.read_a(80));
wsum([' ' message]);

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end
f_param = smsim.trim_text(ctl.read_a(80));
wsum(f_param);

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end
tag4fname = smsim.trim_text(ctl.read_a(60));
wsum(tag4fname);

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end
v = S(ctl.read_list(2)); v1 = v(1); v2 = v(2);
wsum(['  ' smsim.f_(7, 2, v1) ' ' smsim.f_(7, 2, v2)]);

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end
v = ctl.read_list(3); amaglow = S(v(1)); damag = S(v(2)); nmag = floor(v(3));
wsum(['  ' smsim.f_(4, 2, amaglow) ' ' smsim.f_(4, 2, damag) ' ' smsim.i_(2, nmag)]);
amag4print = S((0:nmag - 1)) * damag + amaglow;   % float(imag-1)*damag + amaglow
amaghigh = amag4print(nmag);

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end
v = ctl.read_list(3); rrlow = S(v(1)); rrhigh = S(v(2)); ndist = floor(v(3));
wsum(['  ' smsim.f_(6, 2, rrlow) ' ' smsim.f_(7, 2, rrhigh) ' ' smsim.i_(3, ndist)]);
dlogr = (S(1.0) / S(ndist - 1)) * smsim.log10f(rrhigh / rrlow);

wsum(' *** Results computed using tbl_rv_drvr ***');
[date, time_begin] = smsim.date_and_time();
dl = smsim.td_driver_text('date_lines', date, time_begin);
wsum('');
wsum(dl{1}); wsum(dl{2});
wsum('');
t_begin = tic;
wsum([' file with parameters: ' f_param(1:min(20, numel(f_param)))]);

p = smsim.read_params(fullfile(workdir, f_param), false);
smsim.write_params(nu_sum, p, false);
fup = smsim.get_fup(p.fm, p.akappa, p.amp_cutoff);
wsum([' fup calculated in driver = ' smsim.es_(10, 3, fup)]);

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end
i_units = ctl.read_ints(1);
wsum(smsim.ld_int(i_units));

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end
i_type_rs = ctl.read_ints(1);
wsum(smsim.ld_int(i_type_rs));

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end
v = ctl.read_list(2); damp = S(v(1)); nper = floor(v(2));
wsum(['  ' smsim.f_(5, 3, damp) ' ' smsim.i_(3, nper)]);

cm = ctl.skipcmnt(); for k = 1:numel(cm), wsum(cm{k}); end

twopi = S(smsim.constants().TWOPI);
amag = S(0.0);        % COMMON amag, zero until the first magnitude of the first distance is set
unit_fctr = S(0.0);
freq_osc = S(0.0);
smsim_out = zeros(1, max(30, nmag), 'single');
for iper = 1:nper
    v = S(ctl.read_list(2)); perosc = v(1); h = v(2);
    wsum('');
    if perosc > 0.0, freq_osc = twopi / perosc; end

    f_tbl = construct_fname(tag4fname, perosc);
    nu_tbl = openw(f_tbl);
    wtbl = @(t) fprintf(nu_tbl, '%s\n', t);

    if perosc < 0.0   % pgv
        wtbl(' log pgv(cm/s)');
        iaorins = 1; idva = 1; amp_bjf = S(1.0); unit_fctr = S(1.0);
    elseif perosc == 0.0   % pga
        if i_units == 0
            wtbl(' log pga(cm/s/s)');
            unit_fctr = S(1.0);
        else
            wtbl(' log pga(g)');
            unit_fctr = S(1.0) / S(981.0);
        end
        iaorins = 1; idva = 2;
        amp_bjf = S(smsim.bjfv1v2f(perosc, v1, v2));
    else   % response spectrum
        iaorins = 2; idva = 0;
        amp_bjf = S(smsim.bjfv1v2f(perosc, v1, v2));
        if i_type_rs == 0
            wtbl([' log Sd(cm), T, damp = ' smsim.f_(8, 4, perosc) ' ' smsim.f_(5, 2, damp)]);
            unit_fctr = S(1.0);
        elseif i_type_rs == 1
            wtbl([' log psv(cm/s), T, damp = ' smsim.f_(8, 4, perosc) ' ' smsim.f_(5, 2, damp)]);
            unit_fctr = S(1.0);
        elseif i_type_rs == 2
            if i_units == 0
                wtbl([' log psa(cm/s/s), T, damp = ' smsim.f_(8, 4, perosc) ' ' smsim.f_(5, 2, damp)]);
                unit_fctr = S(1.0);
            else
                wtbl([' log psa(g), T, damp = ' smsim.f_(8, 4, perosc) ' ' smsim.f_(5, 2, damp)]);
                unit_fctr = S(1.0) / S(981.0);
            end
        else
            fprintf('%s\n', smsim.ffmt('(a,i3,a)', ' QUITTING!!! Illegal value of i_type_rs (=', int32(i_type_rs), ')'));
        end
    end

    wsum([' Writing results into table ' f_tbl]);
    wsum([' Perosc, h, V1, V2, AmpBJF: ' smsim.f_(7, 3, perosc) ' ' smsim.f_(6, 2, h) ' ' smsim.f_(6, 1, v1) ...
        smsim.f_(6, 1, v2) ' ' smsim.es_(10, 3, amp_bjf)]);

    wtbl(dl{1}); wtbl(dl{2});
    wtbl([' file with input parameters: ' f_param(1:min(20, numel(f_param)))]);
    wtbl(' maglow, maghigh, dmag, nmag:');
    wtbl(['  ' smsim.f_(5, 2, amaglow) ' ' smsim.f_(5, 2, amaghigh) ' ' smsim.f_(5, 2, damag) ' ' smsim.i_(3, nmag)]);
    wtbl(' rlow, rhigh, dlogr, ndist:');
    wtbl(['  ' smsim.f_(6, 1, rrlow) ' ' smsim.f_(6, 1, rrhigh) ' ' smsim.f_(6, 1, dlogr) ' ' smsim.i_(3, ndist)]);
    hv = cell(1, 2 * nmag);
    for k = 1:nmag, hv{2 * k - 1} = amag4print(k); hv{2 * k} = 'logPSA'; end
    wtbl(smsim.ffmt('(5x,a, 1x,a, 4x,a, 7x,a, 2x,a, 3x,a, 4x,a, 20(7x,f4.2,1x,a))', 'Rxh', 'logRxh', 'h', 'R', 'logR', ...
        'f_ff', 'rmod', hv{:}));

    % the cells of the table in the order of the loops: distance by distance, magnitude by magnitude
    ncell = ndist * nmag;
    c_am = zeros(ncell, 1); c_r = zeros(ncell, 1); c_rmod = zeros(ncell, 1); c_ff = zeros(ncell, 1);
    rxh_d = zeros(ndist, 1, 'single'); r_d = rxh_d; rmod_d = rxh_d; ff_d = rxh_d;
    k = 0;
    for idist = 0:ndist - 1
        rxh = rrlow * smsim.powf(S(10.0), dlogr * S(idist));
        r = smsim.sqrtf(rxh * rxh + h * h);
        % rmod_calc uses the amag of the previous call (stale), see the header comment
        [rmod_s, f_ff_s] = smsim.rmod_calc(double(r), double(amag), p);
        rmod_s = S(rmod_s); f_ff_s = S(f_ff_s);
        rxh_d(idist + 1) = rxh; r_d(idist + 1) = r; rmod_d(idist + 1) = rmod_s; ff_d(idist + 1) = f_ff_s;
        for imag = 1:nmag
            amag = amag4print(imag);
            con.prompt(['+ Compute: per, r, f_ff, rmod, m = ' smsim.f_(7, 3, perosc) ' ' smsim.f_(6, 1, r) ' ' ...
                smsim.f_(4, 1, f_ff_s) ' ' smsim.f_(6, 1, rmod_s) ' ' smsim.f_(5, 2, amag)]);
            k = k + 1;
            c_am(k) = double(amag); c_r(k) = double(r); c_rmod(k) = double(rmod_s); c_ff(k) = double(f_ff_s);
        end
    end
    gm_all = cells_batch(p, c_am, c_r, c_rmod, c_ff, fup, iaorins, idva, perosc, damp);
    if isempty(gm_all)   % one call of the fast gm_rv per cell, in the order of the cells (COMMON changes go to p)
        gm_all = zeros(ncell, 1);
        for k = 1:ncell
            run = smsim.setup_run(p, c_am(k), c_r(k), 'rrup', 0.0, 'iaorins', iaorins, 'idva', idva, 'damp', double(damp));
            gs = smsim.const_am0_gsprd(p, run.scale.am0, c_am(k), c_rmod(k), 0.0);
            run.rmod = c_rmod(k); run.f_ff = c_ff(k); run.gs = gs;
            [res, runx] = smsim.rv_gm_fast(run, fup, double(perosc));
            p = runx.params;
            gm_all(k) = double(S(res.gmsim));
        end
    end
    for idist = 0:ndist - 1
        rxh = rxh_d(idist + 1); r = r_d(idist + 1); rmod_s = rmod_d(idist + 1); f_ff_s = ff_d(idist + 1);
        for imag = 1:nmag
            out = S(gm_all(idist * nmag + imag));
            if perosc > 0.0   % only for response spectra
                if i_type_rs == 0, out = out / freq_osc; end
                if i_type_rs == 2, out = out * freq_osc; end
            end
            smsim_out(imag) = out;
        end
        vals = cell(1, 2 * nmag);
        for k = 1:nmag
            val = amp_bjf * unit_fctr * smsim_out(k);
            vals{2 * k - 1} = val; vals{2 * k} = smsim.log10f(val);
        end
        wtbl(smsim.ffmt(['(1x,f7.2, 2x,f5.2, 1x,f4.1, 1x,f7.2, 1x,f5.2, 1x,f7.2, 1x,f7.2, 40(1x,es10.3,1x,f6.3))'], ...
            rxh, smsim.log10f(rxh), h, r, smsim.log10f(r), f_ff_s, rmod_s, vals{:}));
    end
    files.close(nu_tbl);
end

wsum('');
wsum(smsim.ffmt('(a,1x,1pe10.3)', ' Total elapsed time (sec): ', toc(t_begin)));
end

function gm = cells_batch(p, am, r, rmod, f_ff, fup, iaorins, idva, perosc, damp)
%CELLS_BATCH  gmsim of all cells of a table at once (smsim.rv_moments_cells, smsim.rv_motion_osc), as a column of doubles that hold
%   singles, or [] when the cells must go through smsim.rv_gm_fast one at a time: SMSIM_NO_BLOCK is set, a call would change the
%   parameters (the gsprd options 1 and 2), or the batch code declines (messages, out-of-range tables, values that are not finite).
gm = [];
if ~isempty(getenv('SMSIM_NO_BLOCK')), return, end
n = numel(am);
for k = n:-1:1
    % the run of smsim.setup_run with the distance overrides of the driver, without the rmod_calc and the constant that the
    % overrides replace
    scale = smsim.spect_scale(p, am(k), 0.0);
    gs = smsim.const_am0_gsprd(p, scale.am0, am(k), rmod(k), 0.0);
    runs(k, 1) = struct('params', p, 'amag', am(k), 'r', r(k), 'rjb', r(k), 'h4rjb2rrup', 0.0, 'rrup', 0.0, 'f_ff', f_ff(k), ...
        'rmod', rmod(k), 'scale', scale, 'gs', gs, 'iaorins', iaorins, 'idva', idva, 'fosc', 0.0, 'damp', double(damp));
end
if ~isequal(smsim.gsprd_freq_side_effects(runs(1)).params, p), return, end
if iaorins == 2
    m = smsim.rv_moments_cells(runs, fup, 1 / double(perosc), 0);
    iv = zeros(n, 1);
else
    m = smsim.rv_moments_cells(runs, fup, 0, idva);
    iv = repmat(idva, n, 1);
end
if any(isnan(m(:))), return, end
b = smsim.rv_motion_osc(runs, repmat(double(perosc), n, 1), m, iv);
if ~b.ok || any(b.gmsim < 0), return, end
gm = b.gmsim;
smsim.fast.RvLoop.blocks_committed(1);
end

function name = construct_fname(tag, period)
%CONSTRUCT_FNAME  File name of one table: tag + '_pgv', '_pga' or the period as 0p10, 5p00, 10p0, + '.tbl'.
%   Ports Construct_Fname.
if period < 0.0
    per_c = '_pgv';
elseif period == 0.0
    per_c = '_pga';
else
    if period >= 10.0, per_c = smsim.f_(4, 1, period); else, per_c = smsim.f_(4, 2, period); end
    k = find(per_c == '.', 1);
    if ~isempty(k), per_c(k) = 'p'; end
end
name = smsim.trim_text([smsim.trim_text(tag) per_c '.tbl']);
end
