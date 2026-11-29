function res = a_ts_drvr(ctl_path, outdir)
%A_TS_DRVR  MATLAB equivalent of SMSIM's a_ts_drvr: a suite of simulated acceleration time series.
%   FAST VERSION of examples/a_ts_drvr.m: the series come from smsim.fast.AccSource (batched fft, double), converted to single for the files.
%   Same inputs and output files. Put matlab/examples/fast on the path before matlab/examples (or cd into it) to use it.
%   res = a_ts_drvr(ctl_path, outdir) with the control file ctl_path (default 'a_ts_drvr.ctl') and the output folder
%   outdir (default: the current folder). The control file has the format of a_ts_drvr.ctl (see run_ena/a_ts_drvr.ctl):
%   comment lines starting with ! or |, then in order a one-line message, the summary file name, the params file name,
%   the stem of the smc file names, "M R", and "nsims_total nsims_start nsims2save". Each saved series goes to
%   <stem><isim as 5 digits>.smc. The summary file lists the sample counts, the sorted peak accelerations and their
%   arithmetic and geometric means, and has the lines of the Fortran one (banner, echo of the params file by
%   write_params, the tables) apart from the date, time and elapsed-time values.
%   Differences from the Fortran program: no screen banner or prompt (the control file name is an argument), and a
%   seed of -999 uses the clock through smsim.iseed_from_seed (the Fortran count cannot be reproduced).
%   res has pga (the peak acceleration of each simulation, in order), nstart, nstop, npw2, te, smc_files (cellstr)
%   and sum_file.
if nargin < 1 || isempty(ctl_path), ctl_path = 'a_ts_drvr.ctl'; end
if nargin < 2 || isempty(outdir), outdir = pwd; end
[ymd, time_start] = smsim.date_and_time();
date = [ymd(1:4) '/' ymd(5:6) '/' ymd(7:8)];
tstart = [time_start(1:2) ':' time_start(3:4) ':' time_start(5:10)];
% The control file is read record by record, as Fortran does, so that an error in a late line leaves the summary
% file as far as it had been written.
rd = smsim.Records.from_file(ctl_path);
[~, ctl_name, ctl_ext] = fileparts(ctl_path);
ctl_name = [ctl_name ctl_ext];
rd.skipcmnt();
message = rd.read_a(80);
rd.skipcmnt();
f_sum = fullfile(outdir, strtrim(rd.read_a(200)));
sumf = fopen(f_sum, 'wt');
w = @(text) fprintf(sumf, '%s\n', text);
w(' Summary file for program a_ts_drvr');
w(['   Using control file: ' pad_to(ctl_name, 200)]);
w(' *** Results computed using A_TS_DRVR ***');
smsim.banner(sumf);
w(pad_to(message, 80));
w('');
w([' Date: ' date]);
w([' Time Start: ' tstart]);
w('');
rd.skipcmnt();
name_params = strtrim(rd.read_a(200));
f_params = name_params;
if ~isfile(f_params)   % as Fortran: relative to the working folder, then to the control file
    f_params = fullfile(fileparts(ctl_path), name_params);
end
if ~isfile(f_params)
    fclose(sumf);
    smsim.fstop([' ******* Parameter file ' name_params ' does not exist; QUITTING!!! ******* ']);
end
w([' file with parameters: ' name_params]);
p = smsim.read_params(f_params, true);
smsim.write_params(sumf, p, true);
rd.skipcmnt();
stem = strtrim(rd.read_a(200));
w([' Stem = ' stem]);
rd.skipcmnt();
v = rd.read_list('rr');
amag = single(v{1}); r = single(v{2});
w(' amag    r =');
w(['  ' smsim.f_(4, 2, amag) ' ' smsim.f_(7, 2, r)]);
run_ = smsim.setup_run(p, double(amag), double(r), 'rrup', 0);   % a_ts_drvr never sets rrup (0 in COMMON)
rd.skipcmnt();
v = rd.read_list('iii');
nsims_total = v{1}; nsims_start = v{2}; nsims2save = v{3};
w(' nsims_total, nsims_start, nsims2save = ');
w(smsim.ld_line(int32(nsims_total), int32(nsims_start), int32(nsims2save)));
grid = smsim.get_npts_for_td_calcs(p, run_);
w([' nstart, nstop = ' ' ' smsim.i_(6, grid.nstart) ' ' smsim.i_(6, grid.nstop)]);
w([' npw2, te = ' ' ' smsim.i_(6, grid.npw2) ' ' ' ' smsim.f_(8, 2, single(grid.te))]);
src = smsim.fast.AccSource(p, run_, grid, smsim.fast.new_stream(p), nsims_total);
dt = single(p.dt);
pga = zeros(max(nsims_total, 0), 1, 'single');   % Fortran: pga(3000), the loops below do not run for nsims_total <= 0
smc_files = {};
jsim = 0;
for isim = 1:nsims_total
    [acc, run_] = src.next();
    [amin, amax] = smsim.mnmax(acc, 1, grid.npw2);
    pga(isim) = smsim.fmax(abs(amin), abs(amax));
    if isim >= nsims_start && jsim < nsims2save
        jsim = jsim + 1;
        f_smc = fullfile(outdir, sprintf('%s%05d.smc', stem, isim));
        [ch, ih, rh] = smsim.default_heads();
        ih(17) = grid.npw2;
        rh(2) = single(1.0 / double(dt));   % real_head(2) = 1.0d0 / dble(dt)
        w([' jsim, real_head(2), dble(real_head(2)), 1.0d0/dble(dt),        dt = ' ' ' smsim.i_(6, jsim) ...
            ' ' smsim.es_d(15, 6, double(rh(2))) ' ' smsim.es_d(15, 6, double(rh(2))) ' ' ...
            smsim.es_d(15, 6, 1.0 / double(dt)) ' ' smsim.es_(15, 6, dt)]);
        es = @(x, wd, d) smsim.td_fortran_es(double(x), wd, d, 2);
        comments = {
            '|'
            '| File made using program a_ts_drvr'
            ['|   on ' date ' at time ' tstart]
            ['|   simulation  ' smsim.i_(6, jsim) ' of  ' smsim.i_(6, p.nsims)]
            ['|   starting at simulation  ' smsim.i_(6, nsims_start)]
            ['|    using control file ' ctl_name]
            ['|    and params file ' name_params]
            ['|   for M = ' ' ' smsim.f_(4, 2, amag) ' and R, Rmod = ' ' ' smsim.f_(7, 2, r) ' ' smsim.f_(7, 2, single(run_.rmod))]
            ['|   fa, fb =  ' es(run_.scale.fa, 11, 4) ' ' es(run_.scale.fb, 11, 4)]
            ['|   and dursource, durpath =  ' es(grid.dursource, 11, 4) ' ' es(grid.durpath, 11, 4)]
            ['|   and dursource + durpath =  ' es(grid.dursource + grid.durpath, 11, 4)]
            '|'};
        ih(16) = numel(comments);
        if p.fcut == 0, itype = 1; else, itype = 2; end
        smsim.fast.smc_write(f_smc, acc, ch, itype, ih, rh, comments, 'standard');
        smc_files{end + 1} = f_smc; %#ok<AGROW>
    end
end
[pga_sorted, index] = smsim.sort2(pga, single((1:max(nsims_total, 0)).'));
arith = smsim.avg_std(pga, 1, nsims_total);
geom = smsim.avg_std(pga, 2, nsims_total);
w('');
w([' index' smsim.sp(7) 'pga']);
for k = 1:numel(index)
    w([' ' smsim.i_(5, round(index(k))) ' ' smsim.es_(10, 3, pga_sorted(k))]);
end
w('');
w([' arithmetic mean = ' ' ' smsim.es_(10, 3, arith)]);
w([' geometric mean = ' ' ' smsim.es_(10, 3, geom)]);
w('');
w('');
[~, time_stop] = smsim.date_and_time();
w([' Time Stop: ' time_stop(1:2) ':' time_stop(3:4) ':' time_stop(5:10)]);
w([' Elapsed time (sec): ' ' ' smsim.es_(10, 3, smsim.time_diff(time_start, time_stop))]);
fclose(sumf);
res = struct('pga', pga, 'nstart', grid.nstart, 'nstop', grid.nstop, 'npw2', grid.npw2, 'te', grid.te, ...
    'smc_files', {smc_files}, 'sum_file', f_sum);
end

function s = pad_to(s, n)
s = char(s);
if numel(s) > n, s = s(1:n); else, s = [s repmat(' ', 1, n - numel(s))]; end
end
