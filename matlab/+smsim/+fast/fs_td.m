function [res, run] = fs_td(p, run, grid, per, damp, psvcalc, nacc_save, nsims, f_params, con, workdir)
%FS_TD  Fourier spectra and ground-motion measures from time-domain simulations, batched and in double. Fast smsim.fs_td.
%   [res, run] = smsim.fast.fs_td(p, run, grid, per, damp, psvcalc, nacc_save, nsims, f_params, con, workdir) has the
%   arguments, the prompt, the column file and the result fields of smsim.fs_td (see there). The random numbers start from the
%   seed of the params file in every call. The spectrum of one series is dt |fft(acc)| at the bins 0 ... npw2/2 - 1 (smsim.fs_td
%   forms it with fork, which carries the factor 1/sqrt(npw2)). The means over the simulations are E(fas), sqrt(E(fas^2)) and
%   10^E(log10 fas). A zero amplitude above the first bin stops the program with the Fortran messages. The standard
%   deviations are the sample standard deviations over the simulations. Port of smsim.fast.programs.fs_td_compat (Python).
if nargin < 8 || isempty(nsims), nsims = p.nsims; end
if nargin < 11, workdir = '.'; end
if nargin < 10, con = []; end
if nargin < 6, psvcalc = true; end
N = grid.npw2;
dt32 = single(run.params.dt);
dt = double(dt32);
per32 = single(per(:));
nper = numel(per32);
nnyq = N / 2 + 1;
nfreqdb = nnyq - 1;
sim = smsim.fast.TdSim(p, run, grid, smsim.fast.new_stream(run.params));
s_avg = zeros(nfreqdb, 1); s_sq = s_avg; s_log = s_avg;
pga = zeros(nsims, 1); pgv = pga; pgd = pga; asq4 = pga;
psv4 = zeros(nsims, nper);
acc_save = []; vel_save = []; dis_save = [];
cabs = [];
i0 = 0;
for nb = sim.batch_plan(nsims)
    acc = sim.batch(nb);
    sl = i0 + 1:i0 + nb;
    F = fft(acc, N, 1);
    fas = dt * abs(F(1:nfreqdb, :));
    s_avg = s_avg + sum(fas, 2);
    s_sq = s_sq + sum(fas .^ 2, 2);
    bad = find(any(fas(2:nfreqdb, :) <= 0, 2), 1);
    if ~isempty(bad)
        ifas = bad + 1;
        col = find(fas(ifas, :) <= 0, 1);
        fprintf('%s\n', [smsim.ld_str(' ERROR IN FS_TD: fas_td_cabs <= 0 for ifas_td = ') smsim.ld_int(ifas) smsim.ld_str('; QUITTING!!!')]);
        smsim.fstop(smsim.ffmt('(a, 3(1x,i6), 1x,es10.3)', ' npw2, nnyq, nfreqdb, fas_td_cabs: ', ...
            int32(N), int32(nnyq), int32(nfreqdb), single(fas(ifas, col))), 'runtime');
    end
    s_log(2:end) = s_log(2:end) + sum(log10(fas(2:nfreqdb, :)), 2);
    cabs = dt * abs(F(1:nnyq, end));
    vel = smsim.fast.trap_cumulative(acc, dt);
    dis = smsim.fast.trap_cumulative(vel, dt);
    pga(sl) = max(abs(acc), [], 1).';
    pgv(sl) = max(abs(vel), [], 1).';
    pgd(sl) = max(abs(dis), [], 1).';
    a1 = acc(1:end - 1, :); a2 = acc(2:end, :);
    asq4(sl) = sum((a1 .* a1 + a1 .* a2 + a2 .* a2) * (dt / 3), 1).';
    if i0 < nacc_save && nacc_save <= i0 + nb
        k = nacc_save - i0;
        acc_save = acc(:, k); vel_save = vel(:, k); dis_save = dis(:, k);
    end
    if psvcalc && nper > 0
        psv4(sl, :) = smsim.fast.peak_psv(acc, dt, double(per32), double(single(damp)));
    end
    i0 = i0 + nb;
end
run = sim.run;

% column file of Fourier spectra (the same prompt and write as smsim.fs_td)
f_params = smsim.trim_text(f_params);
indexp = smsim.td_driver_text('index_last_dot', f_params, 1);
f_suggest = smsim.td_driver_text('mag_dist_name', f_params, indexp, '.mxxxxr00000_fs.td.col', single(run.amag), ...
    single(run.rmod), [10 9 11 3 1; 100 8 11 4 1; Inf 7 11 5 1]);
if ~isempty(con)
    con.prompt([' Enter name of column file to contain Fourier spectra (cr = ' f_suggest '):']);
    name = con.read_line();
    name = name(1:min(220, numel(name)));
else
    name = '';
end
if smsim.td_driver_text('is_blank4', name), f_fas_td = f_suggest; else, f_fas_td = smsim.trim_text(name); end
df = single(1) / (single(N) * dt32);
fas_td_freq = single((0:nnyq - 1).') * df;
fk = fas_td_freq(1:nfreqdb);
model = single(smsim.fast.spect_amp(double(fk), run));
n = nsims;
avg = s_avg / n;
sqavg = sqrt(s_sq / n);
ratio = -ones(nfreqdb, 1);
nz = avg ~= 0;
ratio(nz) = sqavg(nz) ./ avg(nz);
lg = 10 .^ (s_log / n);
lg(1) = -999;
per4 = single(9999.9) * ones(nfreqdb, 1, 'single');
nzf = fk ~= 0;
per4(nzf) = single(1) ./ fk(nzf);
amag = single(run.amag); r = single(run.r); f_ff = single(run.f_ff); rmod = single(run.rmod);
lines = cell(nfreqdb + 3, 1);
lines{1} = ' Program file: FAS_TD_DRVR';
lines{2} = [' Parameter file: ' f_params];
lines{3} = ['    M      r   f_ff   rmod    freq(hz)   period(s)   model_fas     lastfas ' ...
    'E(fa^2)^1/2 E(fa)       E(^2)/E 10^E(log fa)'];
head = [' ' smsim.f_(4, 2, amag) ' ' smsim.f_(6, 2, r) ' ' smsim.f_(6, 2, f_ff) ' ' smsim.f_(6, 2, rmod) ' '];
for k = 1:nfreqdb
    lines{k + 3} = [head smsim.es_(11, 4, fk(k)) ' ' smsim.es_(11, 4, per4(k)) ' ' smsim.es_(11, 4, model(k)) ' ' ...
        smsim.es_(11, 4, single(cabs(k))) ' ' smsim.es_(11, 4, single(sqavg(k))) ' ' smsim.es_(11, 4, single(avg(k))) ' ' ...
        smsim.es_(11, 4, single(ratio(k))) '  ' smsim.es_(11, 4, single(lg(k)))];
end
fid = fopen(fullfile(workdir, f_fas_td), 'wt');
fprintf(fid, '%s\n', lines{:});
fclose(fid);

% means over the simulations
[pgasim, pgasim_std] = msd(pga);
[pgvsim, pgvsim_std] = msd(pgv);
[pgdsim, pgdsim_std] = msd(pgd);
[asq_m, asq_s] = msd(asq4);
fctr = pi / (2 * 981);
if psvcalc && nper > 0
    psvsim = mean(psv4, 1).';
    if nsims > 1, psvsim_std = std(psv4, 0, 1).'; else, psvsim_std = zeros(nper, 1); end
else
    psvsim = zeros(nper, 1); psvsim_std = psvsim;
end
res = struct('psvsim', psvsim, 'psvsim_std', psvsim_std, 'pgasim', pgasim, 'pgasim_std', pgasim_std, ...
    'pgvsim', pgvsim, 'pgvsim_std', pgvsim_std, 'pgdsim', pgdsim, 'pgdsim_std', pgdsim_std, ...
    'arias', fctr * asq_m, 'arias_std', fctr * asq_s, 'acc_save', acc_save, 'vel_save', vel_save, 'dis_save', dis_save, ...
    'fas_td_freq', fas_td_freq, 'fas_td_cabs', cabs, 'fas_td_cabs_avg', avg, 'fas_td_cabs_sqavg', sqavg, ...
    'fas_td_log_fas_avg', lg, 'f_fas_td', f_fas_td);
end

function [m, s] = msd(x)
m = mean(x);
if numel(x) > 1, s = std(x, 0); else, s = 0; end
end
