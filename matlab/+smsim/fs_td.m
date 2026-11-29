function [res, run] = fs_td(p, run, grid, per, damp, psvcalc, nacc_save, nsims, f_params, con, workdir)
%FS_TD  Fourier spectra and ground-motion measures from time-domain simulations. Ports fs_td (fs_td.for).
%   [res, run] = smsim.fs_td(p, run, grid, per, damp, psvcalc, nacc_save, nsims, f_params, con, workdir).
%   fs_td is gm_td with three differences. It makes nsims accelerograms (acc_ts) and for each one takes the Fourier
%   amplitude spectrum with FORK (fas = dt*sqrt(npw2)*abs(fork(acc, -1)), bins 0 ... npw2/2 - 1, the Nyquist bin is not
%   used). It averages those spectra as E(fas), sqrt(E(fas^2)) and 10^E(log10 fas) and writes them with the model
%   spectrum to a column file whose name it asks for on standard input AFTER the simulations (the prompt and the
%   write are in this subroutine, so it takes the smsim.Console con and the working folder workdir). And it averages
%   arithmetically only: the standard deviation uses sums of squares in double, sqrt(n/(n-1)(sum x^2/n - mean^2)),
%   not avg_std. The pseudo-velocity comes from rd_calc, not rs_calc.
%   The random generator starts again from the seed of the params file on every call. The model column uses spect_amp
%   with iaorins = 1 and idva = 2, the values acc_ts leaves in COMMON. asqint_std is set only if nsims > 1 (for
%   nsims = 1 the Fortran variable is uninitialised; this port uses 0, which gfortran gave). A zero Fourier amplitude
%   at a bin above the first stops the program with the Fortran messages. per are the periods (s) used if psvcalc.
%   f_params is the params file name (it forms the suggested file name). res fields: psvsim, psvsim_std, pgasim ...
%   arias_std, acc_save, vel_save, dis_save, fas_td_freq (nnyq), fas_td_cabs (spectrum of the last simulation),
%   fas_td_cabs_avg (E(fas), first nnyq - 1 bins), fas_td_cabs_sqavg (sqrt(E(fas^2))), fas_td_log_fas_avg
%   (10^E(log10 fas), -999 at f = 0) and f_fas_td (the column file name).
if nargin < 8 || isempty(nsims), nsims = p.nsims; end
if nargin < 11, workdir = '.'; end
if nargin < 6, psvcalc = true; end
npw2 = grid.npw2;
dt = single(run.params.dt);
per = single(per(:));
nper = numel(per);
rng = smsim.Rng(smsim.iseed_from_seed(run.params.seed));
nnyq = npw2 / 2 + 1;
nfreqdb = nnyq - 1;
c = smsim.constants();
avgpsv = zeros(nper, 1, 'single');
psvcumsq = zeros(nper, 1);
avgpga = single(0); avgpgv = single(0); avgpgd = single(0); avgasqint = single(0);
pgacumsq = 0; pgvcumsq = 0; pgdcumsq = 0; asqintcumsq = 0;
cabs_avg = zeros(nnyq, 1, 'single');
cabs_sqavg = zeros(nnyq, 1, 'single');
log_avg = zeros(nnyq, 1, 'single');
df = single(1) / (single(npw2) * dt);
fas_td_freq = single((0:nnyq - 1).') * df;
fas_td_fact = dt * sqrt(single(npw2));
if nper > 0, omega = single(c.TWOPI) ./ per; else, omega = per; end
acc_save = []; vel_save = []; dis_save = [];
cabs = [];
for isim = 1:nsims
    [acc, run] = smsim.acc_ts(p, run, grid, rng);
    work = smsim.fork(complex(acc, zeros(npw2, 1, 'single')), -1.0);
    cabs = fas_td_fact * smsim.td_cabs(work(1:nnyq));
    cabs_avg(1:nfreqdb) = cabs_avg(1:nfreqdb) + cabs(1:nfreqdb);
    cabs_sqavg(1:nfreqdb) = cabs_sqavg(1:nfreqdb) + cabs(1:nfreqdb) .* cabs(1:nfreqdb);
    log_avg(1) = single(-999);
    bad = find(cabs(2:nfreqdb) <= 0, 1);
    if ~isempty(bad)
        ifas = bad + 1;
        fprintf('%s\n', [smsim.ld_str(' ERROR IN FS_TD: fas_td_cabs <= 0 for ifas_td = ') smsim.ld_int(ifas) smsim.ld_str('; QUITTING!!!')]);
        smsim.fstop(smsim.ffmt('(a, 3(1x,i6), 1x,es10.3)', ' npw2, nnyq, nfreqdb, fas_td_cabs: ', ...
            int32(npw2), int32(nnyq), int32(nfreqdb), cabs(ifas)), 'runtime');
    end
    log_avg(2:nfreqdb) = log_avg(2:nfreqdb) + smsim.log10f(cabs(2:nfreqdb));
    [~, vel, dis] = smsim.acc2vd(acc, dt, false, 0, 0);
    asq = smsim.accsqint(acc, dt, false);
    if isim == nacc_save
        acc_save = acc; vel_save = vel; dis_save = dis;
    end
    [lo, hi] = smsim.mnmax(acc); pga = smsim.fmax(abs(lo), abs(hi));
    [lo, hi] = smsim.mnmax(vel); pgv = smsim.fmax(abs(lo), abs(hi));
    [lo, hi] = smsim.mnmax(dis); pgd = smsim.fmax(abs(lo), abs(hi));
    asqint = asq(end);
    avgpga = avgpga + pga;
    avgpgv = avgpgv + pgv;
    avgpgd = avgpgd + pgd;
    avgasqint = avgasqint + asqint;
    pgacumsq = pgacumsq + double(pga * pga);
    pgvcumsq = pgvcumsq + double(pgv * pgv);
    pgdcumsq = pgdcumsq + double(pgd * pgd);
    asqintcumsq = asqintcumsq + double(asqint * asqint);
    if psvcalc
        for i = 1:nper
            rd = smsim.rd_calc(acc, omega(i), damp, dt, 0, 0);
            psv = omega(i) * rd;
            avgpsv(i) = avgpsv(i) + psv;
            psvcumsq(i) = psvcumsq(i) + double(psv * psv);
        end
    end
end

% column file of Fourier spectra (the same prompt and write as in fs_td)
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
freq_model = single(smsim.spect_amp(double(fas_td_freq(1:nfreqdb)), run));
amag = single(run.amag); r = single(run.r); f_ff = single(run.f_ff); rmod = single(run.rmod);
n = single(nsims);
lines = cell(nfreqdb + 3, 1);
lines{1} = ' Program file: FAS_TD_DRVR';
lines{2} = [' Parameter file: ' f_params];
lines{3} = ['    M      r   f_ff   rmod    freq(hz)   period(s)   model_fas     lastfas ' ...
    'E(fa^2)^1/2 E(fa)       E(^2)/E 10^E(log fa)'];
for k = 1:nfreqdb
    avg = cabs_avg(k) / n;
    sqavg = sqrt(cabs_sqavg(k) / n);
    ratio = single(-1);
    if avg ~= 0, ratio = sqavg / avg; end
    if k == 1
        lg = single(-999);
    else
        lg = smsim.powf(single(10), log_avg(k) / n);
    end
    cabs_avg(k) = avg; cabs_sqavg(k) = sqavg; log_avg(k) = lg;
    fk = fas_td_freq(k);
    if fk == 0, per4output = single(9999.9); else, per4output = single(1) / fk; end
    lines{k + 3} = [' ' smsim.f_(4, 2, amag) ' ' smsim.f_(6, 2, r) ' ' smsim.f_(6, 2, f_ff) ' ' smsim.f_(6, 2, rmod) ' ' ...
        smsim.es_(11, 4, fk) ' ' smsim.es_(11, 4, per4output) ' ' smsim.es_(11, 4, freq_model(k)) ' ' ...
        smsim.es_(11, 4, cabs(k)) ' ' smsim.es_(11, 4, sqavg) ' ' smsim.es_(11, 4, avg) ' ' smsim.es_(11, 4, ratio) '  ' ...
        smsim.es_(11, 4, lg)];
end
fid = fopen(fullfile(workdir, f_fas_td), 'wt');
fprintf(fid, '%s\n', lines{:});
fclose(fid);

% averages
pgasim = avgpga / n; pgvsim = avgpgv / n; pgdsim = avgpgd / n;
asqint = avgasqint / n;
if psvcalc, psvsim = avgpsv / n; else, psvsim = zeros(nper, 1, 'single'); end
pgasim_std = single(0); pgvsim_std = single(0); pgdsim_std = single(0); asqint_std = single(0);
psvsim_std = zeros(nper, 1, 'single');
if nsims > 1
    factr = double(single(nsims) / single(nsims - 1));
    sd = @(cum, mean_) sdev(factr, cum, nsims, mean_);
    pgasim_std = sd(pgacumsq, pgasim); pgvsim_std = sd(pgvcumsq, pgvsim); pgdsim_std = sd(pgdcumsq, pgdsim);
    asqint_std = sd(asqintcumsq, asqint);
    if psvcalc
        for i = 1:nper, psvsim_std(i) = sd(psvcumsq(i), psvsim(i)); end
    end
end
g = single(981);
arias_fctr = single(c.PI) / (single(2) * g);
arias = arias_fctr * asqint;
arias_std = arias_fctr * asqint_std;
res = struct('psvsim', psvsim, 'psvsim_std', psvsim_std, 'pgasim', pgasim, 'pgasim_std', pgasim_std, ...
    'pgvsim', pgvsim, 'pgvsim_std', pgvsim_std, 'pgdsim', pgdsim, 'pgdsim_std', pgdsim_std, ...
    'arias', double(arias), 'arias_std', double(arias_std), 'acc_save', acc_save, 'vel_save', vel_save, ...
    'dis_save', dis_save, 'fas_td_freq', fas_td_freq, 'fas_td_cabs', cabs, 'fas_td_cabs_avg', cabs_avg, ...
    'fas_td_cabs_sqavg', cabs_sqavg, 'fas_td_log_fas_avg', log_avg, 'f_fas_td', f_fas_td);
end

function s = sdev(factr, cum, nsims, mean_)
x = factr * (cum / nsims - double(mean_ * mean_));
if x >= 0, s = single(sqrt(x)); else, s = single(NaN); end
end
