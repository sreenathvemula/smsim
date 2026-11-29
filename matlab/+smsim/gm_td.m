function [res, run] = gm_td(p, run, grid, rng, per, damp, psvcalc, nacc_save, nsims, sd_sims)
%GM_TD  Ground-motion measures from nsims time-domain simulations. Ports gm_td.
%   [res, run] = smsim.gm_td(p, run, grid, rng, per, damp, psvcalc, nacc_save, nsims, sd_sims). For each simulation:
%   acc_ts, velocity and displacement (acc2vd, no trend removal), the Arias integral, the 5-75 and 5-95 percent
%   durations from the integral of acc^2, peak acceleration, velocity and displacement and, if psvcalc, the
%   pseudo-velocity omega*rd at each period in per (s) with oscillator damping damp. Then the arithmetic and
%   geometric means (with the standard deviation or the factor) over the simulations. Defaults: per [], damp 0.05,
%   psvcalc true, nacc_save 1, nsims p.nsims. rng is a smsim.Rng started by the caller from
%   smsim.iseed_from_seed(p.seed) (gm_td seeds it itself in Fortran). sd_sims is the path of SD_sims.out, which
%   Fortran gm_td writes to the working folder when psvcalc is true ('' or missing writes nothing). Units: acc in
%   cm/s^2, Arias in cm/s. The returned run carries the COMMON changes of acc_ts (see smsim.acc_ts).
%   res fields are named as the Fortran arguments (psvsim, psvsim_std, psvsimgm, psvsimgm_fctr over the periods,
%   pgasim ... dur_95_05gm, acc_save, vel_save, dis_save of simulation nacc_save) and psv4 (nsims by nper, the
%   pseudo-velocity of every simulation).
if nargin < 5, per = []; end
if nargin < 6, damp = 0.05; end
if nargin < 7, psvcalc = true; end
if nargin < 8, nacc_save = 1; end
if nargin < 9 || isempty(nsims), nsims = p.nsims; end
if nargin < 10, sd_sims = ''; end
per = single(per(:));
nper = numel(per);
dt = single(run.params.dt);
c = smsim.constants();
pga4 = zeros(nsims, 1, 'single'); pgv4 = pga4; pgd4 = pga4; asq4 = pga4; d75 = pga4; d95 = pga4;
psv4 = zeros(nsims, nper, 'single');
acc_save = []; vel_save = []; dis_save = [];
if nper > 0, omega = single(c.TWOPI) ./ per; else, omega = per; end
for isim = 1:nsims
    [acc, run] = smsim.acc_ts(p, run, grid, rng);
    [~, vel, dis] = smsim.acc2vd(acc, dt, false, 0, 0);
    asq = smsim.accsqint(acc, dt, false);
    amax_sq = asq(end);
    j05 = smsim.locate(asq, single(0.05) * amax_sq);
    j75 = smsim.locate(asq, single(0.75) * amax_sq);
    j95 = smsim.locate(asq, single(0.95) * amax_sq);
    d75(isim) = single(j75 - j05) * dt;
    d95(isim) = single(j95 - j05) * dt;
    if isim == nacc_save
        acc_save = acc; vel_save = vel; dis_save = dis;
    end
    [lo, hi] = smsim.mnmax(acc); pga4(isim) = smsim.fmax(abs(lo), abs(hi));
    [lo, hi] = smsim.mnmax(vel); pgv4(isim) = smsim.fmax(abs(lo), abs(hi));
    [lo, hi] = smsim.mnmax(dis); pgd4(isim) = smsim.fmax(abs(lo), abs(hi));
    asq4(isim) = asq(end);
    if psvcalc
        for i = 1:nper
            rd = smsim.rs_calc(acc, omega(i), damp, dt, 0, 0, false);
            psv4(isim, i) = omega(i) * rd;
        end
    end
end
if psvcalc && ~isempty(sd_sims)
    smsim.write_sd_sims(sd_sims, per, psv4);
end
am = struct(); gm = struct();
series = struct('pga', pga4, 'pgv', pgv4, 'pgd', pgd4, 'asq', asq4, 'd75', d75, 'd95', d95);
names = fieldnames(series);
for k = 1:numel(names)
    n = names{k};
    [am.(n), am.([n '_s'])] = smsim.avg_std(series.(n), 1);
    [gm.(n), gm.([n '_s'])] = smsim.avg_std(series.(n), 2);
end
psvsim = zeros(nper, 1); psvsim_std = psvsim; psvsimgm = psvsim; psvsimgm_fctr = psvsim;
for i = 1:nper
    [psvsim(i), psvsim_std(i)] = smsim.avg_std(psv4(:, i), 1);
    [psvsimgm(i), psvsimgm_fctr(i)] = smsim.avg_std(psv4(:, i), 2);
end
fctr = single(c.PI) / (single(2) * single(981));   % Arias: pi/(2 g), g in cm/s^2
res = struct('psvsim', psvsim, 'psvsim_std', psvsim_std, 'psvsimgm', psvsimgm, 'psvsimgm_fctr', psvsimgm_fctr, ...
    'pgasim', am.pga, 'pgasim_std', am.pga_s, 'pgvsim', am.pgv, 'pgvsim_std', am.pgv_s, ...
    'pgdsim', am.pgd, 'pgdsim_std', am.pgd_s, ...
    'arias', double(fctr * single(am.asq)), 'arias_std', double(fctr * single(am.asq_s)), ...
    'pgasimgm', gm.pga, 'pgasimgm_fctr', gm.pga_s, 'pgvsimgm', gm.pgv, 'pgvsimgm_fctr', gm.pgv_s, ...
    'pgdsimgm', gm.pgd, 'pgdsimgm_fctr', gm.pgd_s, ...
    'ariasgm', double(fctr * single(gm.asq)), 'ariasgm_fctr', double(fctr * single(gm.asq_s)), ...
    'dur_75_05', am.d75, 'dur_75_05gm', gm.d75, 'dur_95_05', am.d95, 'dur_95_05gm', gm.d95, ...
    'acc_save', acc_save, 'vel_save', vel_save, 'dis_save', dis_save, 'psv4', psv4);
end
