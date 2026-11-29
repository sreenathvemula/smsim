function [res, run] = gm_td(p, run, grid, stream, per, damp, psvcalc, nacc_save, nsims, sd_sims)
%GM_TD  Ground-motion measures from nsims time-domain simulations, batched and in double. Fast smsim.gm_td.
%   [res, run] = smsim.fast.gm_td(p, run, grid, stream, per, damp, psvcalc, nacc_save, nsims, sd_sims) has the arguments and
%   the result fields of smsim.gm_td (psvsim, psvsim_std, psvsimgm, psvsimgm_fctr over the periods, pgasim ... dur_95_05gm,
%   acc_save, vel_save, dis_save of simulation nacc_save, psv4 of size nsims by nper), all double. stream is
%   smsim.fast.new_stream(p) (the stream starts from the seed, as gm_td seeds its Rng). sd_sims is the path of SD_sims.out
%   ('' or missing writes nothing). The series come from smsim.fast.TdSim, the velocity and displacement by cumulative
%   trapezoids on all simulations of a batch, the oscillator peaks by smsim.fast.peak_psv (a filter per period over all
%   simulations of the batch), the durations from the cumulative integral of acc^2. Port of smsim.fast.td.gm_td_fast.
if nargin < 5, per = []; end
if nargin < 6, damp = 0.05; end
if nargin < 7, psvcalc = true; end
if nargin < 8, nacc_save = 1; end
if nargin < 9 || isempty(nsims), nsims = p.nsims; end
if nargin < 10, sd_sims = ''; end
per32 = single(per(:));
perd = double(per32);
nper = numel(perd);
dt = double(single(run.params.dt));
damp = double(single(damp));
sim = smsim.fast.TdSim(p, run, grid, stream);
pga = zeros(nsims, 1); pgv = pga; pgd = pga; asq4 = pga; d75 = pga; d95 = pga;
psv4 = zeros(nsims, nper);
acc_save = []; vel_save = []; dis_save = [];
i0 = 0;
for nb = sim.batch_plan(nsims)
    acc = sim.batch(nb);
    sl = i0 + 1:i0 + nb;
    vel = smsim.fast.trap_cumulative(acc, dt);
    dis = smsim.fast.trap_cumulative(vel, dt);
    pga(sl) = max(abs(acc), [], 1).';
    pgv(sl) = max(abs(vel), [], 1).';
    pgd(sl) = max(abs(dis), [], 1).';
    a1 = acc(1:end - 1, :); a2 = acc(2:end, :);
    asq = zeros(size(acc));
    asq(2:end, :) = cumsum((a1 .* a1 + a1 .* a2 + a2 .* a2) * (dt / 3), 1);
    amax = asq(end, :);
    asq4(sl) = amax.';
    j05 = locate_cols(asq, 0.05 * amax);
    d75(sl) = ((locate_cols(asq, 0.75 * amax) - j05) * dt).';
    d95(sl) = ((locate_cols(asq, 0.95 * amax) - j05) * dt).';
    if i0 < nacc_save && nacc_save <= i0 + nb
        k = nacc_save - i0;
        acc_save = acc(:, k); vel_save = vel(:, k); dis_save = dis(:, k);
    end
    if psvcalc && nper > 0
        psv4(sl, :) = smsim.fast.peak_psv(acc, dt, perd, damp);
    end
    i0 = i0 + nb;
end
run = sim.run;
if psvcalc && ~isempty(sd_sims)
    smsim.write_sd_sims(sd_sims, per32, single(psv4));
end
[psv, psv_sd] = smsim.fast.avg_std(psv4, 1);
[psvg, psvg_f] = smsim.fast.avg_std(psv4, 2);
series = struct('pga', pga, 'pgv', pgv, 'pgd', pgd, 'asq', asq4, 'd75', d75, 'd95', d95);
am = struct(); gm = struct();
for n = fieldnames(series).'
    [am.(n{1}), am.([n{1} '_s'])] = smsim.fast.avg_std(series.(n{1}), 1);
    [gm.(n{1}), gm.([n{1} '_s'])] = smsim.fast.avg_std(series.(n{1}), 2);
end
fctr = pi / (2 * 981);   % Arias intensity: pi / (2 g), g in cm/s^2
if nper == 0, psv = zeros(0, 1); psv_sd = psv; psvg = psv; psvg_f = psv; end
res = struct('psvsim', psv(:), 'psvsim_std', psv_sd(:), 'psvsimgm', psvg(:), 'psvsimgm_fctr', psvg_f(:), ...
    'pgasim', am.pga, 'pgasim_std', am.pga_s, 'pgvsim', am.pgv, 'pgvsim_std', am.pgv_s, ...
    'pgdsim', am.pgd, 'pgdsim_std', am.pgd_s, ...
    'arias', fctr * am.asq, 'arias_std', fctr * am.asq_s, ...
    'pgasimgm', gm.pga, 'pgasimgm_fctr', gm.pga_s, 'pgvsimgm', gm.pgv, 'pgvsimgm_fctr', gm.pgv_s, ...
    'pgdsimgm', gm.pgd, 'pgdsimgm_fctr', gm.pgd_s, ...
    'ariasgm', fctr * gm.asq, 'ariasgm_fctr', fctr * gm.asq_s, ...
    'dur_75_05', am.d75, 'dur_75_05gm', gm.d75, 'dur_95_05', am.d95, 'dur_95_05gm', gm.d95, ...
    'acc_save', acc_save, 'vel_save', vel_save, 'dis_save', dis_save, 'psv4', psv4);
end

function j = locate_cols(asq, x)
% Lower knot index (1-based) of x in each ascending column of asq: the number of entries <= x, with the end values of
% smsim.locate (x equal to the first entry gives 1, x equal to the last gives n - 1).
n = size(asq, 1);
j = sum(asq <= x, 1);
j(x == asq(1, :)) = 1;
j(x == asq(end, :)) = n - 1;
end
