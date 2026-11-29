function [acc, run] = acc_ts_batch(p, run, grid, stream, nsims, max_bytes)
%ACC_TS_BATCH  nsims simulated acceleration series at once, double, size npw2 by nsims (cm/s^2). Fast acc_ts.
%   [acc, run] = smsim.fast.acc_ts_batch(p, run, grid, stream, nsims) with stream = smsim.fast.new_stream(p). Column k is
%   column k of the exact series (nsims calls of smsim.acc_ts with smsim.Rng(smsim.iseed_from_seed(p.seed))) to about 3e-7 of
%   its peak. The returned run holds the COMMON changes of the series (see smsim.fast.TdSim). The whole array is held in memory.
if nargin < 6, max_bytes = 400e6; end
sim = smsim.fast.TdSim(p, run, grid, stream, max_bytes);
acc = zeros(grid.npw2, nsims);
i0 = 0;
for nb = sim.batch_plan(nsims)
    acc(:, i0 + 1:i0 + nb) = sim.batch(nb);
    i0 = i0 + nb;
end
run = sim.run;
end
