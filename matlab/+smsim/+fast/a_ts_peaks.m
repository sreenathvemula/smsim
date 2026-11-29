function [pga, run] = a_ts_peaks(p, run, grid, stream, nsims, max_bytes)
%A_TS_PEAKS  Peak absolute acceleration of each of nsims simulations (the pga column of a_ts_drvr), double, nsims by 1.
%   [pga, run] = smsim.fast.a_ts_peaks(p, run, grid, stream, nsims). Series are made in batches that fit max_bytes.
if nargin < 6, max_bytes = 400e6; end
sim = smsim.fast.TdSim(p, run, grid, stream, max_bytes);
pga = zeros(nsims, 1);
i0 = 0;
for nb = sim.batch_plan(nsims)
    acc = sim.batch(nb);
    pga(i0 + 1:i0 + nb) = max(abs(acc), [], 1).';
    i0 = i0 + nb;
end
run = sim.run;
end
