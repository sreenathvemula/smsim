classdef AccSource < handle
    %ACCSOURCE  Serves simulated acceleration series one at a time from batches (smsim.fast.TdSim): fast replacement for
    %   a loop of smsim.acc_ts calls. src = smsim.fast.AccSource(p, run, grid, stream, nsims) makes the batches of nsims series
    %   (in batches that fit TdSim.max_bytes). [acc, run] = src.next() returns the next series as a single column, as acc_ts
    %   does, and the run with the COMMON changes of the series served so far. nsims is the number of calls the program makes;
    %   a call beyond it makes one more batch of 1. Port of smsim.fast.drivers.acc_ts_compat (Python).
    properties
        sim
        plan
        ib = 0
        buf = []
        pos = 0
    end
    methods
        function obj = AccSource(p, run, grid, stream, nsims)
            if nargin < 5, nsims = 1; end
            obj.sim = smsim.fast.TdSim(p, run, grid, stream);
            obj.plan = obj.sim.batch_plan(nsims);
        end
        function [acc, run] = next(obj)
            if obj.pos >= size(obj.buf, 2)
                obj.ib = obj.ib + 1;
                if obj.ib <= numel(obj.plan), nb = obj.plan(obj.ib); else, nb = 1; end
                obj.buf = single(obj.sim.batch(nb));
                obj.pos = 0;
            end
            obj.pos = obj.pos + 1;
            acc = obj.buf(:, obj.pos);
            run = obj.sim.run;
        end
    end
end
