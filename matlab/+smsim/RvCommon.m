classdef RvCommon < handle
    %RVCOMMON  The part of COMMON /rv/ that persists from one gm_rv call to the next (Fortran keeps it between calls).
    %   c = smsim.RvCommon(). Pass one object to every gm_rv call of a run. A field that a call leaves untouched (an
    %   early ynull return) keeps the value of the previous call, and trms and avib stay stale when osc_crrctn has no
    %   branch. Before the first call all values are 0 (COMMON is zero at program start). An unset field of a result
    %   is [] (see smsim.rv_result). Ports rv.RvCommon.
    %   keep_unset true (used by smsim.RvLoop) makes merge leave the result alone, and stale() reads from the struct
    %   override instead of from the previous call.
    properties
        last = []
        keep_unset = false
        override = struct()
    end
    methods
        function res = merge(obj, res)
            %MERGE  Fill the unset fields of res (not set by this call) from the previous call, or 0.0.
            if obj.keep_unset, return, end
            names = fieldnames(res);
            for i = 1:numel(names)
                n = names{i};
                if isempty(res.(n))
                    if isempty(obj.last), res.(n) = 0.0; else, res.(n) = obj.last.(n); end
                end
            end
            obj.last = res;
        end
        function v = stale(obj, name)
            if obj.keep_unset
                v = obj.override.(name);
            elseif isempty(obj.last)
                v = 0.0;
            else
                v = obj.last.(name);
            end
        end
    end
end
