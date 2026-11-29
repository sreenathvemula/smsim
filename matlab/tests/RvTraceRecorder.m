classdef RvTraceRecorder < handle
    %RVTRACERECORDER  The trace hook of smsim.rv_hook for TestRvTrace: for each call of amom_rv it records the values that
    %   fix the integrand (S), fup and eps_int (M), the number of derivs calls, the double sums of the spectrum A and of the
    %   integrand over those calls, every accepted odeint step (hdid, hnext, x, y) and the result. Not a test class.
    properties
        blocks = {}
    end
    methods
        function amom_begin(obj, i, run, fup, eps_int)
            F = @single;
            sc = run.scale;
            b.i = i; b.nd = 0; b.suma = 0.0; b.sumd = 0.0; b.Q = zeros(0, 4, 'single');
            b.S = F([sc.fa, sc.fb, sc.am0, sc.stress, run.gs.freq_indep_factor, run.rmod, run.iaorins, run.idva, run.fosc, ...
                run.f_ff, run.gs.const, run.gs.gsprd, run.amag]);
            b.M = F([fup, eps_int]);
            b.R = [];
            obj.blocks{end + 1} = b;
        end
        function deriv(obj, ~, a, val)
            b = obj.blocks{end};
            b.nd = b.nd + 1;
            b.suma = b.suma + double(a);
            b.sumd = b.sumd + double(val(1));
            obj.blocks{end} = b;
        end
        function step(obj, hdid, hnext, x, y1)
            b = obj.blocks{end};
            b.Q(end + 1, :) = single([hdid hnext x y1]);
            obj.blocks{end} = b;
        end
        function amom_end(obj, ~, m)
            b = obj.blocks{end};
            b.R = single([0.5 * single(m), m]);
            obj.blocks{end} = b;
        end
    end
end
