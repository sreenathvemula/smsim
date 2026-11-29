classdef TestRvTrace < matlab.unittest.TestCase
    %TESTRVTRACE  Every integrand value and every step of the random-vibration moment integrals, against an instrumented
    %   Fortran run, as test_rv_trace.py.
    %   reference/harness/make_rv_trace.py compiles a copy of the RV Fortran (the original sources are only read) that
    %   writes, for each call of amom_rv in gm_rv_drvr (control file gm_rv_drvr_ctl/logsp.ctl: M 6 at 100 km and M 5 at 5
    %   km, PGD, PGV, PGA and six oscillator periods, 72 moment integrals), the values that fix the integrand, the number of
    %   derivs calls, the sum of A and of the integrand over those calls, and every accepted odeint step (hdid, hnext, x and
    %   y). reference/data/rv_trace_logsp.txt holds them. Here the MATLAB driver runs the same control file with the trace
    %   hook smsim.rv_hook set (TestRvTrace RvTraceRecorder) and the same quantities are compared with no tolerance (single
    %   equality, and equality of the double sums, which fixes every one of the several thousand integrand values to the
    %   last bit in practice).
    properties (Constant)
        NAME = 'logsp'
    end
    methods (Static)
        function v = hex2double(t)
            %HEX2DOUBLE  float.fromhex of a C99 hex float such as 0x1.7de8751855700p+5.
            tk = regexp(t, '^(-?)0x([01])\.?([0-9a-f]*)p([+-]\d+)$', 'tokens', 'once');
            frac = tk{3};
            m = str2double(tk{2});
            if ~isempty(frac), m = m + hex2dec(frac) / 16 ^ numel(frac); end
            v = m * 2 ^ str2double(tk{4});
            if strcmp(tk{1}, '-'), v = -v; end
        end
        function blocks = read_reference(name)
            ln = RvCmp.splitlines(RvCmp.read([TestRef.ref() '/rv_trace_' name '.txt']));
            blocks = {};
            cur = [];
            for i = 1:numel(ln)
                if isempty(ln{i}) || ln{i}(1) == '#', continue, end
                t = strsplit(strtrim(ln{i}));
                switch t{1}
                    case 'I'
                        if ~isempty(cur), blocks{end + 1} = cur; end %#ok<AGROW>
                        cur = struct('i', str2double(t{3}), 'nd', str2double(t{5}), 'nq', str2double(t{7}), ...
                            'suma', TestRvTrace.hex2double(t{9}), 'sumd', TestRvTrace.hex2double(t{11}), 'Q', zeros(0, 4, 'single'));
                    case 'S', cur.S = single(str2double(t(2:end)));
                    case 'M', cur.M = single(str2double(t(2:end)));
                    case 'R', cur.R = single(str2double(t(2:end)));
                    case 'Q', cur.Q(end + 1, :) = single(str2double(t(2:end)));
                end
            end
            if ~isempty(cur), blocks{end + 1} = cur; end
        end
        function blocks = run_matlab(name)
            rec = RvTraceRecorder();
            smsim.rv_hook(rec);
            cl1 = onCleanup(@() smsim.rv_hook([])); %#ok<NASGU>
            tmp = tempname(); mkdir(tmp);
            cl2 = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            TestRef.stage_ena_rv_params(tmp);
            ctl = RvCmp.splitlines(RvCmp.read([TestRef.harness() '/gm_rv_drvr_ctl/' name '.ctl']));
            evalc('gm_rv_drvr(ctl, tmp, false)');
            blocks = rec.blocks;
        end
        function [ref, mat] = traces()
            persistent R M
            if isempty(R)
                R = TestRvTrace.read_reference(TestRvTrace.NAME);
                M = TestRvTrace.run_matlab(TestRvTrace.NAME);
            end
            ref = R; mat = M;
        end
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function number_of_integrals(tc)
            [ref, mat] = TestRvTrace.traces();
            tc.assertEqual(numel(ref), 72);
            tc.assertEqual(numel(mat), 72);
            tc.assertEqual(cellfun(@(b) b.i, ref), cellfun(@(b) b.i, mat));
        end
        function integrand_setup_values_equal(tc)
            % fa, fb, am0, stress, freq_indep_factor, rmod, iaorins, idva, fosc, f_ff, const, gsprd, amag and fup, eps_int
            [ref, mat] = TestRvTrace.traces();
            for k = 1:numel(ref)
                tc.verifyEqual(mat{k}.S, ref{k}.S, sprintf('integral %d: S', k));
                tc.verifyEqual(mat{k}.M, ref{k}.M, sprintf('integral %d: M', k));
            end
        end
        function derivs_calls_and_sums_equal(tc)
            [ref, mat] = TestRvTrace.traces();
            for k = 1:numel(ref)
                tc.verifyEqual(mat{k}.nd, ref{k}.nd, sprintf('integral %d: derivs calls', k));
                tc.verifyEqual(mat{k}.suma, ref{k}.suma, sprintf('integral %d: sum of A', k));
                tc.verifyEqual(mat{k}.sumd, ref{k}.sumd, sprintf('integral %d: sum of dydf', k));
            end
        end
        function steps_equal(tc)
            [ref, mat] = TestRvTrace.traces();
            for k = 1:numel(ref)
                tc.assertEqual(size(mat{k}.Q, 1), size(ref{k}.Q, 1), sprintf('integral %d: accepted steps', k));
                tc.verifyEqual(mat{k}.Q, ref{k}.Q, sprintf('integral %d: steps', k));
            end
        end
        function moments_equal(tc)
            [ref, mat] = TestRvTrace.traces();
            for k = 1:numel(ref)
                tc.verifyEqual(mat{k}.R(2), ref{k}.R(2), sprintf('integral %d: amom', k));
            end
        end
    end
end
