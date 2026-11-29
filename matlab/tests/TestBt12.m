classdef TestBt12 < matlab.unittest.TestCase
    %TESTBT12  bt12osc_eval_eq, drms_dex_f and bt12_td_rv_for_pga_or_pgv_f (ENA and WNA tables, including out-of-range M
    %   and R that return ynull) against the original Fortran (reference/harness/test_rv_units.for), as the matching tests
    %   of test_rv_units.py. Tolerances as in Python (about 1.5 times the maximum measured over the cases; the Fortran
    %   reference values have 10 digits): bt12osc_eval_eq 3e-7, drms_dex_f 5e-7, bt12_td_rv 2.5e-7. MATLAB measured maxima
    %   are written by the test failure message if exceeded. The three functions run in REAL arithmetic (they call
    %   smsim.rv_bt12osc_eval_eq, rv_drms_dex_f and rv_bt12_td_rv, audit fault E4), so ynull is the REAL -9.99.
    properties (TestParameter)
        evaleq = TestBt12.keys('evaleq_')
        drms = TestBt12.keys('drms_')
        tdrv = TestBt12.keys('tdrv_')
    end
    methods (Static)
        function D = data()
            persistent X
            if isempty(X), X = TestRef.read_name_values([TestRef.ref() '/rv_units.txt']); end
            D = X;
        end
        function k = keys(prefix)
            persistent K
            if isempty(K), K = TestBt12.data().keys(); end
            k = K(strncmp(K, prefix, numel(prefix)));
        end
        function [ena, wna] = tables()
            persistent T
            if isempty(T)
                p = TestRef.read_params_h([TestRef.ref() '/ena_abs_pars.params'], false);
                T = {p.bt12ena, p.bt12wna};
            end
            ena = T{1}; wna = T{2};
        end
    end
    methods (Test)
        function bt12osc_eval_eq(tc, evaleq)
            parts = strsplit(evaleq, '_');
            i = str2double(parts{2});
            aa = 0.1 * i;
            got = zeros(1, 7);
            c = smsim.constants();
            for k = 1:7
                got(k) = smsim.bt12osc_eval_eq(0.01 * 10.0 ^ (0.5 * k), 0.05, 1.0 + aa, -0.3 * aa, 2.0, 0.5, 0.7, 1.5, 0.4, c.TWOPI);
            end
            TestRef.assertClose(tc, got, TestRef.num(TestBt12.data(), evaleq), 3e-7, 0, evaleq);
        end
        function drms_dex_f(tc, drms)
            d = TestRef.num(TestBt12.data(), drms);
            parts = strsplit(drms, '_');
            [ena, wna] = TestBt12.tables();
            if str2double(parts{2}) == 1, bt = ena; else, bt = wna; end
            got = 0;
            evalc('got = smsim.drms_dex_f(d(1), d(2), d(3), d(4), bt, -9.99);');
            TestRef.assertClose(tc, got, d(5), 5e-7, 0, drms);
        end
        function bt12_td_rv(tc, tdrv)
            d = TestRef.num(TestBt12.data(), tdrv);
            parts = strsplit(tdrv, '_');
            [ena, wna] = TestBt12.tables();
            if str2double(parts{2}) == 1, bt = ena; else, bt = wna; end
            got = [0 0];
            evalc(['got = [smsim.bt12_td_rv_for_pga_or_pgv_f(d(1), d(2), bt.td_rv_pga, bt, -9.99), ' ...
                'smsim.bt12_td_rv_for_pga_or_pgv_f(d(1), d(2), bt.td_rv_pgv, bt, -9.99)];']);
            TestRef.assertClose(tc, got, d(3:4), 2.5e-7, 0, tdrv);
        end
        function out_of_range_messages(tc)
            % m out of range: the Fortran screen message and ynull
            [ena, ~] = TestBt12.tables();
            out = '';
            got = 0;
            out = evalc('got = smsim.drms_dex_f(1.0, 1.0, 20.0, 0.05, ena, -9.99);');
            tc.verifyEqual(got, double(single(-9.99)));   % ynull is a REAL in Fortran
            tc.verifyTrue(contains(out, 'In drms_dex_f, m is out of range: m, j,  m4bt12osc ='));
            out = evalc('got = smsim.drms_dex_f(1.0, 6.0, 1e9, 0.05, ena, -9.99);');
            tc.verifyEqual(got, double(single(-9.99)));
            tc.verifyTrue(contains(out, 'In drms_dex_f, logr is out of range: r, logr, k,  logr4bt12osc ='));
            tc.verifyEqual(smsim.bt12_td_rv_for_pga_or_pgv_f(1.0, 20.0, ena.td_rv_pga, ena, -9.99), double(single(-9.99)));
        end
    end
end
