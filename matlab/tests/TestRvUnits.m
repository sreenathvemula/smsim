classdef TestRvUnits < matlab.unittest.TestCase
    %TESTRVUNITS  Stand-alone random-vibration routines against the original Fortran (reference/harness/test_rv_units.for),
    %   as test_rv_units.py: cl68_numrcl_int (qromb, trapzd, polint), cl68_integrand, qmidpnt (midpnt), polint,
    %   PF_DK80eq2PDF, DK80eq2PDF, get_fup, bt12osc_eval_eq, drms_dex_f and bt12_td_rv_for_pga_or_pgv_f (the REAL
    %   versions smsim.rv_bt12osc_eval_eq, rv_drms_dex_f, rv_bt12_td_rv that the random-vibration code uses).
    %   Also trapzd, midpnt, qromb, qmidpnt, rkck and rkqs on the cases of the closeout driver (closeout_misc.txt) and the
    %   screen messages of the integration routines.
    %   The Fortran reference values have 10 significant digits, so printing alone gives up to 5e-10 relative; every
    %   comparison here allows PRINT = 1e-9. Python needed 7e-7 for cl68_numrcl_int, 4e-7 for qmidpnt and 6e-8 for polint,
    %   because its qromb, midpnt and polint were float64: these are REAL here and equal the Fortran values.
    properties (Constant)
        PRINT = 1e-9
    end
    properties (TestParameter)
        stop_case = {'polint_den0', 'qromb_steps', 'qmidpnt_steps', 'odeint_steps', 'odeint_hmin'}
    end
    methods (Static)
        function D = data()
            persistent X
            if isempty(X), X = TestRef.read_name_values([TestRef.ref() '/rv_units.txt']); end
            D = X;
        end
        function k = keys(prefix)
            K = TestRvUnits.data().keys();
            k = K(strncmp(K, prefix, numel(prefix)));
        end
        function D = misc()
            persistent X
            if isempty(X), X = TestRef.read_name_values([TestRef.ref() '/closeout_misc.txt']); end
            D = X;
        end
        function [ena, wna] = tables()
            persistent T
            if isempty(T)
                p = TestRef.read_params_h([TestRef.ref() '/ena_abs_pars.params'], false);
                T = {p.bt12ena, p.bt12wna};
            end
            ena = T{1}; wna = T{2};
        end
        function y = fx(x)
            y = smsim.expf(-x) * smsim.cosf(single(3.0) * x) + x * x;
        end
        function y = fy(x)
            y = smsim.expf(-x) + single(1.0) / (single(1.0) + x * x);
        end
        function [xa, ya] = polint_data()
            F = @single;
            xa = zeros(1, 5, 'single'); ya = xa;
            for i = 1:5
                xa(i) = F(1.0) / F(4.0 ^ (i - 1));
                x = xa(i);
                ya(i) = F(2.0) + F(3.0) * x - F(0.5) * (x * x) + F(0.1) * (x * x * x) + F(0.01) * ((x * x) * (x * x));
            end
        end
    end
    methods (Test)
        function cl68_numrcl_int(tc)
            keys = TestRvUnits.keys('cl68_');
            tc.assertEqual(numel(keys), 54);
            for i = 1:numel(keys)
                d = TestRef.num(TestRvUnits.data(), keys{i});
                [res, zup] = smsim.cl68_numrcl_int(d(1), d(2), 10.0);
                TestRef.assertClose(tc, [res zup], d(3:4), TestRvUnits.PRINT, 0, keys{i});
            end
        end
        function cl68_zup_input(tc)
            keys = TestRvUnits.keys('cl68zup_');
            tc.assertEqual(numel(keys), 3);
            for i = 1:numel(keys)
                d = TestRef.num(TestRvUnits.data(), keys{i});
                [res, zup] = smsim.cl68_numrcl_int(50.0, 0.9, d(1));
                TestRef.assertClose(tc, [res zup], d(2:3), TestRvUnits.PRINT, 0, keys{i});
            end
        end
        function cl68_integrand(tc)
            d = TestRef.num(TestRvUnits.data(), 'integrand_an50_xi0.9');
            got = zeros(1, 8);
            for k = 1:8, got(k) = smsim.cl68_integrand(0.5 * k, 0.9, 50.0); end
            TestRef.assertClose(tc, got, d, TestRvUnits.PRINT, 0, 'cl68_integrand');
        end
        function qmidpnt(tc)
            keys = TestRvUnits.keys('qmidpnt_');
            tc.assertEqual(numel(keys), 9);
            for i = 1:numel(keys)
                d = TestRef.num(TestRvUnits.data(), keys{i});
                got = smsim.qmidpnt(@(z) smsim.cl68_integrand(z, d(2), d(1)), 0.0, 5.0);
                TestRef.assertClose(tc, got, d(3), TestRvUnits.PRINT, 0, keys{i});
            end
        end
        function polint(tc)
            d = TestRef.num(TestRvUnits.data(), 'polint');
            [xa, ya] = TestRvUnits.polint_data();
            [y0, dy0] = smsim.polint(xa, ya, 0.0);
            [y1, dy1] = smsim.polint(xa, ya, 0.3);
            % dy is a difference of nearly equal numbers, so it is compared in absolute terms against the 10 printed digits of y
            TestRef.assertClose(tc, [y0 dy0 y1 dy1], d, TestRvUnits.PRINT, 1e-9 * 3, 'polint');
        end
        function pf_dk80eq2pdf(tc)
            keys = TestRvUnits.keys('pf_');
            tc.assertEqual(numel(keys), 147);
            for i = 1:numel(keys)
                d = TestRef.num(TestRvUnits.data(), keys{i});
                [na, pf] = smsim.pf_dk80eq2pdf(d(1), d(2), d(3));
                tc.assertEqual(na, d(4), keys{i});
                TestRef.assertClose(tc, pf, d(5), TestRvUnits.PRINT, 0, keys{i});
            end
        end
        function dk80eq2pdf(tc)
            keys = TestRvUnits.keys('pdf_');
            tc.assertEqual(numel(keys), 49);
            anzs = [1.33, 2.0, 5.0, 20.0, 100.0, 500.0, 3000.0];
            qs = [0.001, 0.05, 0.1, 0.2, 0.5, 0.9, 1.0];
            for i = 1:numel(keys)
                parts = strsplit(keys{i}, '_');
                got = smsim.dk80eq2pdf(0.5 * (1:12), qs(str2double(parts{3})), anzs(str2double(parts{2})));
                TestRef.assertClose(tc, got, TestRef.num(TestRvUnits.data(), keys{i}), TestRvUnits.PRINT, 0, keys{i});
            end
        end
        function get_fup(tc)
            keys = TestRvUnits.keys('fup_');
            tc.assertEqual(numel(keys), 27);
            for i = 1:numel(keys)
                d = TestRef.num(TestRvUnits.data(), keys{i});
                TestRef.assertClose(tc, smsim.get_fup(d(1), d(2), d(3)), d(4), TestRvUnits.PRINT, 0, keys{i});
            end
        end
        function bt_dims(tc)
            [ena, wna] = TestRvUnits.tables();
            tc.assertEqual([ena.nm ena.nr wna.nm wna.nr], TestRef.num(TestRvUnits.data(), 'bt_dims'));
        end
        function bt12osc_eval_eq(tc)
            keys = TestRvUnits.keys('evaleq_');
            tc.assertEqual(numel(keys), 6);
            c = smsim.constants();
            for n = 1:numel(keys)
                parts = strsplit(keys{n}, '_');
                aa = 0.1 * str2double(parts{2});
                got = zeros(1, 7);
                for k = 1:7
                    got(k) = smsim.rv_bt12osc_eval_eq(0.01 * 10.0 ^ (0.5 * k), 0.05, 1.0 + aa, -0.3 * aa, 2.0, 0.5, 0.7, 1.5, 0.4, c.TWOPI);
                end
                TestRef.assertClose(tc, got, TestRef.num(TestRvUnits.data(), keys{n}), TestRvUnits.PRINT, 0, keys{n});
            end
        end
        function drms_dex_f(tc)
            keys = TestRvUnits.keys('drms_');
            tc.assertEqual(numel(keys), 1440);
            [ena, wna] = TestRvUnits.tables();
            nnull = 0;
            for i = 1:numel(keys)
                d = TestRef.num(TestRvUnits.data(), keys{i});
                parts = strsplit(keys{i}, '_');
                if str2double(parts{2}) == 1, bt = ena; else, bt = wna; end
                got = 0;
                evalc('got = smsim.rv_drms_dex_f(d(1), d(2), d(3), d(4), bt, -9.99);');
                TestRef.assertClose(tc, got, d(5), TestRvUnits.PRINT, 0, keys{i});
                nnull = nnull + (abs(d(5) + 9.99) < 1e-6);
            end
            tc.assertTrue(nnull > 0 && nnull < numel(keys), 'the grid includes both in-range and ynull results');
        end
        function bt12_td_rv(tc)
            keys = TestRvUnits.keys('tdrv_');
            tc.assertEqual(numel(keys), 144);
            [ena, wna] = TestRvUnits.tables();
            for i = 1:numel(keys)
                d = TestRef.num(TestRvUnits.data(), keys{i});
                parts = strsplit(keys{i}, '_');
                if str2double(parts{2}) == 1, bt = ena; else, bt = wna; end
                got = [0 0];
                evalc(['got = [smsim.rv_bt12_td_rv(d(1), d(2), bt.td_rv_pga, bt, -9.99), ' ...
                    'smsim.rv_bt12_td_rv(d(1), d(2), bt.td_rv_pgv, bt, -9.99)];']);
                TestRef.assertClose(tc, got, d(3:4), TestRvUnits.PRINT, 0, keys{i});
            end
        end
        function trapzd_levels(tc)
            s = 0; got = zeros(1, 7);
            for n = 1:7
                s = smsim.trapzd(@TestRvUnits.fx, 0.0, 2.0, s, n);
                got(n) = s;
            end
            TestRef.assertClose(tc, got, TestRef.num(TestRvUnits.misc(), 'trapzd'), TestRvUnits.PRINT, 0, 'trapzd');
        end
        function midpnt_levels(tc)
            s = 0; got = zeros(1, 6);
            for n = 1:6
                s = smsim.midpnt(@TestRvUnits.fx, 0.1, 2.0, s, n);
                got(n) = s;
            end
            TestRef.assertClose(tc, got, TestRef.num(TestRvUnits.misc(), 'midpnt'), TestRvUnits.PRINT, 0, 'midpnt');
        end
        function qromb(tc)
            got = [smsim.qromb(@TestRvUnits.fx, 0.0, 2.0), smsim.qromb(@TestRvUnits.fx, -1.0, 3.0)];
            TestRef.assertClose(tc, got, TestRef.num(TestRvUnits.misc(), 'qromb'), TestRvUnits.PRINT, 0, 'qromb');
        end
        function qmidpnt_closeout(tc)
            got = [smsim.qmidpnt(@TestRvUnits.fy, 0.1, 2.0), smsim.qmidpnt(@TestRvUnits.fy, 0.5, 4.0)];
            TestRef.assertClose(tc, got, TestRef.num(TestRvUnits.misc(), 'qmidpnt'), TestRvUnits.PRINT, 0, 'qmidpnt');
        end
        function rkck_and_rkqs_steps(tc)
            % One Cash-Karp step and three error-controlled steps (a loose, a tight and an unreachable tolerance, the last
            % one shrinking the step) of a two-equation system. Case 3 (eps = 1e-12) is below the REAL round-off of the
            % error estimate: Fortran shrinks the step until noise passes the test (hdid 3.7e-5), and so does this port.
            F = @single;
            dsys = @(x, y) [y(2), -y(1) - F(0.1) * y(2) + x];
            y0 = F([1.0 -0.5]);
            x = F(0.3);
            dydx = dsys(x, y0);
            [yout, yerr] = smsim.rkck(dsys, y0, dydx, x, 0.4);
            TestRef.assertClose(tc, [yout yerr], TestRef.num(TestRvUnits.misc(), 'rkck'), TestRvUnits.PRINT, 0, 'rkck');
            epss = [1e-2 1e-6 1e-12];
            for k = 1:3
                yscal = abs(y0) + abs(F(0.4) * dydx) + F(1e-30);
                [ynew, xnew, hdid, hnext] = smsim.rkqs(dsys, y0, dydx, x, 0.4, epss(k), yscal);
                want = TestRef.num(TestRvUnits.misc(), sprintf('rkqs_%d', k));
                TestRef.assertClose(tc, [ynew xnew hdid hnext], want([1 2 3 4 5]), TestRvUnits.PRINT, 0, sprintf('rkqs_%d', k));
            end
        end
        function integration_stops(tc, stop_case)
            % The messages and stops of the Numerical Recipes routines against the Fortran screen output (reference/data/stops).
            F = @single;
            inverse = @(x) F(1.0) / F(x);
            switch stop_case
                case 'polint_den0', fn = @() smsim.polint([1.0 2.0 2.0 3.0], [1.0 4.0 4.5 9.0], 2.5);
                case 'qromb_steps', fn = @() smsim.qromb(inverse, 0.0, 1.0);
                case 'qmidpnt_steps', fn = @() smsim.qmidpnt(inverse, 0.0, 1.0);
                case 'odeint_steps', fn = @() smsim.odeint(@(x, y) F(y .* y), 1.0, 0.0, 2.0, 1e-3, 0.1, 0.0);
                case 'odeint_hmin', fn = @() smsim.odeint(@(x, y) F(y .* y), 1.0, 0.0, 2.0, 1e-6, 0.1, 1e-3);
            end
            [~, ME] = TestCloseout.capture(fn);
            tc.assertNotEmpty(ME, 'no stop');
            tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Runtime');
            want = regexp(fileread([TestRef.ref() '/stops/' stop_case '.out']), '\r?\n', 'split');
            want = want(~strncmp(want, 'Note:', 5) & cellfun(@isempty, regexp(want, 'reached the end', 'once')));
            TestCloseout.same_message(tc, regexp(ME.message, '\r?\n', 'split'), want);
        end
    end
end
