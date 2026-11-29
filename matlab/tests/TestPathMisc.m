classdef TestPathMisc < matlab.unittest.TestCase
    %TESTPATHMISC  Small routines against the Fortran originals (reference/harness/test_path_misc.for), as
    %   test_path_misc.py. Relative tolerance 1e-5 as in the Python test (the Fortran values are single).
    properties (Constant)
        RTOL = 1e-5
    end
    methods (Static)
        function d = data()
            persistent D
            if isempty(D), D = TestRef.read_name_values([TestRef.ref() '/path_misc.txt']); end
            d = D;
        end
    end
    methods (Test)
        function h4rjb2rrup_f(tc)
            D = TestPathMisc.data();
            mags = TestRef.num(D, 'mags');
            for icase = 0:2
                for imech = 1:2
                    mech = [1.0 3.0];
                    got = arrayfun(@(m) smsim.h4rjb2rrup_f(10.0, m, icase, mech(imech), 3.75, 8.0, 7.5, 0.0, 0.0, -1.706666667, 0.303407407), mags);
                    TestRef.assertClose(tc, got, TestRef.num(D, sprintf('h4_%d%d', icase, imech)), tc.RTOL, 1e-6, 'h4rjb2rrup_f');
                end
            end
        end
        function h4rjb2rrup_f_bad_case(tc)
            tc.verifyError(@() evalc('smsim.h4rjb2rrup_f(10.0, 6.0, 3, 1.0, 3.75, 8.0, 7.5, 0.0, 0.0, 0.0, 0.0)'), 'smsim:FortranStop:Value');
        end
        function locate(tc)
            D = TestPathMisc.data();
            xx = TestRef.num(D, 'xx'); xs = TestRef.num(D, 'xs');
            got = arrayfun(@(x) smsim.locate(xx, x), xs);
            tc.verifyEqual(got, TestRef.num(D, 'locate'));   % Fortran j is 1-based and so is ours
            tc.verifyEqual(smsim.locate(xx, xs), TestRef.num(D, 'locate'));
        end
        function harmoscf(tc)
            D = TestPathMisc.data();
            f = TestRef.num(D, 'freqs');
            for idva = 0:2
                TestRef.assertClose(tc, smsim.harmoscf(f, 1.3, 0.05, idva), TestRef.num(D, sprintf('harmoscf_%d', idva)), tc.RTOL, 0, sprintf('harmoscf %d', idva));
            end
        end
        function poles_zeros_response(tc)
            D = TestPathMisc.data();
            sp = [complex(-5.41925, -5.68479); complex(-5.41925, +5.68479)];
            f = TestRef.num(D, 'freqs');
            for idva = 0:2
                [amp, phase] = smsim.poles_zeros_response(f, 2.5, 2, sp, idva);
                TestRef.assertClose(tc, amp, TestRef.num(D, sprintf('pz_amp_%d', idva)), tc.RTOL, 0, 'pz amp');
                TestRef.assertClose(tc, phase, TestRef.num(D, sprintf('pz_phase_%d', idva)), tc.RTOL, 1e-6, 'pz phase');
            end
        end
        function gsprd_variants(tc)
            D = TestPathMisc.data();
            rlow = [1.0 10.0 70.0]; a_s = [-1.0 0.0 -0.5]; b_s = [0.1 0.05 0.0]; m_s = [6.0 6.0 6.0];
            rr = TestRef.num(D, 'rr');
            mags = TestRef.num(D, 'mags');
            n = numel(rr);
            for im = 1:numel(mags)
                m = mags(im);
                ref = TestRef.num(D, sprintf('gsprd_%d', im));
                fn = arrayfun(@(r) smsim.gsprd_func(r, 1.0, rlow, a_s, b_s, m_s, m), rr);
                sub = zeros(n, 2);
                for i = 1:n, [sub(i, 1), sub(i, 2)] = smsim.gsprd_sub(rr(i), 1.0, rlow, a_s, b_s, m_s, m); end
                gen = arrayfun(@(r) smsim.gsprd_generalized_stafford(r, 1.0, -1.16, 50.0, -0.5, 2.0), rr);
                TestRef.assertClose(tc, fn, ref(1:n), tc.RTOL, 0, 'gsprd_func');
                TestRef.assertClose(tc, sub(:, 2), ref(n + 1:2 * n), tc.RTOL, 0, 'gsprd_sub gsprd');
                TestRef.assertClose(tc, sub(:, 1), ref(2 * n + 1:3 * n), tc.RTOL, 1e-7, 'gsprd_sub slope');
                TestRef.assertClose(tc, gen, ref(3 * n + 1:4 * n), tc.RTOL, 0, 'gsprd_generalized_stafford');
            end
        end
    end
end
