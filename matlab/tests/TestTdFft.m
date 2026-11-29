classdef TestTdFft < matlab.unittest.TestCase
    %TESTTDFFT  realft, four1, avgsq_realft, fork and get_npts_for_td_calcs against the original Fortran, as
    %   test_td_fft.py, test_fas_td_fork.py and test_td_npts.py (drivers harness/test_td_fft.for, test_fas_td_fork.for,
    %   test_td_npts.for; data td_fft.bin, fas_td_fork.bin, td_npts_<label>.txt).
    %   Tolerance: none. The port repeats the single operations of the Fortran routines in their order, with the twiddle
    %   recurrence in double, and every result equals the Fortran value bit for bit (measured maximum 0 ulp for
    %   n = 8 ... 131072, four1, realft and fork, both signs). Before the exact port the Python version used 2e-6 of
    %   the peak because the sine of the twiddle recurrence could differ in the last bit.
    properties (Constant)
        NS = [8 16 64 256 1024 8192 131072]
        NS_FORK = [8 16 64 1024 8192 65536]
        MAGS = [3.5 5.0 6.0 7.5]
        DISTS = [1.0 20.0 100.0]
    end
    properties (TestParameter)
        idx = {1, 2, 3, 4, 5, 6, 7}
        idxfork = {1, 2, 3, 4, 5, 6}
        npts_label = {'ena', 'td_box', 'td_box_lowcut', 'td_exp_lowcut', 'td_uniform', 'td_dt01'}
    end
    methods (Test)
        function fft_matches_fortran(tc, idx)
            fid = fopen([TestRef.ref() '/td_fft.bin'], 'r');
            c = onCleanup(@() fclose(fid));
            for k = 1:idx
                n = fread(fid, 1, 'int32');
                a = cell(1, 5);
                for j = 1:5, a{j} = fread(fid, n, 'single'); end
            end
            tc.assertEqual(n, tc.NS(idx));
            x = a{1};
            got = {smsim.realft(x, +1), smsim.realft(a{2}, -1), smsim.four1(x, +1), smsim.four1(x, -1)};
            want = a(2:5);
            what = {'realft +1', 'realft -1', 'four1 +1', 'four1 -1'};
            for k = 1:4
                tc.verifyClass(got{k}, 'single');
                tc.verifyEqual(max(TestRef.ulps(got{k}, want{k})), 0, sprintf('%s n=%d', what{k}, n));
            end
        end
        function realft_convention(tc)
            % isign = +1 gives the conjugate of the usual FFT with the DC and Nyquist values packed in the first two
            % places; the round trip multiplies by n/2.
            n = 1024;
            x = single(sin(0.37 * (1:n)') + cos(1.9 * (1:n)'));
            f = smsim.realft(x, +1);
            ref = conj(fft(double(x)));
            tc.verifyEqual(double(f(1)), real(ref(1)), 'AbsTol', 1e-4);
            tc.verifyEqual(double(f(2)), real(ref(n / 2 + 1)), 'AbsTol', 1e-4);
            sc = max(abs(ref));
            tc.verifyEqual(double(f(3:2:end)), real(ref(2:n / 2)), 'AbsTol', 3e-6 * sc);
            tc.verifyEqual(double(f(4:2:end)), imag(ref(2:n / 2)), 'AbsTol', 3e-6 * sc);
            back = smsim.realft(f, -1);
            tc.verifyEqual(double(back), double(x) * (n / 2), 'AbsTol', 3e-6 * double(max(abs(x))) * n / 2);
        end
        function avgsq_realft_matches_single_loop(tc)
            fid = fopen([TestRef.ref() '/td_fft.bin'], 'r');
            c = onCleanup(@() fclose(fid));
            for k = 1:numel(tc.NS)
                n = fread(fid, 1, 'int32');
                a = cell(1, 5);
                for j = 1:5, a{j} = fread(fid, n, 'single'); end
            end
            fwd = a{2};
            s = single(0);
            for j = 2:n / 2, s = s + fwd(2 * j - 1)^2 + fwd(2 * j)^2; end
            want = s / single(n / 2 - 1);
            tc.verifyEqual(smsim.avgsq_realft(fwd), want);
        end
        function fork_matches_fortran(tc, idxfork)
            fid = fopen([TestRef.ref() '/fas_td_fork.bin'], 'r');
            c = onCleanup(@() fclose(fid));
            for k = 1:idxfork
                n = fread(fid, 1, 'int32');
                a = cell(1, 3);
                for j = 1:3
                    raw = fread(fid, 2 * n, 'single');
                    a{j} = complex(raw(1:2:end), raw(2:2:end));
                end
            end
            tc.assertEqual(n, tc.NS_FORK(idxfork));
            x = a{1};
            gm = smsim.fork(x, -1.0);
            gp = smsim.fork(x, +1.0);
            tc.verifyClass(gm, 'single');
            tc.verifyTrue(~isreal(gm));
            tc.verifyEqual(max(TestRef.ulps(real(gm), real(a{2}))) + max(TestRef.ulps(imag(gm), imag(a{2}))), 0, sprintf('signi -1 n=%d', n));
            tc.verifyEqual(max(TestRef.ulps(real(gp), real(a{3}))) + max(TestRef.ulps(imag(gp), imag(a{3}))), 0, sprintf('signi +1 n=%d', n));
        end
        function fork_is_scaled_dft(tc)
            for n = [8 1024]
                y = single(sin((1:n)' * 0.7) + 0.3 * cos((1:n)' * 2.9));
                got = smsim.fork(complex(y, zeros(n, 1, 'single')), -1.0);
                want = fft(double(y)) / sqrt(n);
                tc.verifyEqual(abs(double(got)), abs(want), 'AbsTol', 1e-5, 'RelTol', 1e-4);
            end
        end
        function npts(tc, npts_label)
            cases = TdCmp.splitlines(TdCmp.read([TestRef.harness() '/test_td_npts.cases']));
            loc = '';
            for i = 1:numel(cases)
                t = strsplit(strtrim(cases{i}));
                if strcmp(t{1}, npts_label), loc = t{2}; end
            end
            tc.assertNotEmpty(loc);
            parts = strsplit(loc, ':');
            p = smsim.read_params([TestRef.ref() '/' parts{2}], true);
            d = TestRef.read_name_values([TestRef.ref() '/td_npts_' npts_label '.txt']);
            for im = 1:numel(tc.MAGS)
                for ir = 1:numel(tc.DISTS)
                    v = TestRef.num(d, sprintf('npts_%d_%d', im, ir));
                    run = smsim.setup_run(p, tc.MAGS(im), tc.DISTS(ir), 'rrup', 0);
                    g = smsim.get_npts_for_td_calcs(p, run);
                    tag = sprintf('%s M%g R%g', npts_label, tc.MAGS(im), tc.DISTS(ir));
                    tc.verifyEqual([g.nstart g.nstop g.npw2 g.ntaper], [v(1) v(2) v(3) v(5)], tag);
                    TestRef.assertClose(tc, [g.te run.rmod g.dursource g.durpath g.durex g.tshift], v([4 6 7 8 9 10]), 1e-5, 0, tag);
                end
            end
        end
    end
end
