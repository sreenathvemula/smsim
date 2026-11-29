classdef TestFastCloseout < matlab.unittest.TestCase
    %TESTFASTCLOSEOUT  Time-domain pieces that the exact MATLAB tests did not cover, against the gfortran driver
    %   reference/harness/test_closeout.for (reference/data/closeout_*.txt, closeout_smc_eq_*.smc), as the matching parts of
    %   python/tests/test_closeout.py, test_smc_rng_extra.py and test_clock_seed.py (the clock-seed part is TestFastClockSeed):
    %   * trapezoidal_integration (smsim.trapezoidal_integration, the integral of acc2vd) against the Fortran values, rtol 1e-6
    %   * SMCWrite with earthquake and station coordinates (the distaz branch, real_head(17)): the standard and the HIGH-precision
    %     file equal the Fortran file line by line, and the headers after the write agree (rtol 1e-6)
    %   * SMCRead with eight skip and length combinations (all, a window, headers only, a length beyond the end, a window that
    %     rounds in the middle of a sample, the HIGH format): headers, the series values (rtol 1e-6) and the text lines
    %   * ran1 and gasdev for seeds of the size of a clock count (large negative integers, including the largest), for smsim.Rng
    %     and smsim.fast.GaussStream: ran1 values equal, gasdev values rtol 3e-7 (the logf of the Windows runtime; the stream
    %     uses a double logarithm rounded to single, which differs by up to 2 ulp = 2.4e-7).
    %   Measured maxima are in the log lines.
    properties (Constant)
        COMM = {'|'; '| comment two'; '|'}
    end
    properties (TestParameter)
        smc_case = {1, 2}
        read_case = {1, 2, 3, 4, 5, 6, 7, 8}
        clock_case = {1, 2, 3, 4}
    end
    methods (Static)
        function d = lines_of(name)
            d = containers.Map('KeyType', 'char', 'ValueType', 'any');
            ln = FastRef.splitlines(FastRef.read([FastRef.ref() '/closeout_' name '.txt']));
            for i = 1:numel(ln)
                k = find(ln{i} == ' ', 1);
                d(ln{i}(1:k - 1)) = ln{i}(k + 1:end);
            end
        end
        function v = numbers(text)
            v = sscanf(strrep(text, 'D', 'E'), '%f').';
        end
        function y = series()
            i = single((1:40).');
            y = single(0.013) * i - single(0.2) + single(0.05) * single(mod(i, 5));
            y(7) = single(3.0e-10);
            y(30) = single(-0.9);
        end
    end
    methods (Test)
        function trapezoidal_integration(tc)
            i = single((1:30).');
            a = single(0.013) * i - single(0.2) + single(0.05) * single(mod(i, 5));
            got = double(smsim.trapezoidal_integration(a, 0.01, 0.5));
            d = TestFastCloseout.lines_of('misc');
            want = TestFastCloseout.numbers(d('trapezoidal_integration')).';
            tc.assertEqual(numel(got), numel(want));
            err = abs(got - want) - 1e-9 - 1e-6 * abs(want);
            tc.log(1, sprintf('MEASURED trapezoidal_integration: relative %.3g (largest absolute %.3g)', ...
                max(abs(got - want) ./ abs(want)), max(abs(got - want))));
            tc.verifyLessThanOrEqual(max(err), 0);
            % the integral of a constant and of a ramp (closed forms) and the length 1 and 2 cases
            tc.verifyEqual(double(smsim.trapezoidal_integration(single([2 2 2 2]), 0.5, 1)), [1; 2; 3; 4]);
            tc.verifyEqual(double(smsim.trapezoidal_integration(single([0 1 2 3]), 1, 0)), [0; 0.5; 2; 4.5]);
            tc.verifyEqual(double(smsim.trapezoidal_integration(single(7), 0.1, 3)), 3);
        end
        function smc_write_with_coordinates_equals_fortran(tc, smc_case)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            [ch, ih, rh] = smsim.default_heads();
            ih(16) = 3; ih(17) = 40;
            rh(2) = 100; rh(3) = 34; rh(4) = -118; rh(11) = 34.5; rh(12) = -117.5;
            if smc_case == 1, precision = 'standard'; itype = 1; tag = 'std'; else, precision = 'HIGH'; itype = 3; tag = 'high'; end
            out = fullfile(tmp, sprintf('eq_%d.smc', smc_case));
            screen = '';
            screen = evalc('[~, ih2, rh2] = smsim.smc_write(out, TestFastCloseout.series(), ch, itype, ih, rh, TestFastCloseout.COMM, precision);');
            got = FastRef.splitlines(FastRef.read(out));
            want = FastRef.splitlines(FastRef.read([FastRef.ref() '/closeout_smc_eq_' tag '.smc']));
            tc.assertEqual(numel(got), numel(want));
            bad = find(~strcmp(got(:), want(:)), 3);
            tc.verifyEmpty(bad, sprintf('first differing lines %s', mat2str(bad)));
            sc = strsplit(strtrim(screen));
            ref_screen = FastRef.splitlines(FastRef.read([FastRef.ref() '/closeout_smc_screen.txt']));
            rs = strsplit(strtrim(ref_screen{smc_case}));
            tc.verifyEqual(sc(1:6), rs(1:6));
            tc.verifyTrue(startsWith(strtrim(screen), 'nu_out, Output file name ='));
            d = TestFastCloseout.lines_of('smc');
            v = TestFastCloseout.numbers(d(sprintf('headers_after_write_%d', smc_case)));
            gotv = [rh2(17), rh2(29), rh2(30), rh2(31), rh2(32), ih2(47)];
            e = max(abs(double(gotv) - v) ./ abs(v));
            tc.log(1, sprintf('MEASURED smc_write %s: file lines equal, headers after the write %.3g', tag, e));
            tc.verifyLessThan(e, 1e-6);
            tc.verifyGreaterThan(rh2(17), 70); tc.verifyLessThan(rh2(17), 75);   % epicentral distance in km, from distaz
        end
        function fast_smc_write_equals_exact(tc)
            % smsim.fast.smc_write (sprintf for the data) writes the same file as smsim.smc_write (td_fortran_es per value): series of
            % 1003 and 1008 samples with values from 1e-12 to 1e8 of both signs, zeros and the HIGH format (which uses the exact code)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            rs = RandStream('mt19937ar', 'Seed', 3);
            for n = [1003 1008 7]
                y = single((rs.rand(n, 1) - 0.5) .* 10 .^ (rs.rand(n, 1) * 20 - 12));
                y(3) = 0; y(5) = single(1e-9); y(6) = single(-1e-9); y(8) = single(9.99995e-9); y(2) = single(-0.5e-8);
                [ch, ih, rh] = smsim.default_heads();
                ih(16) = 2; ih(17) = n; rh(2) = 100;
                for precision = {'standard', 'HIGH'}
                    a = fullfile(tmp, 'exact.smc'); b = fullfile(tmp, 'fast.smc');
                    evalc('smsim.smc_write(a, y, ch, 1, ih, rh, {''|''; ''| c''}, precision{1});');
                    evalc('smsim.fast.smc_write(b, y, ch, 1, ih, rh, {''|''; ''| c''}, precision{1});');
                    tc.verifyEqual(FastRef.read(b), FastRef.read(a), sprintf('n = %d, %s', n, precision{1}));
                end
            end
            % a series with a value of 1e9 or more or a NaN goes to the exact code
            y = single([1 2 3 4 5 6 7 8 9 1e10]).';
            [ch, ih, rh] = smsim.default_heads(); ih(16) = 0; ih(17) = 10; rh(2) = 100;
            evalc('smsim.smc_write(a, y, ch, 1, ih, rh, {}, ''standard'');');
            evalc('smsim.fast.smc_write(b, y, ch, 1, ih, rh, {}, ''standard'');');
            tc.verifyEqual(FastRef.read(b), FastRef.read(a));
        end
        function smc_read_windows_equal_fortran(tc, read_case)
            specs = {{'std', 0.0, -1.0}, {'std', 0.05, 0.10}, {'std', 0.0, 0.0}, {'std', 0.1, 10.0}, {'std', 0.255, 0.105}, ...
                {'high', 0.05, 0.10}, {'high', 0.0, 1.0}, {'high', 0.38, -1.0}};
            s = specs{read_case};
            [y, ch, ih, rh, comments] = smsim.smc_read([FastRef.ref() '/closeout_smc_eq_' s{1} '.smc'], s{2}, s{3});
            d = TestFastCloseout.lines_of('smc');
            heads = TestFastCloseout.numbers(d(sprintf('smcread_heads_%d', read_case)));
            gotv = [ih(16), ih(17), ih(47), rh(2), rh(17), rh(29), rh(30)];
            tc.verifyEqual(double(gotv), heads, 'RelTol', 1e-6);
            want_y = TestFastCloseout.numbers(d(sprintf('smcread_y_%d', read_case)));
            n = ih(17);
            tc.assertEqual(numel(y), n);
            tc.verifyEqual(double(y(:)).', want_y(1:n), 'RelTol', 1e-6, 'AbsTol', 1e-12);
            nskip = floor(abs(single(s{2}) * single(100)) + 0.5);
            tc.verifyTrue(all(want_y(n + nskip + 1:end) == -777));   % beyond the values it read, Fortran leaves the array alone
            tc.verifyEqual(ch{7}(34:50), d(sprintf('smcread_text7_%d', read_case)));
            tc.verifyEqual(comments{2}(1:13), d(sprintf('smcread_comment2_%d', read_case)));
            tc.log(1, sprintf('MEASURED smc_read case %d: %d samples, series relative %.3g', read_case, n, ...
                max(abs(double(y(:)).' - want_y(1:n)) ./ max(abs(want_y(1:n)), 1e-12))));
        end
        function generators_for_clock_sized_seeds(tc, clock_case)
            seeds = [-1234567890 -2147483647 -5 -987654321];
            iseed = seeds(clock_case);
            d = TestFastCloseout.lines_of('rngclock');
            want_u = single(TestFastCloseout.numbers(d(sprintf('ran1_%d', clock_case))));
            want_g = single(TestFastCloseout.numbers(d(sprintf('gasdev_%d', clock_case))));
            tc.verifyEqual(smsim.Rng(iseed).ran1_array(30).', want_u);
            tc.verifyEqual(smsim.fast.GaussStream(iseed).uniform(30).', want_u);
            gr = smsim.Rng(iseed).gasdev_array(30).';
            gf = smsim.fast.GaussStream(iseed).gasdev(30).';
            er = max(abs(double(gr) ./ double(want_g) - 1)); ef = max(abs(double(gf) ./ double(want_g) - 1));
            tc.log(1, sprintf('MEASURED seed %d: Rng gasdev %.3g, GaussStream gasdev %.3g (relative to gfortran)', iseed, er, ef));
            tc.verifyLessThan(er, 3e-7);
            tc.verifyLessThan(ef, 3e-7);
        end
        function clock_seed_is_a_negative_count(tc)
            for count = [1 123456789 2147483646]
                tc.verifyEqual(smsim.iseed_from_seed(-999, count), -count);
            end
            s = smsim.iseed_from_seed(-999);
            tc.verifyGreaterThanOrEqual(s, -2147483647);
            tc.verifyLessThan(s, 0);
        end
    end
end
