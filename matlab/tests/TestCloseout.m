classdef TestCloseout < matlab.unittest.TestCase
    %TESTCLOSEOUT  Small routines, Fortran side effects and STOP messages of the core routines against the original
    %   Fortran, as test_closeout.py and test_stops.py (drivers harness/test_closeout.for and test_stops.for, built by
    %   build_closeout.sh into reference/data/closeout_*.txt and reference/data/stops/<case>.out). Covers spinsf,
    %   BJFV1V2F, cubic, mean, sort and sort2 (equal keys in Fortran quicksort order), the error subroutine, the SAVE
    %   cache of q, stress with no CASE, the COMMON overwrite of gsprd_freq, the commented-out WWSSN-SP branch of
    %   spect_amp, SMSIMFAS, gsprd_optimal_stafford, gsprd_pwr_dmb, delta_gma_nov2011 and the stops of spect_scale,
    %   spect_shape, high_cut_filter, rmod_calc, h4rjb2rrup_f, gsprd_freq and error.
    %   Tolerances as in the Python tests: relative 1e-5 (the Fortran values are single and the port keeps double
    %   results for some factors); sort and sort2 exact.
    properties (Constant)
        RTOL = 1e-5
        FREQS = [0.05 0.1 0.3 0.75 1.0 1.7 3.0 5.0 10.0 20.0]
        SPIN_SETS = [1.0 0.75 0.0 0.49 1.0; 1.2 0.8 0.1 0.6 0.9; 1.0 1.0 0.5 0.3 0.7; 0.8 0.75 0.0 0.1 2.0; 1.0 0.75 0.25 0.49 1.0]
        PERS = [0.0 0.05 0.1 0.3 1.0 2.0 5.0]
        VV = [760.0 300.0; 300.0 760.0; 0.0 500.0; 500.0 0.0; 400.0 400.0]
        FR_Q = [0.0 0.05 0.5 1.0 1.5 3.0 9.0 40.0]
    end
    properties (TestParameter)
        k5 = {1, 2, 3, 4, 5}
        n3 = {1, 2, 3}
        opt12 = {1, 2}
        stop_case = {'numsource_scale', 'numsource_shape', 'source12_lowstress', 'hcut_bad', 'rmod_nlines', 'rmod_iflag', ...
            'h4_case', 'gsprd0', 'gsprd8', 'error'}
    end
    methods (Static)
        function rows = read_lines(name)
            txt = fileread([TestRef.ref() '/closeout_' name '.txt']);
            ln = regexp(txt, '\r?\n', 'split');
            rows = struct('key', {}, 'v', {});
            for i = 1:numel(ln)
                t = strtrim(ln{i});
                if isempty(t), continue, end
                sp = find(isspace(t), 1);
                rows(end+1) = struct('key', t(1:sp - 1), 'v', sscanf(t(sp:end), '%f')'); %#ok<AGROW>
            end
        end
        function v = get(name, key)
            rows = TestCloseout.read_lines(name);
            idx = find(strcmp({rows.key}, key), 1, 'last');
            v = rows(idx).v;
        end
        function p = variant(name)
            p = smsim.read_params([TestRef.ref() '/variants/co_' name '.params'], true);
        end
        function p = ena()
            p = smsim.read_params([TestRef.smsim() '/run_ena/ena.params'], true);
        end
        function [out, ME] = capture(fn)
            ME = [];
            out = '';
            try
                out = evalc('fn()');
            catch ME
            end
        end
        function same_message(tc, got, want)
            got = got(~cellfun(@isempty, strtrim(got))); want = want(~cellfun(@isempty, strtrim(want)));
            tc.assertEqual(numel(got), numel(want), sprintf('message lines:\n%s\n---\n%s', strjoin(got, newline), strjoin(want, newline)));
            for i = 1:numel(got)
                ta = strsplit(strtrim(got{i})); tb = strsplit(strtrim(want{i}));
                tc.assertEqual(numel(ta), numel(tb), sprintf('\nMATLAB : %s\nFortran: %s', got{i}, want{i}));
                for j = 1:numel(ta)
                    if strcmp(ta{j}, tb{j}), continue, end
                    x = str2double(ta{j}); y = str2double(tb{j});
                    tc.verifyTrue(~isnan(x) && ~isnan(y) && abs(x - y) <= 1e-5 * abs(y), sprintf('\nMATLAB : %s\nFortran: %s', got{i}, want{i}));
                end
            end
        end
    end
    methods (Test)
        function spinsf(tc, k5)
            got = arrayfun(@(f) smsim.spinsf(f, TestCloseout.SPIN_SETS(k5, 1), TestCloseout.SPIN_SETS(k5, 2), TestCloseout.SPIN_SETS(k5, 3), ...
                TestCloseout.SPIN_SETS(k5, 4), TestCloseout.SPIN_SETS(k5, 5)), TestCloseout.FREQS);
            TestRef.assertClose(tc, got, TestCloseout.get('misc', sprintf('spinsf_%d', k5)), tc.RTOL, 0, 'spinsf');
        end
        function cubic(tc)
            got = arrayfun(@(p) smsim.cubic(max(p, 0.1)), TestCloseout.PERS);
            TestRef.assertClose(tc, got, TestCloseout.get('misc', 'cubic'), tc.RTOL, 1e-6, 'cubic');
        end
        function bjfv1v2f(tc, k5)
            got = arrayfun(@(p) smsim.bjfv1v2f(p, TestCloseout.VV(k5, 1), TestCloseout.VV(k5, 2)), TestCloseout.PERS);
            TestRef.assertClose(tc, got, TestCloseout.get('misc', sprintf('bjfv1v2f_%d', k5)), tc.RTOL, 0, 'bjfv1v2f');
        end
        function mean_(tc)
            i = 1:12;
            a = single(0.37 * i .^ 1.5 - 2.0 * mod(i, 3));
            got = [smsim.mean(a, 1, 12), smsim.mean(a, 3, 9), smsim.mean(a, 5, 5)];
            TestRef.assertClose(tc, got, TestCloseout.get('misc', 'mean'), tc.RTOL, 0, 'mean');
        end
        function sort_and_sort2_with_equal_keys(tc, n3)
            n = n3;
            nn = 10 * n + 11 * (n - 1);
            i = 1:nn;
            a = single(mod(i * 37 + 11, 9) + 0.5 * mod(i, 2) * (n - 1));
            b = single(i);
            [sa, sb] = smsim.sort2(a, b);
            tc.verifyEqual(double(sa(:))', TestCloseout.get('misc', sprintf('sort2_arr_%d', n)));
            tc.verifyEqual(double(sb(:))', TestCloseout.get('misc', sprintf('sort2_brr_%d', n)));
            tc.verifyEqual(double(smsim.sort(a)), TestCloseout.get('misc', sprintf('sort_%d', n)));
        end
        function error_prints_and_stops(tc)
            try
                out = evalc('smsim.error(''some text'')');
                tc.verifyFail('no stop');
            catch ME
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Runtime');
                tc.verifyEqual(ME.message, ' some text');
            end
            tc.verifyEqual(exist('out', 'var'), 0);
        end
        function q_save_cache_across_params_files(tc)
            p1 = TestCloseout.ena();
            p2 = TestCloseout.variant('q_transition');
            cache = smsim.QCache();
            TestRef.assertClose(tc, smsim.q(TestCloseout.FR_Q, p1, 5.0, cache), TestCloseout.get('q', 'q_first_file'), tc.RTOL, 0, 'q first file');
            got2 = smsim.q(TestCloseout.FR_Q, p2, 5.0, cache);
            TestRef.assertClose(tc, got2, TestCloseout.get('q', 'q_second_file'), tc.RTOL, 0, 'q second file');
            % without the cache the transition is recomputed for the second file: a different Q between ft1 and ft2
            tc.verifyFalse(all(abs(smsim.q(TestCloseout.FR_Q, p2, 5.0) - got2) <= 1e-3 * abs(got2)));
        end
        function q_first_call_with_only_f_zero_does_not_set_the_cache(tc)
            p1 = TestCloseout.ena();
            cache = smsim.QCache();
            smsim.q(0.0, p1, 5.0, cache);
            tc.verifyFalse(cache.done);
            smsim.q(2.0, p1, 5.0, cache);
            tc.verifyTrue(cache.done);
        end
        function stress_without_branch_keeps_previous_value(tc)
            p1 = TestCloseout.ena();
            p2 = TestCloseout.variant('stress5');
            sc = smsim.spect_scale(p1, 5.0);
            TestRef.assertClose(tc, [sc.stress sc.fa sc.fb sc.am0], TestCloseout.get('stress', 'valid'), tc.RTOL, 0, 'valid');
            rows = TestCloseout.read_lines('stress');
            rows = rows(strcmp({rows.key}, 'nobranch'));
            for im = 1:numel(rows)
                s2 = smsim.spect_scale(p2, 4.0 + im, sc.stress);
                TestRef.assertClose(tc, [s2.stress s2.fa s2.fb s2.am0], rows(im).v(1:4), tc.RTOL, 0, 'no branch');
            end
            fr = TestCloseout.read_lines('stressfresh');
            fr = fr(strcmp({fr.key}, 'nobranch'));
            for im = 1:numel(fr)
                s2 = smsim.spect_scale(p2, 4.0 + im);
                TestRef.assertClose(tc, [s2.stress s2.fa s2.fb], fr(im).v(1:3), tc.RTOL, 0, 'fresh');
                tc.verifyTrue(s2.stress == 0.0 && s2.fa == 0.0);
            end
        end
        function gsprd_freq_overwrites_common(tc, opt12)
            p = smsim.read_params(sprintf('%s/variants/co_gsprd%d_rref2.params', TestRef.ref(), opt12), true);
            rows = TestCloseout.read_lines(sprintf('gsprd%d', opt12));
            tc.assertEqual(numel(rows), 3);
            for im = 1:3
                run = smsim.setup_run(p, 4.0 + im, 20.0, 'rrup', 0.0);
                got = [run.gs.const, run.gs.freq_indep_factor, run.params.r_ref, run.params.r1_dmb_gsprd, smsim.spect_amp(1.0, run)];
                run = smsim.gsprd_freq_side_effects(run);   % spect_amp does this to COMMON in Fortran
                got = [got, smsim.spect_amp(5.0, run), run.params.r_ref, run.params.r1_dmb_gsprd]; %#ok<AGROW>
                TestRef.assertClose(tc, got, rows(im).v, tc.RTOL, 0, sprintf('gsprd%d im %d', opt12, im));
                p = run.params;   % the overwrite stays in COMMON for the next magnitude
            end
            if opt12 == 2, tc.verifyEqual(p.r_ref, 1.0); end   % the params file said 2.0
        end
        function iaorins5_wwssn_sp_branch(tc)
            p = TestCloseout.ena();
            run = smsim.setup_run(p, 6.0, 20.0, 'rrup', 0.0, 'iaorins', 1, 'idva', 2);
            shipped = TestCloseout.read_lines('iaorins5_as_shipped');
            spin = TestCloseout.read_lines('iaorins5_spinsf');
            run5 = smsim.setup_run(p, 6.0, 20.0, 'rrup', 0.0, 'iaorins', 5, 'idva', 2);
            f = TestCloseout.FREQS;
            sh = @(rows, key) rows(strcmp({rows.key}, key)).v;
            TestRef.assertClose(tc, smsim.spect_amp(f, run), sh(shipped, 'amp_iaorins_1'), tc.RTOL, 0, 'iaorins 1');
            TestRef.assertClose(tc, smsim.spect_amp(f, run5), sh(shipped, 'amp_iaorins_5'), tc.RTOL, 0, 'iaorins 5 as shipped (h = 1)');
            TestRef.assertClose(tc, smsim.spect_amp(f, run5, true), sh(spin, 'amp_iaorins_5'), tc.RTOL, 0, 'iaorins 5 spinsf branch');
            TestRef.assertClose(tc, smsim.spect_amp(f, run), sh(spin, 'amp_iaorins_1'), tc.RTOL, 0, 'iaorins 1 (spinsf run)');
        end
        function smsimfas(tc)
            p = TestCloseout.ena();
            fr = 0.1 * 1.8 .^ (0:11);
            for im = 1:2
                run = smsim.setup_run(p, 4.5 + 2.0 * (im - 1), 15.0 + 60.0 * (im - 1), 'rrup', 0.0, 'iaorins', 1, 'idva', 2);
                TestRef.assertClose(tc, smsim.smsimfas(fr, run), TestCloseout.get('smsimfas', sprintf('smsimfas_%d', im)), tc.RTOL, 0, 'smsimfas');
            end
        end
        function gsprd_optimal_stafford_pwr_dmb_and_delta_gma_nov2011_direct(tc)
            k = 1:6;
            got = arrayfun(@(k) smsim.gsprd_optimal_stafford(5.0 * k ^ 2, 4.0 * k ^ 2, 1.0, -1.16, 50.0, -0.5), k);
            TestRef.assertClose(tc, got, TestCloseout.get('misc', 'gsprd_optimal_stafford'), tc.RTOL, 0, 'gsprd_optimal_stafford');
            f = TestCloseout.FREQS;
            got = [smsim.gsprd_pwr_dmb(f, 30.0, 40.0, -1.0, -1.5, -0.5, 1.0, 4.0), smsim.gsprd_pwr_dmb(f, 60.0, 40.0, -1.0, -1.5, -0.5, 1.0, 4.0)];
            TestRef.assertClose(tc, got, TestCloseout.get('misc', 'gsprd_pwr_dmb'), tc.RTOL, 0, 'gsprd_pwr_dmb');
            got = [smsim.delta_gma_nov2011(f, 10.0), smsim.delta_gma_nov2011(f, 80.0)];
            TestRef.assertClose(tc, got, TestCloseout.get('misc', 'delta_gma_nov2011'), tc.RTOL, 1e-7, 'delta_gma_nov2011');
        end
        % ---- STOP statements and their messages (test_stops.py) --------------------------------------------------
        function stop_messages(tc, stop_case)
            p = TestCloseout.ena();
            switch stop_case
                case 'numsource_scale', fn = @() smsim.spect_scale(TestCloseout.variant('numsource99'), 5.0); id = 'smsim:FortranStop:Value';
                case 'numsource_shape'
                    sc = struct('amag', 5.0, 'am0', 1e23, 'stress', 1.0, 'fa', 1.0, 'fb', 1.0, 'am0b_m0', 0.0, 'numsource', 99, ...
                        'pf_a', 2.0, 'pd_a', 1.0, 'pf_b', 0.0, 'pd_b', 0.0);
                    fn = @() smsim.spect_shape(1.0, sc); id = 'smsim:FortranStop:Value';
                case 'source12_lowstress', fn = @() smsim.spect_scale(TestCloseout.variant('src12_lowstress'), 5.0); id = 'smsim:FortranStop:Value';
                case 'hcut_bad', p.itype_hcfilt = 5; fn = @() smsim.high_cut_filter(30.0, p); id = 'smsim:FortranStop:Value';
                case 'rmod_nlines', p.nlines_f_ff = 7; fn = @() smsim.rmod_calc(20.0, 5.0, p); id = 'smsim:FortranStop:Value';
                case 'rmod_iflag', p.iflag_f_ff = 5; fn = @() smsim.rmod_calc(20.0, 5.0, p); id = 'smsim:FortranStop:Value';
                case 'h4_case', fn = @() smsim.h4rjb2rrup_f(10.0, 6.0, 9, 1.0, 3.75, 8.0, 7.5, 0.0, 0.0, -1.7, 0.3); id = 'smsim:FortranStop:Value';
                case 'gsprd0', fn = @() smsim.gsprd_freq(1.0, 20.0, 1.0, 0, 10.0, 0.0, 0.0, 0.0, 1.0, 4.0); id = 'smsim:FortranStop:Value';
                case 'gsprd8', fn = @() smsim.gsprd_freq(1.0, 20.0, 1.0, 8, 10.0, 0.0, 0.0, 0.0, 1.0, 4.0); id = 'smsim:FortranStop:Value';
                case 'error', fn = @() smsim.error(' a message passed to error'); id = 'smsim:FortranStop:Runtime';
            end
            [~, ME] = TestCloseout.capture(fn);
            tc.assertNotEmpty(ME, 'no stop');
            tc.verifyEqual(ME.identifier, id);
            want = regexp(fileread([TestRef.ref() '/stops/' stop_case '.out']), '\r?\n', 'split');
            want = want(~strncmp(want, 'Note:', 5) & cellfun(@isempty, regexp(want, 'reached the end', 'once')));
            TestCloseout.same_message(tc, regexp(ME.message, '\r?\n', 'split'), want);
        end
    end
end
