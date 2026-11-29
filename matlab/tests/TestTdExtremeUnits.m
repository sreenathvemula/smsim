classdef TestTdExtremeUnits < matlab.unittest.TestCase
    %TESTTDEXTREMEUNITS  Extreme-input parity of the time-domain routines with the original Fortran, as the TD parts of
    %   test_extreme_units.py (acc_ts), test_extreme_units_coord.py (get_npw2, rs_calc) and test_ats_grid_extreme.py.
    %   The Fortran results are reference/data/extreme/units.json (written by harness/extreme/extreme_units_td.for for the cases
    %   of harness/extreme/units_cases.tsv, kinds acc, npw2 and rs) and reference/data/extreme/a_ts_grid/<case>.txt.
    %   acc: one case per extreme value of a params file (dt, tshift, dur_fctr, seed, window, noise type, source, path and site
    %   parameters) or of M and R. The Fortran driver prints the grid (nstart, nstop, npw2, te, ntaper, dursource, durpath),
    %   the sum, sum of squares, maximum and minimum of the series and 32 samples. Cases in which Fortran writes outside
    %   work(1:npw2) (the output has a UB marker) are not compared, as in Python. A Fortran STOP in get_npts_for_td_calcs
    %   (durex < dt or tw < dt) must be a smsim:FortranStop:Value with the same message words.
    %   grid: for M 10, R 1, dt 1e-4 Fortran has nmotion = 5365087, nstop = 5415088 and te = 536.508728. A port that kept fa in
    %   double gets one sample more; here the grid and the source scaling must equal the Fortran REAL values (the same
    %   cases as test_ats_grid_extreme.py).
    %   Tolerances. The series is the Fortran series bit for bit (TestTdStages), so the maximum, the minimum and the 32 samples
    %   are compared as single values; the grid values with the ten printed digits (rtol 1e-9); the sum and the sum of squares
    %   (the Fortran driver accumulates them in its own precision) with the Python tolerances 1e-3 relative plus an absolute
    %   term. get_npw2 equal; rs_calc (the loops run in double like Fortran) equal to the ten printed digits (rtol 1e-9).
    properties (Constant)
        HARNESS = [TestRef.harness() '/extreme']
        DATA = [TestRef.ref() '/extreme']
        FLOOR = 3e-45
        GRID_CASES = {'mag_m1_dt1e-4_r1', 'mag_0_dt1e-4_r1', 'mag_9p5_dt1e-4_r1', 'mag_10_dt1e-4_r1'}
        GRID_MAG = [-1.0 0.0 9.5 10.0]
    end
    properties (TestParameter)
        acc_case = TestTdExtremeUnits.case_ids('acc')
        npw2_case = TestTdExtremeUnits.case_ids('npw2')
        rs_case = TestTdExtremeUnits.case_ids('rs')
        grid_case = {'mag_m1_dt1e-4_r1', 'mag_0_dt1e-4_r1', 'mag_9p5_dt1e-4_r1', 'mag_10_dt1e-4_r1'}
    end
    methods (Static)
        function s = case_ids(kind)
            lines = TdCmp.splitlines(fileread([TestRef.harness() '/extreme/units_cases.tsv']));
            s = struct();
            for i = 1:numel(lines)
                t = strsplit(lines{i}, sprintf('\t'));
                a = strsplit(strtrim(t{3}));
                if strcmp(a{1}, kind), s.(matlab.lang.makeValidName(t{1})) = t{1}; end
            end
        end
        function args = case_args(cid)
            lines = TdCmp.splitlines(fileread([TestRef.harness() '/extreme/units_cases.tsv']));
            args = {};
            for i = 1:numel(lines)
                t = strsplit(lines{i}, sprintf('\t'));
                if strcmp(t{1}, cid), a = strsplit(strtrim(t{3})); args = a(2:end); return, end
            end
        end
        function r = results()
            persistent cache
            if isempty(cache), cache = jsondecode(fileread([TestRef.ref() '/extreme/units.json'])); end
            r = cache;
        end
        function r = result(cid)
            R = TestTdExtremeUnits.results();
            r = R.(matlab.lang.makeValidName(cid));
        end
        function [v, ok] = numtok(tok)
            %NUMTOK  Value of a Fortran numeric token and whether it is numeric (NaN and Infinity are numeric).
            tl = lower(tok);
            ok = true;
            if any(strcmp(tl, {'nan', '+nan', '-nan'})), v = NaN; return, end
            if any(strcmp(tl, {'infinity', 'inf', '+infinity', '+inf'})), v = Inf; return, end
            if any(strcmp(tl, {'-infinity', '-inf'})), v = -Inf; return, end
            t = regexprep(tok, '[dD]', 'E');
            m = regexp(t, '^([+-]?\d*\.?\d+)([+-]\d{3})$', 'tokens', 'once');
            if ~isempty(m), t = [m{1} 'E' m{2}]; end
            if isempty(regexp(t, '^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$', 'once')), v = NaN; ok = false; return, end
            v = str2double(t);
        end
        function out = fortran_lines(cid)
            %FORTRAN_LINES  struct name -> row of values for the data lines of the Fortran output (other lines are messages).
            r = TestTdExtremeUnits.result(cid);
            out = struct();
            lines = TdCmp.splitlines(r.out);
            for i = 1:numel(lines)
                t = strsplit(strtrim(lines{i}));
                if numel(t) < 2 || isempty(regexp(t{1}, '^[a-z][a-z0-9_]*$', 'once')), continue, end
                vals = zeros(1, numel(t) - 1); good = true;
                for k = 2:numel(t)
                    [vals(k - 1), ok] = TestTdExtremeUnits.numtok(t{k});
                    if ~ok, good = false; break, end
                end
                if good, out.(t{1}) = vals; end
            end
        end
        function m = messages(cid)
            r = TestTdExtremeUnits.result(cid);
            lines = TdCmp.splitlines(r.out);
            m = {};
            for i = 1:numel(lines)
                ln = lines{i};
                if isempty(strtrim(ln)) || startsWith(ln, 'Note:') || startsWith(ln, 'At line') || startsWith(ln, '#') || startsWith(ln, sprintf('\tat'))
                    continue
                end
                m{end + 1} = ln; %#ok<AGROW>
            end
        end
        function p = params(label, tdflag)
            old = cd([TestRef.ref() '/smsim_inputs/run_ena']);   % the params files name the pars files without a folder
            cl = onCleanup(@() cd(old)); %#ok<NASGU>
            p = smsim.read_params([TestRef.harness() '/extreme/params/x_' label '.params'], tdflag);
        end
        function same(tc, got, want, rtol, what, atol)
            if nargin < 6, atol = TestTdExtremeUnits.FLOOR; end
            got = double(got(:)).'; want = double(want(:)).';
            tc.assertEqual(numel(got), numel(want), sprintf('%s: %d values in MATLAB, %d in Fortran', what, numel(got), numel(want)));
            for k = 1:numel(got)
                g = got(k); w = want(k);
                if isnan(w) || isnan(g)
                    tc.verifyTrue(isnan(w) && isnan(g), sprintf('%s[%d]: MATLAB %g, Fortran %g', what, k, g, w));
                elseif isinf(w) || isinf(g)
                    tc.verifyEqual(g, w, sprintf('%s[%d]', what, k));
                elseif w == 0
                    tc.verifyLessThanOrEqual(abs(g), atol, sprintf('%s[%d]: MATLAB %g, Fortran 0', what, k, g));
                else
                    tc.verifyLessThanOrEqual(abs(g - w), rtol * abs(w) + atol, sprintf('%s[%d]: MATLAB %.10g, Fortran %.10g', what, k, g, w));
                end
            end
        end
        function ok = same_messages(got, want)
            %SAME_MESSAGES  Message lines equal word by word, a number within 1e-5 relative (REAL against double rounding).
            ok = numel(got) == numel(want);
            if ~ok, return, end
            for i = 1:numel(got)
                ta = strsplit(strtrim(got{i})); tb = strsplit(strtrim(want{i}));
                if numel(ta) ~= numel(tb), ok = false; return, end
                for k = 1:numel(ta)
                    if strcmp(ta{k}, tb{k}), continue, end
                    [x, ox] = TestTdExtremeUnits.numtok(ta{k}); [y, oy] = TestTdExtremeUnits.numtok(tb{k});
                    if ~ox || ~oy || ~isfinite(x) || ~isfinite(y) || abs(x - y) > 1e-5 * abs(y) + 1e-30, ok = false; return, end
                end
            end
        end
    end
    methods (Test)
        function grid_and_source_scaling_equal_fortran_real_values(tc, grid_case)
            idx = find(strcmp(tc.GRID_CASES, grid_case));
            lines = TdCmp.splitlines(fileread([tc.DATA '/a_ts_grid/' grid_case '.txt']));
            L = struct();
            for i = 1:numel(lines)
                t = strsplit(strtrim(lines{i}));
                L.(t{1}) = t(2:end);
            end
            ints = str2double(L.ints);
            re = single(str2double(L.reals));   % te, dursource, durpath, fa, fb, am0, stress
            p = smsim.read_params([tc.HARNESS '/params/x_td_dt_tiny.params'], true);
            run = smsim.setup_run(p, tc.GRID_MAG(idx), 1.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            tc.verifyEqual(single(run.scale.am0), re(6));
            tc.verifyEqual(double(single(run.scale.am0)), run.scale.am0);
            tc.verifyEqual(single(run.scale.stress), re(7));
            tc.verifyEqual(single(run.scale.fa), re(4));
            tc.verifyEqual(double(single(run.scale.fa)), run.scale.fa);
            tc.verifyEqual(single(run.scale.fb), re(5));
            tc.verifyEqual(single(grid.dursource), re(2));
            tc.verifyEqual(single(grid.durpath), re(3));
            tc.verifyEqual(single(grid.te), re(1));
            tc.verifyEqual([grid.nstart grid.nstop grid.npw2 grid.ntaper], ints);
        end
        function acc_ts_extreme(tc, acc_case)
            cid = acc_case;
            r = TestTdExtremeUnits.result(cid);
            tc.assertEqual(r.exit, 0, sprintf('gfortran exit %d: add a skip with the reason', r.exit));
            fo = TestTdExtremeUnits.fortran_lines(cid);
            if any(strcmp(strsplit(strtrim(r.out)), 'UB'))
                % undefined behaviour in Fortran: nstop > npw2, nstart < 1 or npw2 < 2, so acc_ts writes outside work(1:npw2).
                % Nothing to compare (the Python test skips these cases).
                tc.assertTrue(true);
                return
            end
            args = TestTdExtremeUnits.case_args(cid);
            label = args{1}; M = str2double(args{2}); R = str2double(args{3});
            p = TestTdExtremeUnits.params(label, true);
            run = smsim.setup_run(p, M, R, 'rrup', 0);
            if ~isfield(fo, 'grid')   % Fortran stopped in get_npts_for_td_calcs (durex < dt or tw < dt)
                [err, ~] = TdCmp.run_quiet(@() smsim.get_npts_for_td_calcs(p, run));
                tc.assertNotEmpty(err, 'MATLAB did not stop');
                tc.verifyEqual(err.identifier, 'smsim:FortranStop:Value');
                got = cellfun(@(x) strjoin(strsplit(strtrim(x)), ' '), TdCmp.splitlines(err.message), 'UniformOutput', false);
                want = cellfun(@(x) strjoin(strsplit(strtrim(x)), ' '), TestTdExtremeUnits.messages(cid), 'UniformOutput', false);
                tc.verifyTrue(TestTdExtremeUnits.same_messages(got, want), sprintf('%s: MATLAB stop %s, Fortran %s', cid, strjoin(got, '|'), strjoin(want, '|')));
                return
            end
            grid = smsim.get_npts_for_td_calcs(p, run);
            TestTdExtremeUnits.same(tc, [grid.nstart grid.nstop grid.npw2 grid.te grid.ntaper grid.dursource grid.durpath], fo.grid, 1e-9, [cid ' grid']);
            rng = smsim.Rng(smsim.iseed_from_seed(p.seed));
            acc = smsim.acc_ts(p, run, grid, rng);
            n = min(grid.npw2, 32);
            ks = 1 + floor(((1:n) - 1) * (grid.npw2 - 1) / max(n - 1, 1));
            a = double(acc);
            mm = fo.stats(3:4);
            finite = [fo.samples(isfinite(fo.samples)) mm(isfinite(mm))];
            if isempty(finite), peak = 0; else, peak = max(abs(finite)); end
            tc.verifyEqual(numel(fo.samples), numel(ks));
            % maximum, minimum and the samples are the single values of the Fortran series
            tc.verifyEqual(max(TestRef.ulps(single([max(a) min(a)]), single(fo.stats(3:4)))), 0, [cid ' max, min']);
            tc.verifyEqual(max(TestRef.ulps(acc(ks), single(fo.samples))), 0, [cid ' samples']);
            TestTdExtremeUnits.same(tc, sum(a), fo.stats(1), 1e-3, [cid ' sum'], 1e-5 * peak * sqrt(grid.npw2));
            TestTdExtremeUnits.same(tc, sum(a .^ 2), fo.stats(2), 1e-3, [cid ' sum of squares'], 0);
        end
        function get_npw2_against_fortran(tc, npw2_case)
            cid = npw2_case;
            args = TestTdExtremeUnits.case_args(cid);
            npts = round(str2double(args{1})); sg = str2double(args{2});
            fo = TestTdExtremeUnits.fortran_lines(cid);
            tc.verifyEqual(smsim.get_npw2(npts, sg), fo.npw2(1));
        end
        function rs_calc_against_fortran(tc, rs_case)
            cid = rs_case;
            args = TestTdExtremeUnits.case_args(cid);
            om = str2double(args{1}); dm = str2double(args{2}); dt = str2double(args{3}); na = round(str2double(args{4}));
            acc = zeros(1, na);
            for k = 1:na, acc(k) = str2double(args{4 + k}); end
            [rd, rv, aa] = smsim.rs_calc(single(acc), om, dm, dt);
            fo = TestTdExtremeUnits.fortran_lines(cid);
            TestTdExtremeUnits.same(tc, [rd rv aa], fo.rs, 1e-9, cid, 0);
        end
    end
end
