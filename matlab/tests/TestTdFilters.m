classdef TestTdFilters < matlab.unittest.TestCase
    %TESTTDFILTERS  locut, hicut, band, notch, filter, smcpadf, get_npw2, get_avg and acc2seismo_response against Fortran, as
    %   test_gm_add_noise_td_units.py. harness/test_gm_add_noise_td_units.for calls the original routines
    %   (td_subs_from_make_file.for, smsim_util_subs.for) on a ran1 series x (n = 500, dt = 0.01 s) and writes the results to
    %   gm_add_noise_td_units.txt (ten digits per value).
    %   Tolerances. The Butterworth sections run in double with the series stored in single after each section, in the order
    %   of the Fortran statements, and the notch runs in single: the filters, smcpadf and get_npw2 are compared as single
    %   values with FILTOL ulp (measured maximum 0). acc2seismo_response evaluates the poles and zeros in single complex
    %   arithmetic as Fortran does (powisc2, Smith's division, cabsf, atan2f), so it also equals the Fortran values: ASTOL ulp
    %   (measured maximum 0; the Python port used double arithmetic and 2e-6 of the peak).
    properties (Constant)
        DT = 0.01
        FILTOL = 0
        ASTOL = 2e-6
    end
    properties (TestParameter)
        icaus = {0, 1}
        bw = {'locut', 'locut3_', 'hicut', 'hicut3_', 'band', 'notch'}
        noop = {'locut_noop', 'hicut_noop', 'band_noop0', 'band_noop1', 'notch_noop'}
        ftype = {'NF', 'LC', 'HC', 'LCHC', 'BAND', 'NOTCH'}
        padcase = {1, 2, 3, 4, 5}
        a2s = {1, 2, 3, 4, 5, 6, 7, 8}
    end
    methods (Static)
        function [vals, comments, text] = ref()
            persistent cache
            if isempty(cache)
                text = TdCmp.splitlines(TdCmp.read([TestRef.ref() '/gm_add_noise_td_units.txt']));
                vals = struct(); comments = struct();
                for i = 1:numel(text)
                    ln = text{i};
                    if startsWith(ln, 'comment ')
                        t = regexp(ln, '^comment\s+(\d+)\s+(\d+)\s+(.*)$', 'tokens', 'once');
                        key = sprintf('k%s', t{1});
                        if ~isfield(comments, key), comments.(key) = {}; end
                        comments.(key){end + 1} = t{3};
                        continue
                    end
                    parts = strsplit(strtrim(ln));
                    nm = parts{1};
                    if isvarname(nm), vals.(nm) = str2double(parts(2:end)); end
                end
                cache = {vals, comments, text};
            end
            vals = cache{1}; comments = cache{2}; text = cache{3};
        end
        function x = x()
            v = TestTdFilters.ref();
            x = single(v.x).';
        end
        function s = padded(n, extra)
            if nargin < 1, n = 500; end
            if nargin < 2, extra = 2500; end
            s = zeros(n + extra, 1, 'single');
            s(1:n) = TestTdFilters.x();
        end
        function check(tc, got, want, what, tol)
            got = single(got(:)); want = single(want(:));
            tc.assertEqual(numel(got), numel(want), what);
            u = max(TestRef.ulps(got, want));
            tc.verifyLessThanOrEqual(u, tol, sprintf('%s: %d ulp', what, u));
        end
        function close(tc, got, want, what, atol_peak)
            TestRef.assertClose(tc, double(got(:)).', double(want(:)).', 1e-5, atol_peak * max(abs(double(want(:)))), what);
        end
    end
    methods (Test)
        function butterworth_and_notch(tc, bw, icaus)
            v = TestTdFilters.ref();
            want = v.(sprintf('%s%d', bw, icaus));
            s = TestTdFilters.padded();
            dt = tc.DT;
            switch bw
                case 'locut', s = smsim.locut(s, 500, 1.0, dt, 2, icaus);
                case 'locut3_', s = smsim.locut(s, 500, 0.5, dt, 3, icaus);
                case 'hicut', s = smsim.hicut(s, 500, 20.0, dt, 2, icaus);
                case 'hicut3_', s = smsim.hicut(s, 500, 8.0, dt, 3, icaus);
                case 'band', s = smsim.band(s, 500, 1.0, 10.0, dt, 2, icaus);
                case 'notch', s = smsim.notch(s, 500, 10.0, dt, 0.3, icaus);
            end
            TestTdFilters.check(tc, s(1:numel(want)), want, bw, tc.FILTOL);
        end
        function no_op_branches(tc, noop)
            v = TestTdFilters.ref();
            s = TestTdFilters.padded();
            dt = tc.DT;
            switch noop
                case 'locut_noop', s = smsim.locut(s, 500, 0.0, dt, 2, 0);
                case 'hicut_noop', s = smsim.hicut(s, 500, 0.0, dt, 2, 0);
                case 'band_noop0', s = smsim.band(s, 500, 0.0, 10.0, dt, 2, 0);
                case 'band_noop1', s = smsim.band(s, 500, 10.0, 5.0, dt, 2, 0);
                case 'notch_noop', s = smsim.notch(s, 500, -1.0, dt, 0.3, 0);
            end
            tc.verifyEqual(s(1:500), single(v.(noop)).');
        end
        function filter_dispatch(tc, ftype, icaus)
            v = TestTdFilters.ref();
            k = find(strcmp({'NF', 'LC', 'HC', 'LCHC', 'BAND', 'NOTCH'}, ftype));
            want = v.(sprintf('filter%d_%d', k, icaus));
            s = TestTdFilters.padded();
            if k == 6, fhc = 1.0; else, fhc = 12.0; end
            s = smsim.filter(s, 500, tc.DT, 1.0, 2, icaus, fhc, 3, icaus, icaus, 0.25, ftype);
            TestTdFilters.check(tc, s(1:numel(want)), want, ftype, tc.FILTOL);
        end
        function filter_unknown_type_stops(tc)
            [err, ~] = TdCmp.run_quiet(@() smsim.filter(TestTdFilters.padded(), 500, tc.DT, 1.0, 2, 0, 1.0, 2, 0, 0, 0.0, 'XX'));
            tc.assertNotEmpty(err);
            tc.verifyEqual(err.identifier, 'smsim:FortranStop:Value');
            % an array shorter than nd + npad is an error here (Fortran writes past the end of the array)
            tc.verifyError(@() smsim.locut(zeros(500, 1, 'single'), 500, 1.0, tc.DT, 2, 0), 'smsim:tdfilter:short');
        end
        function get_avg_value(tc)
            v = TestTdFilters.ref();
            tc.verifyEqual(smsim.get_avg(TestTdFilters.x(), 11, 400, 500, 100.0, 0), single(v.get_avg(1)), 'AbsTol', 1e-6 * abs(v.get_avg(1)));
        end
        function get_npw2_values(tc)
            [~, ~, text] = TestTdFilters.ref();
            rows = [];
            for i = 1:numel(text)
                if startsWith(text{i}, 'npw2 '), rows(end + 1, :) = sscanf(text{i}(6:end), '%d').'; end %#ok<AGROW>
            end
            tc.assertEqual(size(rows, 1), 12);
            for i = 1:12
                tc.verifyEqual(smsim.get_npw2(rows(i, 1), +1.0), rows(i, 2), sprintf('npts %d up', rows(i, 1)));
                tc.verifyEqual(smsim.get_npw2(rows(i, 1), -1.0), rows(i, 3), sprintf('npts %d down', rows(i, 1)));
            end
        end
        function smcpadf_cases(tc, padcase)
            k = padcase;
            C = {struct('repl', true, 'rmb', true, 'rma', false, 'zl', true, 'uf', true, 'zt', true, 'ul', true, 'tb', 0.1, 'te', 0.2, 'nlz', 30, 'ntz', 20), ...
                struct('repl', false, 'rmb', false, 'rma', true, 'zl', false, 'uf', true, 'zt', false, 'ul', true, 'tb', 0.1, 'te', 0.2, 'nlz', 30, 'ntz', 20), ...
                struct('repl', true, 'rmb', false, 'rma', false, 'zl', false, 'uf', false, 'zt', false, 'ul', false, 'tb', 0.0, 'te', 0.0, 'nlz', 30, 'ntz', 20), ...
                struct('repl', false, 'rmb', true, 'rma', true, 'zl', true, 'uf', false, 'zt', true, 'ul', false, 'tb', 0.1, 'te', 0.2, 'nlz', 30, 'ntz', 20), ...
                struct('repl', true, 'rmb', false, 'rma', false, 'zl', true, 'uf', true, 'zt', true, 'ul', true, 'tb', 0.1, 'te', 0.2, 'nlz', 0, 'ntz', 0)};
            c = C{k};
            [vals, comments, text] = TestTdFilters.ref();
            y = zeros(1000, 1, 'single');
            y(1:500) = TestTdFilters.x() + single(0.1);
            [y, npts_out, izcl, izct, com] = smsim.smcpadf(y, 500, 100.0, c.nlz, c.ntz, c.repl, c.tb, c.te, c.rmb, c.rma, c.zl, c.uf, c.zt, c.ul);
            n_f = [];
            for i = 1:numel(text)
                if startsWith(text{i}, sprintf('smcpadf_n_smcpadf%d ', k)), n_f = sscanf(text{i}(numel(sprintf('smcpadf_n_smcpadf%d ', k)) + 1:end), '%d').'; end
            end
            tc.verifyEqual([npts_out izcl izct], n_f);
            TestTdFilters.check(tc, y(1:npts_out), vals.(sprintf('smcpadf%d', k)), 'smcpadf series', tc.FILTOL);
            % comment lines: the Fortran trims trailing blanks; compare after collapsing runs of blanks
            norm = @(t) strjoin(strsplit(strtrim(t)), ' ');
            want = comments.(sprintf('k%d', k));
            tc.assertEqual(numel(com), numel(want));
            for i = 1:numel(want)
                tc.verifyEqual(norm(com{i}), norm(want{i}), sprintf('comment %d of case %d', i, k));
            end
        end
        function acc2seismo_response_cases(tc, a2s)
            k = a2s;
            ins = {'WA', 'WWSSN-SP', 'wwssn-sp', 'USGS-SP', 'PIDC-SP', 'WA', 'WA', 'WA'};
            nacc = [300 300 300 300 300 256 256 300];
            strip = {'Y', 'Y', 'Y', 'Y', 'Y', 'Y', 'Y', 'N'};
            if k == 7, tb = 0.0; else, tb = 0.1; end
            [vals, ~, text] = TestTdFilters.ref();
            [z, nout] = smsim.acc2seismo_response(TestTdFilters.x(), nacc(k), tc.DT, ins{k}, tb, tb, strip{k});
            nout_f = [];
            for i = 1:numel(text)
                if startsWith(text{i}, sprintf('a2s_nout_a2s%d ', k)), nout_f = sscanf(text{i}(numel(sprintf('a2s_nout_a2s%d ', k)) + 1:end), '%d'); end
            end
            tc.verifyEqual(nout, nout_f);
            want = vals.(sprintf('a2s%d', k));
            % single complex arithmetic as in Fortran: equal as single values
            TestTdFilters.close(tc, z(1:nout), want, ins{k}, tc.ASTOL);
        end
    end
end
