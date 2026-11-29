classdef TestExtreme < matlab.unittest.TestCase
    %TESTEXTREME  Extreme-input parity at routine level for the core routines, as the matching parts of
    %   test_extreme_units.py and test_extreme_units_coord.py: spect_amp and its factors, ran1 and gasdev, list-directed
    %   output of non-finite values, locate and the Boore-Thompson table functions, each called on physically absurd or
    %   degenerate arguments.
    %   reference/harness/extreme/extreme_units_td.for and extreme_units_rv.for call the original routines, one case per
    %   process (units_cases.tsv, run by build_units.sh; the output is reference/data/extreme/units.json). Here the
    %   MATLAB routine is called with the same arguments. NaN, Infinity and -Infinity must be in the same places, a zero
    %   must be a zero, and other values agree within the tolerance of the test of that routine against Fortran:
    %   relative 1e-5 for the double-precision spectrum factors (as in Python, with an absolute floor of 3e-45, two REAL
    %   denormal steps, where single has lost its digits) and 1e-5 for the single-precision parts that the Python
    %   tests also compare at 1e-5 (the whole spectrum amp_* values are compared at 0 ulp in TestSpect, here at the
    %   Python tolerance).
    %   Cases that gfortran did not complete (exit status not 0) have no reference result and are skipped by returning:
    %   the number is reported by the test skipped_cases_are_counted.
    properties (Constant)
        FLOOR = 3e-45
    end
    properties (TestParameter)
        spect_case = TestExtreme.case_ids('spect')
        rng_case = TestExtreme.case_ids('rng')
        locate_case = TestExtreme.case_ids('locate')
        drms_case = TestExtreme.case_ids('drms')
        tdrv_case = TestExtreme.case_ids('tdrv')
    end
    methods (Static)
        function rows = table_rows()
            persistent R
            if isempty(R)
                txt = fileread([TestRef.harness() '/extreme/units_cases.tsv']);
                ln = regexp(txt, '\r?\n', 'split');
                R = struct('cid', {}, 'kind', {}, 'args', {});
                for i = 1:numel(ln)
                    if isempty(strtrim(ln{i})), continue, end
                    t = strsplit(ln{i}, sprintf('\t'));
                    a = strsplit(strtrim(t{3}));
                    R(end+1) = struct('cid', t{1}, 'kind', a{1}, 'args', {a(2:end)}); %#ok<AGROW>
                end
            end
            rows = R;
        end
        function ids = case_ids(kind)
            R = TestExtreme.table_rows();
            ids = {R(strcmp({R.kind}, kind)).cid};
        end
        function args = case_args(cid)
            R = TestExtreme.table_rows();
            args = R(strcmp({R.cid}, cid)).args;
        end
        function J = results()
            persistent X
            if isempty(X), X = jsondecode(fileread([TestRef.ref() '/extreme/units.json'])); end
            J = X;
        end
        function r = result(cid)
            J = TestExtreme.results();
            r = J.(matlab.lang.makeValidName(cid));
        end
        function v = num(tok)
            % Float value of a Fortran numeric token (NaN and Infinity included); [] if it is not a number.
            t = strrep(strrep(tok, 'D', 'E'), 'd', 'e');
            m = regexp(t, '^([+-]?\d*\.?\d+)([+-]\d{3})$', 'tokens', 'once');   % Fortran prints 1.234-100 for a three-digit exponent
            if ~isempty(m), t = [m{1} 'E' m{2}]; end
            switch lower(t)
                case {'infinity', '+infinity', 'inf'}, v = Inf; return
                case {'-infinity', '-inf'}, v = -Inf; return
                case 'nan', v = NaN; return
            end
            v = str2double(t);
            if isnan(v), v = []; end
        end
        function out = fortran_lines(cid)
            % struct name -> row vector for the data lines of the Fortran output (other lines are messages).
            r = TestExtreme.result(cid);
            out = struct();
            ln = regexp(r.out, '\r?\n', 'split');
            for i = 1:numel(ln)
                t = strsplit(strtrim(ln{i}));
                if numel(t) < 2 || isempty(regexp(t{1}, '^[a-z][a-z0-9_]*$', 'once')), continue, end
                vals = zeros(1, numel(t) - 1);
                ok = true;
                for k = 2:numel(t)
                    v = TestExtreme.num(t{k});
                    if isempty(v), ok = false; break, end
                    vals(k - 1) = v;
                end
                if ok, out.(t{1}) = vals; end
            end
        end
        function same(tc, got, want, rtol, what, atol)
            if nargin < 6, atol = TestExtreme.FLOOR; end
            got = double(got(:)); want = double(want(:));
            tc.assertEqual(numel(got), numel(want), [what ': number of values']);
            for k = 1:numel(got)
                g = got(k); w = want(k);
                if isnan(w) || isnan(g)
                    tc.verifyTrue(isnan(w) && isnan(g), sprintf('%s[%d]: MATLAB %g, Fortran %g', what, k, g, w));
                elseif isinf(w) || isinf(g)
                    tc.verifyTrue(g == w, sprintf('%s[%d]: MATLAB %g, Fortran %g', what, k, g, w));
                elseif w == 0
                    tc.verifyTrue(abs(g) <= atol, sprintf('%s[%d]: MATLAB %g, Fortran 0', what, k, g));
                else
                    tc.verifyTrue(abs(g - w) <= rtol * abs(w) + atol, sprintf('%s[%d]: MATLAB %.9g, Fortran %.9g (rtol %g)', what, k, g, w, rtol));
                end
            end
        end
        function p = params(label, tdflag)
            persistent cache
            if isempty(cache), cache = containers.Map(); end
            key = sprintf('%s_%d', label, tdflag);
            if isKey(cache, key), p = cache(key); return, end
            % the params files name the pars files without a folder: read them in the copy of run_ena, which holds them
            old = cd([TestRef.ref() '/smsim_inputs/run_ena']);
            cl = onCleanup(@() cd(old)); %#ok<NASGU>
            p = smsim.read_params([TestRef.harness() '/extreme/params/x_' label '.params'], tdflag);
            cache(key) = p;
        end
    end
    methods (Test)
        function spect_amp_extreme(tc, spect_case)
            cid = spect_case;
            r = TestExtreme.result(cid);
            if r.exit ~= 0, return, end   % gfortran did not complete: no reference
            a = TestExtreme.case_args(cid);
            label = a{1}; M = str2double(a{2}); R = str2double(a{3}); fosc = str2double(a{4}); damp = str2double(a{5}); nf = str2double(a{6});
            freqs = cellfun(@str2double, a(7:6 + nf));
            fo = TestExtreme.fortran_lines(cid);
            p = TestExtreme.params(label, true);
            run = smsim.setup_run(p, M, R, 'rjb', R, 'rrup', R);
            sc = run.scale;
            TestExtreme.same(tc, [run.rmod, run.f_ff, sc.am0, sc.stress, sc.fa, sc.fb, sc.am0b_m0, smsim.dursource(p, sc), ...
                smsim.durpath(run.rmod, p), run.gs.const, run.gs.freq_indep_factor, run.gs.gsprd, run.gs.slope, smsim.kappa_f(M, p)], ...
                fo.scal, 1e-5, [cid ' scal']);
            c = smsim.components(freqs, run);
            TestExtreme.same(tc, c.buttrlcf, fo.butt, 1e-5, [cid ' buttrlcf']);
            TestExtreme.same(tc, c.high_cut_filter, fo.hcut, 1e-5, [cid ' high_cut_filter']);
            TestExtreme.same(tc, c.spect_shape, fo.shape, 1e-5, [cid ' spect_shape']);
            TestExtreme.same(tc, c.crustal_amp_factor, fo.crust, 1e-5, [cid ' crustal_amp_factor']);
            TestExtreme.same(tc, c.dimin, fo.dimin, 1e-5, [cid ' dimin']);
            TestExtreme.same(tc, smsim.q(freqs, p, M), fo.q, 1e-5, [cid ' q']);
            TestExtreme.same(tc, c.gsprd_freq, fo.gsf, 1e-5, [cid ' gsprd_freq']);
            for combo = {{1, 0}, {1, 1}, {1, 2}, {2, 0}, {2, 1}, {2, 2}, {3, 2}, {4, 2}}
                ia = combo{1}{1}; idva = combo{1}{2};
                got = zeros(1, nf);
                for k = 1:nf   % one call per frequency, because spect_amp changes COMMON values for gsprd options 1 and 2
                    rr = run; rr.iaorins = ia; rr.idva = idva; rr.fosc = fosc; rr.damp = damp;
                    got(k) = smsim.spect_amp(freqs(k), rr);
                    run = smsim.gsprd_freq_side_effects(run);
                end
                if ia == 1, key = sprintf('amp_i1_d%d', idva); elseif ia == 2, key = sprintf('amp_i2_d%d', idva); else, key = sprintf('amp_i%d', ia); end
                TestExtreme.same(tc, got, fo.(key), 1e-5, [cid ' spect_amp ' key]);
            end
        end
        function rng_extreme(tc, rng_case)
            cid = rng_case;
            r = TestExtreme.result(cid);
            if r.exit ~= 0, return, end
            a = TestExtreme.case_args(cid);
            seed = str2double(a{1}); iran = str2double(a{2}); n = str2double(a{3});
            g = smsim.Rng(smsim.iseed_from_seed(seed));
            got = zeros(1, n);
            for i = 1:n
                if iran == 0, got(i) = double(g.gasdev()); else, got(i) = double(g.ran1()) - 0.5; end
            end
            fo = TestExtreme.fortran_lines(cid);
            if iran == 0, rt = 1e-5; else, rt = 1e-7; end
            TestExtreme.same(tc, got, fo.rng, rt, [cid ' rng'], 0.0);
        end
        function ldreal_non_finite_and_special_values(tc)
            cid = 'ldreal_special';
            a = TestExtreme.case_args(cid);
            ln = regexp(TestExtreme.result(cid).out, '\r?\n', 'split');
            want = ln(~cellfun(@isempty, strtrim(ln)) & ~strncmp(ln, 'Note', 4));
            got = cellfun(@(t) smsim.ld_line(single(TestExtreme.num(t))), a, 'UniformOutput', false);
            tc.verifyEqual(got(:), want(:));
            tc.verifyEqual(smsim.ld_line(single(Inf)), [' ' repmat(' ', 1, 8) 'Infinity']);
            tc.verifyEqual(smsim.ld_line(single(-Inf)), [' ' repmat(' ', 1, 7) '-Infinity']);
            tc.verifyEqual(smsim.ld_line(NaN), [' ' repmat(' ', 1, 13) 'NaN']);
        end
        function locate_against_fortran(tc, locate_case)
            cid = locate_case;
            a = TestExtreme.case_args(cid);
            n = str2double(a{1});
            xx = cellfun(@TestExtreme.num, a(2:1 + n));
            x = TestExtreme.num(a{2 + n});
            fo = TestExtreme.fortran_lines(cid);
            tc.verifyEqual(smsim.locate(xx, x), fo.locate(1));
        end
        function drms_dex_f_extreme(tc, drms_case)
            cid = drms_case;
            r = TestExtreme.result(cid);
            if r.exit ~= 0, return, end
            a = TestExtreme.case_args(cid);
            p = TestExtreme.params(a{1}, false);
            v = cellfun(@str2double, a(2:5));
            got = zeros(1, 2);
            evalc('got = [smsim.drms_dex_f(v(1), v(2), v(3), v(4), p.bt12ena, -9.99), smsim.drms_dex_f(v(1), v(2), v(3), v(4), p.bt12wna, -9.99)];');
            TestExtreme.same(tc, got, TestExtreme.fortran_lines(cid).drms, 1e-5, [cid ' drms_dex_f'], 1e-30);
        end
        function bt12_td_rv_extreme(tc, tdrv_case)
            cid = tdrv_case;
            r = TestExtreme.result(cid);
            if r.exit ~= 0, return, end
            a = TestExtreme.case_args(cid);
            p = TestExtreme.params(a{1}, false);
            M = str2double(a{2}); R = str2double(a{3});
            ena = p.bt12ena; wna = p.bt12wna;
            got = zeros(1, 4);
            evalc(['got = [smsim.bt12_td_rv_for_pga_or_pgv_f(M, R, ena.td_rv_pga, ena, -9.99), smsim.bt12_td_rv_for_pga_or_pgv_f(M, R, ena.td_rv_pgv, ena, -9.99), ' ...
                'smsim.bt12_td_rv_for_pga_or_pgv_f(M, R, wna.td_rv_pga, wna, -9.99), smsim.bt12_td_rv_for_pga_or_pgv_f(M, R, wna.td_rv_pgv, wna, -9.99)];']);
            TestExtreme.same(tc, got, TestExtreme.fortran_lines(cid).tdrv, 1e-5, [cid ' bt12_td_rv'], 1e-30);
        end
        function skipped_cases_are_counted(tc)
            % Cases that gfortran did not complete (exit status not 0) have no reference result. As in
            % test_extreme_units.py (PF_SKIP, CL_SKIP) there are exactly 43 of 1156, each with a recorded reason, and
            % none in the kinds this class compares: 30 of PF_DK80eq2PDF (exit 3) and 13 of cl68_numrcl_int (exit 124).
            % Both belong to the random-vibration path, whose own tests skip them for the same reason.
            reasons = struct( ...
                'pf', struct('exit', 3, 'text', ['gfortran aborts: the integral is NaN or infinite, so (pf - pf1)/pf1 < tol is never ' ...
                    'true, na doubles past the 10000 elements of the work arrays a(10000) and pdf(10000) (out-of-bounds access, undefined behaviour)']), ...
                'cl68', struct('exit', 124, 'text', ['gfortran does not end: the integrand is exactly 0 for every z (xi = 0), so the loop ' ...
                    'that lowers zup by 0.1 while the integrand is 0 never ends']));
            rows = TestExtreme.table_rows();
            tc.assertEqual(numel(rows), 1156, 'cases in units_cases.tsv');
            nskip = 0;
            count = struct('pf', 0, 'cl68', 0);
            for i = 1:numel(rows)
                r = TestExtreme.result(rows(i).cid);
                if r.exit == 0, continue, end
                nskip = nskip + 1;
                kind = rows(i).kind;
                tc.assertTrue(isfield(reasons, kind), sprintf('case %s (kind %s, exit %d) has no recorded reason', rows(i).cid, kind, r.exit));
                tc.verifyEqual(r.exit, reasons.(kind).exit, sprintf('exit status of %s', rows(i).cid));
                tc.verifyNotEmpty(reasons.(kind).text);
                count.(kind) = count.(kind) + 1;
            end
            tc.verifyEqual(nskip, 43, 'extreme cases without a gfortran result');
            tc.verifyEqual(count.pf, 30);
            tc.verifyEqual(count.cl68, 13);
            % the kinds compared in this class are all complete, so the "return" for exit ~= 0 above never hides a case
            for kind = {'spect', 'rng', 'locate', 'drms', 'tdrv'}
                ids = TestExtreme.case_ids(kind{1});
                tc.verifyNotEmpty(ids);
                for i = 1:numel(ids)
                    tc.verifyEqual(TestExtreme.result(ids{i}).exit, 0, ids{i});
                end
            end
        end
    end
end
