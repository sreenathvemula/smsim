classdef TestRvExtra < matlab.unittest.TestCase
    %TESTRVEXTRA  gm_rv cases outside the grid of TestRv (driver reference/harness/test_rv_extra.for, build_rv_extra.sh),
    %   as test_rv_extra.py.
    %   dur4n     the block of get_motion that iflag = 0 switches off, run in a copy of the Fortran source with iflag = 1.
    %             The code after the spectral moments is fed the Fortran moments.
    %   stale     osc_crrctn = 6 has no branch in Fortran, so trms and avib keep the values of the previous call
    %             (smsim.RvCommon), and are 0 when no call came before (rms is then infinite).
    %   iaorins3  gm_rv with iaorins = 3 (fosc = 0.5 (1/1 + 1/0.75), perosc = -2 as in the Fortran driver).
    %   edge      the messages that drms_dex_f prints to the screen for M or R outside the BT tables.
    %   amom      amom_rv and derivs called on their own. fup: get_fup with the override prompt that is commented out in
    %             the Fortran (a copy of the source with those lines uncommented). warnings: the two screen warnings of
    %             get_motion for a negative arg1 or arg2.
    %   Tolerance 1e-9 (the 10 printed digits of the reference) for every number, as in TestRv.
    properties (Constant)
        NAMES_X = [TestRv.NAMES(1:33) {'ane_dur4n_trms', 'anz_dur4n_trms', 'pk_rms_cl_eq68_dur4n_trms', ...
            'pk_cl_eq68_dur4n_trms', 'pk_rms_dk_2_dur4n_trms', 'pk_dk_2_dur4n_trms', 'dur4n'}]
        DUR4N = {'ane_dur4n_trms', 'anz_dur4n_trms', 'pk_rms_cl_eq68_dur4n_trms', 'pk_cl_eq68_dur4n_trms', ...
            'pk_rms_dk_2_dur4n_trms', 'pk_dk_2_dur4n_trms'}
        PRINT = 1e-9
    end
    properties (TestParameter)
        dlabel = {'ena_osc4', 'ena_osc1'}
        ilabel = {'ena_osc1', 'ena_osc5'}
        fupcase = {'fup_no', 'fup_yes', 'fup_Y'}
    end
    methods (Static)
        function p = params(label)
            p = TestRef.read_params_h([TestRef.ref() '/variants/rv_' label '.params'], false);
        end
        function d = load(label, mode)
            m = TestRef.read_name_values([TestRef.ref() '/rv_extra_' label '_' mode '.txt']);
            d = containers.Map('KeyType', 'char', 'ValueType', 'any');
            ks = m.keys();
            for i = 1:numel(ks)
                e = m(ks{i});
                v = str2double(strsplit(strtrim(strrep(e.raw, 'Infinity', 'Inf'))));   % sscanf and str2double do not read Infinity
                n = min(numel(v), numel(TestRvExtra.NAMES_X));
                nm = TestRvExtra.NAMES_X(1:n); vv = v(1:n);
                d(ks{i}) = cell2struct(num2cell(vv(:)), nm(:), 1);
            end
        end
        function check(tc, res, f, names, what)
            for k = 1:numel(names)
                n = names{k};
                got = res.(n); want = f.(n);
                if isinf(want) || isnan(want)
                    tc.assertTrue((isinf(got) && sign(got) == sign(want)) || (isnan(got) && isnan(want)), ...
                        sprintf('%s %s: MATLAB %g, Fortran %g', what, n, got, want));
                    continue
                end
                TestRef.assertClose(tc, got, want, TestRvExtra.PRINT, 0, [what ' ' n]);
            end
        end
        function out = lines_of(text)
            out = regexp(text, '\r?\n', 'split');
            out = out(~cellfun(@isempty, strtrim(out)));
        end
        function r = pop(q, rep)
            q('k') = q('k') + 1;
            r = rep{q('k')};
        end
        function tf = same_tokens(a, b)
            tf = numel(a) == numel(b) && all(cellfun(@(x, y) isequal(strsplit(strtrim(x)), strsplit(strtrim(y))), a, b));
        end
    end
    methods (Test)
        function dur4n_block(tc, dlabel)
            p = TestRvExtra.params(dlabel);
            d = TestRvExtra.load(dlabel, 'dur4n');
            keys = d.keys();
            F = @single;
            for i = 1:numel(keys)
                f = d(keys{i});
                parts = strsplit(keys{i}, '_');
                kind = parts{1}; im = str2double(parts{2}); ir = str2double(parts{3});
                mag = 4.5 + im; dist = 20.0 * ir ^ 2;
                if strcmp(kind, 'gm')
                    run = smsim.setup_run(p, mag, dist, 'rrup', 0.0, 'iaorins', 1, 'idva', str2double(parts{4}));
                    perosc = 0.0;
                else
                    perosc = double(F(0.1) * F(7.0 ^ (str2double(parts{4}) - 1)));
                    run = smsim.setup_run(p, mag, dist, 'rrup', 0.0, 'iaorins', 2, 'idva', 0, 'damp', 0.05);
                    run.fosc = double(F(1.0) / F(perosc));
                end
                res = smsim.motion_from_moments(run, perosc, f.amom0, f.amom1, f.amom2, f.amom4, [], true);
                if abs(f.gmsim - TestRv.YNULL) < 1e-4, continue, end
                names = [TestRv.CHECKED TestRvExtra.DUR4N];
                if strcmp(kind, 'gm'), names = names(~strncmp(names, 'avib', 4)); end   % not set for iaorins 1
                TestRvExtra.check(tc, res, f, names, [dlabel ' ' keys{i}]);
                tc.assertTrue(res.pk_dk_2_dur4n_trms > 0 && res.ane_dur4n_trms >= 1.002);
            end
        end
        function dur4n_off_by_default_is_ynull(tc)
            p = TestRvExtra.params('ena_osc4');
            d = TestRvExtra.load('ena_osc4', 'dur4n');
            f = d('gm_1_1_2');
            run = smsim.setup_run(p, 5.5, 20.0, 'rrup', 0.0, 'iaorins', 1, 'idva', 2);
            res = smsim.motion_from_moments(run, 0.0, f.amom0, f.amom1, f.amom2, f.amom4);
            for k = 1:numel(TestRvExtra.DUR4N)
                tc.assertEqual(single(res.(TestRvExtra.DUR4N{k})), single(-9.99));
            end
        end
        function stale_osc_crrctn_no_branch(tc)
            p = TestRvExtra.params('ena_osc1');
            d = TestRvExtra.load('ena_osc1', 'stale');
            common = smsim.RvCommon();
            f = d('valid');
            run = smsim.setup_run(p, 5.0, 20.0, 'rrup', 0.0, 'iaorins', 2, 'idva', 0, 'damp', 0.05); run.fosc = 1 / 0.5;
            res = smsim.motion_from_moments(run, 0.5, f.amom0, f.amom1, f.amom2, f.amom4, common);
            TestRvExtra.check(tc, res, f, TestRv.CHECKED, 'valid');
            valid = res;
            p6 = p; p6.osc_crrctn = 6;
            f6 = d('osc6_after_valid');
            run = smsim.setup_run(p6, 5.0, 20.0, 'rrup', 0.0, 'iaorins', 2, 'idva', 0, 'damp', 0.05); run.fosc = 1 / 0.2;
            res = smsim.motion_from_moments(run, 0.2, f6.amom0, f6.amom1, f6.amom2, f6.amom4, common);
            tc.assertTrue(res.trms == valid.trms && res.avib == valid.avib, 'stale values of the previous call');
            TestRvExtra.check(tc, res, f6, {'trms', 'avib', 'durex', 'rms_from_get_motion', 'gmsim'}, 'osc6_after_valid');
            f6b = d('osc6_again');   % M 6, 50 km: stale again, but now from the osc6 call (same trms)
            run = smsim.setup_run(p6, 6.0, 50.0, 'rrup', 0.0, 'iaorins', 2, 'idva', 0, 'damp', 0.05); run.fosc = 1 / 2.0;
            res = smsim.motion_from_moments(run, 2.0, f6b.amom0, f6b.amom1, f6b.amom2, f6b.amom4, common);
            tc.assertTrue(res.trms == valid.trms);
            TestRvExtra.check(tc, res, f6b, {'trms', 'avib', 'rms_from_get_motion', 'gmsim'}, 'osc6_again');
        end
        function osc_crrctn_6_as_first_call_is_zero_duration(tc)
            p = TestRvExtra.params('ena_osc1'); p.osc_crrctn = 6;
            f = TestRvExtra.load('ena_osc1', 'fresh');
            f = f('osc6_first');
            run = smsim.setup_run(p, 5.0, 20.0, 'rrup', 0.0, 'iaorins', 2, 'idva', 0, 'damp', 0.05); run.fosc = 1 / 0.5;
            res = smsim.motion_from_moments(run, 0.5, f.amom0, f.amom1, f.amom2, f.amom4, smsim.RvCommon());
            tc.assertTrue(res.trms == 0.0 && res.avib == 0.0 && f.trms == 0.0);
            tc.assertTrue(isinf(res.gmsim) && isinf(f.gmsim));
        end
        function gm_rv_iaorins3(tc, ilabel)
            p = TestRvExtra.params(ilabel);
            d = TestRvExtra.load(ilabel, 'iaorins3');
            fup = smsim.get_fup(p.fm, p.akappa, p.amp_cutoff);
            cases = {'wwssn_5_20', 5.0, 20.0; 'wwssn_65_60', 6.5, 60.0};
            for k = 1:2
                f = d(cases{k, 1});
                run = smsim.setup_run(p, cases{k, 2}, cases{k, 3}, 'rrup', 0.0, 'iaorins', 3, 'idva', 2, 'damp', 0.05);
                res = smsim.gm_rv(run, fup, -2.0);
                TestRvExtra.check(tc, res, f, TestRv.CHECKED(~strcmp(TestRv.CHECKED, 'arias_rv')), [ilabel ' ' cases{k, 1}]);
                TestRef.assertClose(tc, f.fosc, 0.5 * (1.0 + 1.0 / 0.75), 1e-6, 0, 'fosc');
            end
        end
        function screen_messages_out_of_table(tc)
            p = TestRvExtra.params('ena_osc4');
            fup = smsim.get_fup(p.fm, p.akappa, p.amp_cutoff);
            out = evalc(['for mc = [8.5 20.0; 5.0 3000.0]''' newline ...
                '  for idva = 1:2, smsim.gm_rv(smsim.setup_run(p, mc(1), mc(2), ''rrup'', 0.0, ''iaorins'', 1, ''idva'', idva), fup); end' newline ...
                '  smsim.gm_rv(smsim.setup_run(p, mc(1), mc(2), ''rrup'', 0.0, ''iaorins'', 2, ''idva'', 0, ''damp'', 0.05), fup, 0.5);' newline ...
                'end']);
            got = TestRvExtra.lines_of(out);
            want = TestRvExtra.lines_of(fileread([TestRef.ref() '/rv_extra_ena_osc4_edge.out']));
            tc.assertEqual(numel(got), 4); tc.assertEqual(numel(want), 4);
            for i = 1:4
                tc.assertTrue(isequal(strsplit(strtrim(got{i})), strsplit(strtrim(want{i}))), sprintf('\nMATLAB : %s\nFortran: %s', got{i}, want{i}));
            end
        end
        function amom_rv_and_derivs_direct(tc)
            % amom_rv (the four spectral moments, adaptive integration) and derivs (its integrand) called on their own.
            p = TestRvExtra.params('ena_osc4');
            fup = smsim.get_fup(p.fm, p.akappa, p.amp_cutoff);
            run = smsim.setup_run(p, 5.5, 30.0, 'rrup', 0.0, 'iaorins', 1, 'idva', 2);
            m = TestRef.read_name_values([TestRef.ref() '/rv_extra_ena_osc4_amom.txt']);
            got = arrayfun(@(i) smsim.amom_rv(i, run, fup, p.eps_int), [0 1 2 4]);
            TestRef.assertClose(tc, got, TestRef.num(m, 'amom_rv'), TestRvExtra.PRINT, 0, 'amom_rv');
            pairs = [0.75 0; 2.25 1; 8.25 2; 0.0 4];
            gd = arrayfun(@(k) double(smsim.derivs(pairs(k, 1), 0.0, run, pairs(k, 2))), 1:4);
            TestRef.assertClose(tc, gd, TestRef.num(m, 'derivs'), TestRvExtra.PRINT, 0, 'derivs');
        end
        function get_fup_override_prompt(tc, fupcase)
            % get_fup with the override prompt that is commented out in the Fortran, against a copy of the Fortran source
            % with those lines uncommented (build_rv_extra.sh): screen lines, file line and returned value.
            replies = struct('fup_no', {{''}}, 'fup_yes', {{'y', '12.5'}}, 'fup_Y', {{'Y', '  7.25'}});
            rep = replies.(fupcase);
            q = containers.Map({'k'}, {0});   % a handle that counts the replies given
            ask = @() TestRvExtra.pop(q, rep);
            p = TestRvExtra.params('ena_osc1');
            fn = [tempname() '.txt'];
            fid = fopen(fn, 'w');
            fup = 0;
            out = evalc('fup = smsim.get_fup(p.fm, p.akappa, p.amp_cutoff, fid, ask);');
            fclose(fid);
            got_nu = TestRvExtra.lines_of(fileread(fn)); delete(fn);
            want = TestRvExtra.lines_of(fileread([TestRef.ref() '/rv_extra_' fupcase '.out']));
            tc.assertTrue(TestRvExtra.same_tokens(TestRvExtra.lines_of(out), want), sprintf('screen:\n%s', out));
            want_nu = TestRvExtra.lines_of(fileread([TestRef.ref() '/rv_extra_' fupcase '_fup_nu.txt']));
            tc.assertTrue(TestRvExtra.same_tokens(got_nu, want_nu), 'file line');
            m = TestRef.read_name_values([TestRef.ref() '/rv_extra_' fupcase '_fup.txt']);
            TestRef.assertClose(tc, fup, TestRef.num(m, 'fup'), TestRvExtra.PRINT, 0, 'fup');
        end
        function screen_warnings_for_negative_arg1_and_arg2(tc)
            % get_motion prints a warning when 1 - m1^2/(m0 m2) or 1 - xi^2 is negative and sets the value to 0. The Fortran
            % cannot be driven with chosen moments, so the lines are compared with the same two write statements run in
            % test_closeout.for (mode argwarn) for arg1 = -0.21 (m0 = 1, m1 = 1.1, m2 = 1, m4 = 4) and arg2 = -3 (m2 = 2,
            % m0 = m4 = 1). With xi > 1 the peak-factor integral then fails, as it does in Fortran (error message).
            p = TestRvExtra.params('ena_osc4');
            want = TestRvExtra.lines_of(fileread([TestRef.ref() '/closeout_argwarn.out']));
            run = smsim.setup_run(p, 5.0, 20.0, 'rrup', 0.0, 'iaorins', 1, 'idva', 2);
            res = [];
            out = evalc('res = smsim.motion_from_moments(run, 0.0, 1.0, 1.1, 1.0, 4.0);');
            tc.assertEqual(res.deltay, 0.0);
            tc.assertEqual(TestRvExtra.lines_of(out), want(1));
            ME = [];
            out = evalc('try, smsim.motion_from_moments(run, 0.0, 1.0, 0.5, 2.0, 1.0); catch ME, end');
            tc.assertNotEmpty(ME);
            tc.assertEqual(ME.identifier, 'smsim:FortranStop:Runtime');
            got = TestRvExtra.lines_of(out);
            tc.assertEqual(got{1}, want{2});
        end
    end
end
