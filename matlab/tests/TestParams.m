classdef TestParams < matlab.unittest.TestCase
    %TESTPARAMS  smsim.read_params against the original get_params (reference/harness/test_get_params.for), as
    %   test_params.py and test_params_msgs.py. Fortran is single precision and read_params keeps the values as read
    %   (double), so values are compared with rtol 1e-5 and atol 1e-6 as in the Python test. c3t_f_ff, a difference of
    %   nearly equal terms (5.587935e-9), is computed in single in the Fortran order and compared to 1e-6 relative.
    properties (Constant)
        RTOL = 1e-5
        ATOL = 1e-6
        STRINGS = {'title', 'wna_trms4osc_pars_file_name', 'ena_trms4osc_pars_file_name'}
    end
    properties (TestParameter)
        casename = {'ena_td', 'ena_rv', 'stafford_opt_td', 'stafford_conv_td', 'ofr_td', 'wna_acr_td', 'wna_xfff_td'}
        variant = TestParams.variant_labels()
        msgcase = {'co_date_old', 'co_nlines7', 'co_hcut3'}
        nslopecase = {'co_nslope2', 'co_nslope6', 'co_nslope12'}
    end
    methods (Static)
        function c = variant_labels()
            f = dir([TestRef.ref() '/get_params_v_*.txt']);
            c = cell(1, numel(f));
            for i = 1:numel(f), c{i} = f(i).name(numel('get_params_') + 1:end - 4); end
        end
        function [path, tdflag] = case_path(name)
            P = [TestRef.smsim() '/params_and_pars_files/'];
            switch name
                case 'ena_td', path = [TestRef.smsim() '/run_ena/ena.params']; tdflag = true;
                case 'ena_rv', path = [TestRef.ref() '/ena_abs_pars.params']; tdflag = false;
                case 'stafford_opt_td', path = [P 'stafford.optimal_model.params']; tdflag = true;
                case 'stafford_conv_td', path = [P 'stafford.convenience_model.params']; tdflag = true;
                case 'ofr_td', path = [P 'ofr.params']; tdflag = true;
                case 'wna_acr_td', path = [P 'wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params']; tdflag = true;
                case 'wna_xfff_td', path = [P 'wna.scf.xfff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params']; tdflag = true;
            end
        end
        function n = compare_all(tc, p, ref, skipbt)
            n = 0;
            keys = ref.keys();
            for i = 1:numel(keys)
                name = keys{i};
                if any(strcmp(name, TestParams.STRINGS))
                    got = p.(name);
                    want = strtrim(ref(name).raw);
                    tc.verifyEqual(strtrim(got), want, name);
                    n = n + 1;
                    continue
                end
                if skipbt && (strncmp(name, 'wna_', 4) || strncmp(name, 'ena_', 4)), continue, end
                tc.assertTrue(isfield(p, name), ['Fortran value ' name ' has no Params field']);
                got = double(p.(name)(:))';
                want = TestRef.num(ref, name);
                TestRef.assertClose(tc, got, want, tc.RTOL, tc.ATOL, name);
                n = n + 1;
            end
        end
    end
    methods (Test)
        function read_params_matches_fortran(tc, casename)
            [path, tdflag] = TestParams.case_path(casename);
            ref = TestRef.read_name_values([TestRef.ref() '/get_params_' casename '.txt']);
            p = TestRef.read_params_h(path, tdflag);
            n = TestParams.compare_all(tc, p, ref, true);
            tc.verifyGreaterThan(n, 80);
        end
        function ena_bt12_tables_match_fortran(tc)
            [path, tdflag] = TestParams.case_path('ena_rv');
            ref = TestRef.read_name_values([TestRef.ref() '/get_params_ena_rv.txt']);
            p = TestRef.read_params_h(path, tdflag);
            for which = {'wna', 'ena'}
                w = which{1};
                t = p.(['bt12' w]);
                tc.verifyEqual([t.nm t.nr], [TestRef.num(ref, [w '_nm']) TestRef.num(ref, [w '_nr'])]);
                TestRef.assertClose(tc, t.m, TestRef.num(ref, [w '_m']), tc.RTOL, 0, 'm');
                TestRef.assertClose(tc, t.logr, TestRef.num(ref, [w '_logr']), tc.RTOL, 1e-6, 'logr');
                for k = 1:7   % the Fortran dump runs magnitude fastest, i.e. column-major of (m, r)
                    ck = squeeze(t.c(k, :, :));
                    TestRef.assertClose(tc, ck(:), TestRef.num(ref, sprintf('%s_c%d', w, k)), tc.RTOL, 0, sprintf('c%d', k));
                end
                TestRef.assertClose(tc, t.td_rv_pga(:), TestRef.num(ref, [w '_pga']), tc.RTOL, 0, 'pga');
                TestRef.assertClose(tc, t.td_rv_pgv(:), TestRef.num(ref, [w '_pgv']), tc.RTOL, 0, 'pgv');
            end
        end
        function td_mode_does_not_load_bt12_tables(tc)
            p = smsim.read_params(TestParams.case_path('ena_td'), true);
            tc.verifyEmpty(p.bt12wna);
            tc.verifyEmpty(p.bt12ena);
        end
        function seed_kept_as_read(tc)
            p = smsim.read_params(TestParams.case_path('ena_td'), true);
            tc.verifyEqual(p.seed, 123.0);
            tc.verifyEqual(p.nsims, 800);
        end
        function wrong_date_is_rejected(tc)
            f = [tempname() '.params'];
            fid = fopen(f, 'w'); fprintf(fid, '!REVISION\n   01/01/20\n'); fclose(fid);
            c = onCleanup(@() delete(f));
            try
                evalc('smsim.read_params(f)');
                tc.verifyFail('no stop');
            catch ME
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Params');
                tc.verifyTrue(contains(ME.message, 'outdated'));
            end
            clear c
        end
        function read_params_variants_match_fortran(tc, variant)
            % working folder of the Fortran run: the copy of run_ena, or reference/harness for the rv_* variants
            if strncmp(variant, 'v_rv_', 5), wd = TestRef.harness(); else, wd = [TestRef.ref() '/smsim_inputs/run_ena']; end
            tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(wd));
            tok = regexp(variant(3:end), '^(.*)_(td|rv)$', 'tokens', 'once');
            ws = warning('off', 'smsim:read_params:nslope');
            cl = onCleanup(@() warning(ws));
            evalc('p = smsim.read_params([TestRef.ref() ''/variants/'' tok{1} ''.params''], strcmp(tok{2}, ''td''));');
            clear cl
            ref = TestRef.read_name_values([TestRef.ref() '/get_params_' variant '.txt']);
            TestParams.compare_all(tc, p, ref, true);
        end
        function variants_cover_every_get_params_branch(tc)
            seen = struct('numsource', [], 'istress', [], 'nlines', [], 'gsprd', [], 'fr1neg', [], 'osc', [], 'hcut', [], 'window', [], 'iran', []);
            labels = TestParams.variant_labels();
            for i = 1:numel(labels)
                d = TestRef.read_name_values([TestRef.ref() '/get_params_' labels{i} '.txt']);
                seen.numsource(end+1) = TestRef.num(d, 'numsource');
                seen.istress(end+1) = TestRef.num(d, 'istress_model');
                seen.nlines(end+1) = TestRef.num(d, 'nlines_f_ff');
                seen.gsprd(end+1) = TestRef.num(d, 'i_gsprd_option');
                seen.fr1neg(end+1) = TestRef.num(d, 'fr1') < 0;
                seen.osc(end+1) = TestRef.num(d, 'osc_crrctn');
                seen.hcut(end+1) = TestRef.num(d, 'itype_hcfilt');
                if isKey(d, 'indxwind')
                    seen.window(end+1) = TestRef.num(d, 'indxwind');
                    seen.iran(end+1) = TestRef.num(d, 'iran_type');
                end
            end
            tc.verifyTrue(isequal(unique(seen.numsource), 1:13));
            tc.verifyTrue(all(ismember(1:5, seen.istress)));
            tc.verifyTrue(all(ismember([0 1 2 3 999 1000], seen.nlines)));
            tc.verifyTrue(all(ismember(0:7, seen.gsprd)));
            tc.verifyTrue(all(ismember([0 1], seen.fr1neg)));
            tc.verifyTrue(all(ismember(0:5, seen.osc)));
            tc.verifyTrue(all(ismember(0:2, seen.hcut)));
            tc.verifyTrue(isequal(unique(seen.window), [0 1]) && isequal(unique(seen.iran), [0 1]));
        end
        function c3t_matches_float32_value(tc)
            % c3t_f_ff is 5.5879354e-9 in the Fortran build for the ENA f_ff lines (nlines_f_ff = 3), not zero.
            p = smsim.read_params(TestParams.case_path('ena_td'), true);
            want = TestRef.num(TestRef.read_name_values([TestRef.ref() '/get_params_ena_td.txt']), 'c3t_f_ff');
            tc.verifyLessThanOrEqual(abs(p.c3t_f_ff - want), 1e-6 * abs(want));
        end
        function bt12_table_larger_than_the_fortran_arrays_is_read_and_used(tc)
            % bt12osc.fi dimensions the tables 13 by 15. A 14 by 16 table is read in full, and at a table node the
            % interpolating functions return the value of the node (hand-computed from the coefficients).
            nm = 14; nr = 16;
            rs = RandStream('mt19937ar', 'Seed', 3);
            c = 0.5 + 1.5 * rand(rs, 7, nm, nr);
            pga = 1.0 + 0.1 * rand(rs, nm, nr);
            pgv = 1.0 + 0.1 * rand(rs, nm, nr);
            mags = 2.0 + 0.5 * (0:nm - 1);
            rps = 2.0 * 1.4 .^ (0:nr - 1);
            f = [tempname() '.pars'];
            fid = fopen(f, 'w');
            fprintf(fid, 'title\nnm, nr:\n%d %d\nheader\n', nm, nr);
            for i = 1:nr
                for j = 1:nm
                    vals = [mags(j), rps(i), c(:, j, i)', pga(j, i), pgv(j, i)];
                    fprintf(fid, '%s\n', strjoin(arrayfun(@(v) sprintf('%.17g', v), vals, 'UniformOutput', false), ' '));
                end
            end
            fclose(fid);
            cl = onCleanup(@() delete(f));
            bt = smsim.read_bt12(f);
            tc.verifyEqual([bt.nm bt.nr], [nm nr]);
            tc.verifyEqual(size(bt.c), [7 nm nr]);
            TestRef.assertClose(tc, bt.m, mags, 1e-14, 0, 'm');
            TestRef.assertClose(tc, bt.c(:), c(:), 1e-14, 0, 'c');
            TestRef.assertClose(tc, bt.td_rv_pgv(:), pgv(:), 1e-14, 0, 'pgv');
            TestRef.assertClose(tc, bt.logr, log10(double(single(rps))), 1e-6, 0, 'logr');
            j = 13; k = 15;   % nodes beyond the Fortran limits of 13 and 15 are not needed, but j + 1 and k + 1 exist
            got = smsim.drms_dex_f(0.3, mags(j), rps(k), 0.05, bt);
            cc = c(:, j, k);
            want = smsim.bt12osc_eval_eq(0.3, 0.05, cc(1), cc(2), cc(3), cc(4), cc(5), cc(6), cc(7));
            tc.verifyEqual(got, want, 'RelTol', 2e-6);
            tc.verifyEqual(smsim.bt12_td_rv_for_pga_or_pgv_f(mags(j), rps(k), bt.td_rv_pga, bt), pga(j, k), 'RelTol', 2e-6);
            clear cl
        end
        % ---- screen messages and stops of get_params (test_params_msgs.py) ---------------------------------------
        function stops_with_message(tc, msgcase)
            % the file name is echoed in the date message: as the Fortran driver received it, relative to reference/harness
            tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(TestRef.harness()));
            f = ['../data/variants/' msgcase '.params'];
            out = '';
            try
                out = evalc('smsim.read_params(f, true)');
                tc.verifyFail('no stop');
            catch ME
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Params');
                % evalc loses the output when the call throws, so rerun the printing part through fstop capture below
                out = ME.message;
            end
            want = strsplit(strtrim(fileread([TestRef.ref() '/params_msgs/' msgcase '.out'])), newline);
            got = strsplit(strtrim(out), newline);
            tc.verifyEqual(cellfun(@(s) strjoin(strsplit(strtrim(s)), ' '), got, 'UniformOutput', false), ...
                cellfun(@(s) strjoin(strsplit(strtrim(s)), ' '), want(:)', 'UniformOutput', false));
        end
        function missing_pars_file(tc)
            tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture([TestRef.ref() '/smsim_inputs/run_ena']));
            for case_ = {'co_wna_missing', 'co_ena_missing'}
                f = [TestRef.harness() '/../data/variants/' case_{1} '.params'];
                try
                    evalc('smsim.read_params(f, false)');
                    tc.verifyFail('no stop');
                catch ME
                    tc.verifyEqual(ME.identifier, 'smsim:FortranStop:ParsFileMissing');
                    want = strtrim(fileread([TestRef.ref() '/params_msgs/' case_{1} '.out']));
                    tc.verifyEqual(strtrim(ME.message), want);
                end
            end
        end
        function nslope_reset(tc, nslopecase)
            nsl = struct('co_nslope2', 4, 'co_nslope6', 4, 'co_nslope12', 12);
            f = [TestRef.harness() '/../data/variants/' nslopecase '.params'];
            ws = warning('off', 'smsim:read_params:nslope');
            cl = onCleanup(@() warning(ws));
            out = evalc('p = smsim.read_params(f, true);');
            tc.verifyEqual(p.nslope, nsl.(nslopecase));
            tc.verifyEqual(p.norder, nsl.(nslopecase) / 2);
            want = splitlines(fileread([TestRef.ref() '/params_msgs/' nslopecase '.out']));
            want = want(~strcmp(strtrim(want), '') & ~strcmp(strtrim(want), 'get_params returned'));
            got = splitlines(out);
            got = got(~strcmp(strtrim(got), ''));
            tc.verifyEqual(strtrim(got(:)), strtrim(want(:)));
            clear cl
        end
    end
end
