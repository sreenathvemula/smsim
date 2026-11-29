classdef TestRatios < matlab.unittest.TestCase
    %TESTRATIOS  ratios_of_loop_program_output (examples/ratios_of_loop_program_output.m, smsim.ratio_row) against the
    %   gfortran build of the original program (reference/harness/build_ratios.sh), as test_ratios.py.
    %   The column files that the program reads were written by the Fortran loop programs tmrsk_loop_rv_drvr (less and full
    %   output, pga and pgv rows, NaN rows), tmrsk_loop_td_drvr and fmrsk_loop_fas_drvr, plus hand-made files for the
    %   list-directed read (commas, null values, r*c, "/", short records, D exponents, NaN, Infinity, a bad token) and for the
    %   output edge cases (numsrc over 99, ratios that overflow the f9.4 field, y_f1 < 0).
    %   Every output file is compared token by token and must be identical: the ratios are single-precision divisions on
    %   the same inputs, so no tolerance is needed. Screen messages of the program are compared after collapsing blanks.
    properties (TestParameter)
        case_name = TestRatios.case_names()
    end
    properties (Constant)
        RUNTIME_ERRORS = {'r_nofile1', 'r_nofile2'}
        STOPS = {'r_badprog', 'r_prog0', 'r_baddate'}
    end
    methods (Static)
        function c = case_names()
            d = dir([TestRef.harness() '/ratios_ctl/*.ctl']);
            c = sort(cellfun(@(s) s(1:end - 4), {d.name}, 'UniformOutput', false));
        end
        function s = squash(text)
            s = strjoin(strsplit(strtrim(text)), ' ');
        end
        function t = tokens(path)
            ln = RvCmp.splitlines(RvCmp.read(path));
            t = cellfun(@(l) strsplit(strtrim(l)), ln, 'UniformOutput', false);
        end
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function test_case(tc, case_name)
            if strcmp(case_name, 'r_same_names')
                tc.assumeFail(['summary and output file have one name: gfortran writes both units into one file at overlapping ' ...
                    'byte positions, which is not reproduced (stated in the Python port too)']);
            end
            fo = [TestRef.ref() '/ratios/' case_name];
            tc.assertTrue(isfolder(fo), 'run reference/harness/build_ratios.sh first');
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            inputs = RvCmp.list_names([TestRef.ref() '/ratios/inputs']);
            for i = 1:numel(inputs), copyfile([TestRef.ref() '/ratios/inputs/' inputs{i}], tmp); end
            copyfile([TestRef.harness() '/ratios_ctl/' case_name '.ctl'], tmp);
            [ME, out] = RvCmp.run_driver(@ratios_of_loop_program_output, [case_name '.ctl'], tmp);
            screen = TestRatios.squash(RvCmp.read([fo '/screen.txt']));
            if ismember(case_name, TestRatios.STOPS)
                tc.assertNotEmpty(ME);
                tc.assertTrue(strncmp(ME.identifier, 'smsim:FortranStop', 17), ME.identifier);
                tc.assertTrue(contains(screen, TestRatios.squash(ME.message)), ['not in the Fortran screen: ' ME.message]);
            elseif ismember(case_name, TestRatios.RUNTIME_ERRORS)
                tc.assertNotEmpty(ME);
                tc.assertEqual(ME.identifier, 'smsim:Records:eof');
                tc.assertTrue(contains(screen, 'End of file'));
            else
                tc.assertEmpty(ME, 'the run stopped');
            end
            ln = RvCmp.splitlines(out);
            for i = 1:numel(ln)
                if ~isempty(strtrim(ln{i}))
                    tc.verifyTrue(contains(screen, TestRatios.squash(ln{i})), ['screen line not in the Fortran screen: ' ln{i}]);
                end
            end
            skip = [inputs {[case_name '.ctl'], 'screen.txt'}];
            want = RvCmp.output_files(fo, skip, {});
            mine = RvCmp.output_files(tmp, [inputs {[case_name '.ctl']}], {});
            tc.assertEqual(mine, want, 'files written');
            for i = 1:numel(want)
                tc.verifyEqual(TestRatios.tokens(fullfile(tmp, want{i})), TestRatios.tokens([fo '/' want{i}]), [case_name '/' want{i}]);
            end
        end
        function cases_cover_every_branch(tc)
            % The Fortran outputs of the cases contain what each branch writes.
            out = @(name) fileread([TestRef.ref() '/ratios/' name '/' name '.out']);
            scr = @(name) fileread([TestRef.ref() '/ratios/' name '/screen.txt']);
            tc.verifyTrue(contains(out('r_hm_edge'), 'Infinity') && contains(out('r_hm_edge'), 'NaN') && contains(out('r_hm_edge'), '**'));
            tc.verifyTrue(contains(out('r_hm_edge'), '-999.0000'));
            tc.verifyTrue(contains(out('r_fas_d'), '9.999'));   % which_program = 3 sets damp = 9.999
            tc.verifyTrue(contains(out('r_rv_pga'), 'NaN'));    % pga and pgv rows (per <= 0) with NaN intensity measures
            tc.verifyTrue(contains(scr('r_per_mismatch'), 'per_f2, per_f1'));
            tc.verifyTrue(contains(scr('r_m_mismatch'), 'm_f2, m_f1'));
            tc.verifyTrue(contains(scr('r_rjb_mismatch'), 'rjb_f2, rjb_f1'));
            tc.verifyTrue(contains(scr('r_rps_mismatch'), 'rps_f2, rps_f1'));
        end
        function listread_matches_fortran(tc)
            % READ(unit,*,iostat=status) (dum(i), i=1,6) on odd records, one read per block of the Fortran output.
            blocks = RvCmp.splitlines(RvCmp.read([TestRef.ref() '/ratios/listread.txt']));
            r = smsim.Records.from_file([TestRef.harness() '/ratios_ctl/listread_in.txt']);
            r.skip(0);
            r.skip(-3);
            n = 0;
            for i = 1:2:numel(blocks)
                head = strsplit(strtrim(blocks{i}));
                k = str2double(head{2}); status = str2double(head{4});
                want = TestRatios.numbers(blocks{i + 1});
                [got, ok] = r.read_reals(6);
                tc.assertEqual(status == 0, ok, sprintf('read %d', k));
                for j = 1:6
                    g = single(got(j)); w = single(want(j));
                    tc.verifyTrue((isnan(g) && isnan(w)) || g == w, sprintf('read %d: %g vs %g', k, got(j), want(j)));
                end
                n = n + 1;
            end
            tc.assertEqual(n, 15);
        end
        function skip_past_end_raises(tc)
            r = smsim.Records.from_file([TestRef.harness() '/ratios_ctl/listread_in.txt']);
            tc.verifyError(@() r.skip(1000), 'smsim:Records:eof');
        end
        function ratio_row(tc)
            a = struct('y', 3.0);
            tc.verifyEqual(smsim.ratio_row(a, struct('y', 2.0)), double(single([1.5 2 / 3 2.25 4 / 9])), 'AbsTol', 1e-6);
            tc.verifyEqual(smsim.ratio_row(struct('y', -1.0), struct('y', 2.0)), [-999 -999 -999 -999]);
        end
    end
    methods (Static, Access = private)
        function v = numbers(line)
            t = strsplit(strtrim(line));
            v = zeros(1, numel(t));
            for i = 1:numel(t)
                s = strrep(t{i}, 'Infinity', 'Inf');
                v(i) = str2double(s);
            end
        end
    end
end
