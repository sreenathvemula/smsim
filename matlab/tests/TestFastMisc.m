classdef TestFastMisc < matlab.unittest.TestCase
    %TESTFASTMISC  examples/fast/ratios_of_loop_program_output.m (smsim.fast.NumberRecords and the sprintf row formatter) against the
    %   gfortran files of reference/data/ratios, as test_ratios_of_loop_program_output of python/tests/test_fast_programs.py, and the
    %   decision about reff and crustal_amps_interpolate.
    %   * ratios: every case of reference/harness/ratios_ctl (the column files of the loop programs, and hand-made files for the
    %     list-directed read and for the output edge cases). Every output file must have the Fortran tokens, line by line, with no
    %     tolerance (the ratios are single divisions on the same inputs), and the screen messages must be in the Fortran screen
    %     output. The fast program reads plain numbers with sscanf and formats with sprintf where that gives the Fortran text, and
    %     passes every other line to smsim.Records and smsim.ffmt.
    %   * reff and crustal_amps_interpolate: the exact programs take 5 ms and 1 to 7 ms on the test cases (the log lines give
    %     the measured times, best of 3), against 30 to 60 ms for the start of a gfortran process: they are fast enough and have no
    %     fast version. The test measures them and fails if one takes more than 0.5 s.
    properties (Constant)
        RUNTIME_ERRORS = {'r_nofile1', 'r_nofile2'}
        STOPS = {'r_badprog', 'r_prog0', 'r_baddate'}
    end
    properties (TestParameter)
        case_name = TestFastMisc.case_names()
    end
    methods (Static)
        function c = case_names()
            d = dir([FastRef.harness() '/ratios_ctl/*.ctl']);
            c = sort(cellfun(@(s) s(1:end - 4), {d.name}, 'UniformOutput', false));
        end
        function s = squash(text)
            s = strjoin(strsplit(strtrim(text)), ' ');
        end
        function t = tokens(path)
            ln = FastRef.splitlines(FastRef.read(path));
            t = cellfun(@(l) strsplit(strtrim(l)), ln, 'UniformOutput', false);
        end
    end
    methods (Test)
        function ratios_of_loop_program_output(tc, case_name)
            if strcmp(case_name, 'r_same_names')
                tc.assumeFail('summary and output file have one name: gfortran writes both units into one file at overlapping byte positions, which is not reproduced');
            end
            fo = [FastRef.ref() '/ratios/' case_name];
            tc.assertTrue(isfolder(fo), 'run reference/harness/build_ratios.sh first');
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            inputs = FastRef.list_names([FastRef.ref() '/ratios/inputs']);
            for i = 1:numel(inputs), copyfile([FastRef.ref() '/ratios/inputs/' inputs{i}], tmp); end
            copyfile([FastRef.harness() '/ratios_ctl/' case_name '.ctl'], tmp);
            ME = []; out = '';
            try
                out = evalc('FastRef.call(''ratios_of_loop_program_output'', [case_name ''.ctl''], tmp)');
            catch ME
            end
            screen = TestFastMisc.squash(FastRef.read([fo '/screen.txt']));
            if ismember(case_name, TestFastMisc.STOPS)
                tc.assertNotEmpty(ME);
                tc.assertTrue(strncmp(ME.identifier, 'smsim:FortranStop', 17), ME.identifier);
                tc.assertTrue(contains(screen, TestFastMisc.squash(ME.message)), ['not in the Fortran screen: ' ME.message]);
            elseif ismember(case_name, TestFastMisc.RUNTIME_ERRORS)
                tc.assertNotEmpty(ME);
                tc.assertEqual(ME.identifier, 'smsim:Records:eof');
                tc.assertTrue(contains(screen, 'End of file'));
            else
                tc.assertEmpty(ME, 'the run stopped');
            end
            ln = FastRef.splitlines(out);
            for i = 1:numel(ln)
                if ~isempty(strtrim(ln{i}))
                    tc.verifyTrue(contains(screen, TestFastMisc.squash(ln{i})), ['screen line not in the Fortran screen: ' ln{i}]);
                end
            end
            skip = [inputs {[case_name '.ctl'], 'screen.txt'}];
            d = dir(fo); want = sort({d(~[d.isdir]).name}); want = want(~ismember(want, skip));
            d = dir(tmp); mine = sort({d(~[d.isdir]).name}); mine = mine(~ismember(mine, [inputs {[case_name '.ctl']}]));
            tc.assertEqual(mine, want, 'files written');
            for i = 1:numel(want)
                tc.verifyEqual(TestFastMisc.tokens(fullfile(tmp, want{i})), TestFastMisc.tokens([fo '/' want{i}]), [case_name '/' want{i}]);
            end
        end
        function number_records_read_like_records(tc)
            % plain numbers, a skip, D exponents and the end of the file: the same values as smsim.Records; an irregular file goes
            % to smsim.Records and gives its values
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            f1 = fullfile(tmp, 'plain.txt');
            fid = fopen(f1, 'w'); fprintf(fid, 'header\nheader 2\n 1.5 2.25 -3 4.0E+2 7\n0.1 2 3 4D1 8 9\n'); fclose(fid);
            a = smsim.fast.NumberRecords.from_file(f1); b = smsim.Records.from_file(f1);
            a.skip(2); b.skip(2);
            for k = 1:3
                [x, okx] = a.read_reals(4); [y, oky] = b.read_reals(4);
                tc.verifyEqual(okx, oky);
                tc.verifyEqual(x(1:4), y(1:4));
            end
            f2 = fullfile(tmp, 'irregular.txt');
            fid = fopen(f2, 'w'); fprintf(fid, 'h\n 1 2 3 4\n 5,6,,8\n 2*7 1 1\n'); fclose(fid);
            a = smsim.fast.NumberRecords.from_file(f2); b = smsim.Records.from_file(f2);
            a.skip(1); b.skip(1);
            for k = 1:4
                [x, okx] = a.read_reals(4); [y, oky] = b.read_reals(4);
                tc.verifyEqual(okx, oky);
                if okx, tc.verifyEqual(x(1:4), y(1:4)); end
            end
            tc.verifyError(@() smsim.fast.NumberRecords.from_file(f1).skip(9), 'smsim:Records:eof');
        end
        function ratios_timing_against_the_exact_program(tc)
            % a column file of 600 lines of tmrsk_loop_rv_drvr output copied from the test inputs, read and written by both programs
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            for f = {'rv_full_a.col', 'rv_full_b.col'}
                lines = FastRef.splitlines(FastRef.read([FastRef.ref() '/ratios/inputs/' f{1}]));
                body = lines(4:end);
                big = [lines(1:3), repmat(body, 1, 12)];
                fid = fopen(fullfile(tmp, f{1}), 'w'); fprintf(fid, '%s\n', big{:}); fclose(fid);
            end
            copyfile([FastRef.harness() '/ratios_ctl/r_rv_full.ctl'], tmp);
            old = cd([FastRef.root() '/matlab/examples']);
            try
                evalc('ratios_of_loop_program_output(''r_rv_full.ctl'', tmp)'); tic; evalc('ratios_of_loop_program_output(''r_rv_full.ctl'', tmp)'); t_exact = toc;
            catch ME
                cd(old); rethrow(ME);
            end
            cd(old);
            exact_out = FastRef.read(fullfile(tmp, 'r_rv_full.out'));
            evalc('FastRef.call(''ratios_of_loop_program_output'', ''r_rv_full.ctl'', tmp)'); tic; evalc('FastRef.call(''ratios_of_loop_program_output'', ''r_rv_full.ctl'', tmp)'); t_fast = toc;
            fast_out = FastRef.read(fullfile(tmp, 'r_rv_full.out'));
            tc.verifyEqual(TestFastMisc.squash(fast_out), TestFastMisc.squash(exact_out));
            tc.log(1, sprintf('MEASURED ratios 12 x 48 records: exact %.2f s, fast %.2f s', t_exact, t_fast));
            tc.verifyLessThan(t_fast, t_exact);
        end
        function reff_and_crustal_amps_are_fast_enough_without_a_fast_version(tc)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            old = cd([FastRef.root() '/matlab/examples']); cl2 = onCleanup(@() cd(old)); %#ok<NASGU>
            worst = 0;
            names = {'wc_s', 'm7_140b'};
            for k = 1:numel(names)
                f = [FastRef.ref() '/reff_runs/c_' names{k} '.ctl'];
                if ~isfile(f), continue, end
                copyfile(f, tmp);
                t = Inf;
                for r = 1:3, tic; evalc('reff(fullfile(tmp, [''c_'' names{k} ''.ctl'']), tmp, false);'); t = min(t, toc); end
                tc.log(1, sprintf('MEASURED reff %s: %.3f s', names{k}, t)); worst = max(worst, t);
            end
            copyfile([FastRef.ref() '/crustal_amps_runs/amps_*.txt'], tmp);
            for nm = {'ca_01', 'ca_07'}
                f = [FastRef.ref() '/crustal_amps_runs/c_' nm{1} '.ctl'];
                if ~isfile(f), continue, end
                copyfile(f, tmp);
                t = Inf;
                for r = 1:3, tic; evalc('crustal_amps_interpolate(fullfile(tmp, [''c_'' nm{1} ''.ctl'']), tmp);'); t = min(t, toc); end
                tc.log(1, sprintf('MEASURED crustal_amps_interpolate %s: %.3f s', nm{1}, t)); worst = max(worst, t);
            end
            tc.verifyLessThan(worst, 0.5);
        end
    end
end
