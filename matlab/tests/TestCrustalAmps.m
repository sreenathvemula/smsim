classdef TestCrustalAmps < matlab.unittest.TestCase
    %TESTCRUSTALAMPS  smsim.crustal_amps_interpolate_function and examples/crustal_amps_interpolate.m against the original
    %   crustal_amps_interpolate_function.for and crustal_amps_interpolate.for, as test_crustal_amps.py.
    %   References (reference/harness/build_standalone.sh):
    %     reference/data/crustal_amps_fn.txt     the function on a frequency grid, all four interpolation types
    %     reference/data/crustal_amps_runs/      the original program on the control files c_<case>.ctl: the output file
    %                                            out_<case>.txt and the screen text stdout_<case>.txt
    %   Every REAL value equals the Fortran value bit for bit. The program writes CRLF line ends like gfortran on Windows, so
    %   the output files are compared byte for byte.
    properties (TestParameter)
        ca_case = TestReff.cases('crustal_amps_cases.list')
    end
    methods (TestClassSetup)
        function add_paths(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Static)
        function runs = runs_dir()
            runs = [TestRef.ref() '/crustal_amps_runs'];
        end
        function [famp, amp] = table(name)
            rec = smsim.Records.from_file([TestCrustalAmps.runs_dir() '/' name]);
            rec.skipcmnt();
            v = rec.read_list('i'); n = v{1};
            famp = zeros(n, 1, 'single'); amp = famp;
            for i = 1:n
                v = rec.read_list('ff'); famp(i) = v{1}; amp(i) = v{2};
            end
        end
        function copy_tables(tmp)
            t = dir([TestCrustalAmps.runs_dir() '/amps_*.txt']);
            for i = 1:numel(t), copyfile(fullfile(t(i).folder, t(i).name), fullfile(tmp, t(i).name)); end
        end
        function [txt, err, res] = run_capture(ctl, tmp)
            err = []; res = [];
            txt = evalc('try, res = crustal_amps_interpolate(ctl, tmp); catch ME, err = ME; end');
        end
    end
    methods (Test)
        function function_all_types_and_tables(tc)
            names = {'amps_a.txt', 'amps_b.txt', 'amps_c.txt'};
            tabs = cell(1, 3);
            for k = 1:3, [f, a] = TestCrustalAmps.table(names{k}); tabs{k} = {f, a}; end
            L = TestReff.lines_of([TestRef.ref() '/crustal_amps_fn.txt']);
            n = 0;
            for i = 1:numel(L)
                if ~strncmp(L{i}, 'CAF ', 4), continue, end
                r = strsplit(strtrim(L{i}));
                it = str2double(r{2}); ityp = str2double(r{3});
                f = single(str2double(r{4})); ref = single(str2double(r{5}));
                got = single(smsim.crustal_amps_interpolate_function(f, tabs{it}{1}, tabs{it}{2}, ityp));
                if got ~= ref
                    tc.verifyFail(sprintf('table %d type %d f %.9g: got %.9g, want %.9g', it, ityp, f, got, ref));
                end
                n = n + 1;
            end
            tc.verifyEqual(n, 2128);
        end
        function function_ends_and_bad_type(tc)
            famp = single([1 2 4]); amp = single([3 5 4]);
            tc.verifyEqual(smsim.crustal_amps_interpolate_function(0.5, famp, amp, 1), 3);
            tc.verifyEqual(smsim.crustal_amps_interpolate_function(1.0, famp, amp, 4), 3);
            tc.verifyEqual(smsim.crustal_amps_interpolate_function(4.0, famp, amp, 2), 4);
            tc.verifyEqual(smsim.crustal_amps_interpolate_function(9.0, famp, amp, 3), 4);
            tc.verifyError(@() smsim.crustal_amps_interpolate_function(1.5, famp, amp, 5), 'smsim:crustal_amps:type');
            % namps shorter than the table: the table is cut there
            tc.verifyEqual(smsim.crustal_amps_interpolate_function(3.0, famp, amp, 1, 2), 5);
        end
        function program_output_matches_fortran(tc, ca_case)
            name = ca_case{1}; expect = ca_case{2};
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            runs = TestCrustalAmps.runs_dir();
            TestCrustalAmps.copy_tables(tmp);
            ctl = fullfile(tmp, ['c_' name '.ctl']);
            copyfile([runs '/c_' name '.ctl'], ctl);
            outname = ['out_' name '.txt'];
            [txt, err, res] = TestCrustalAmps.run_capture(ctl, tmp);
            switch expect
                case 'stop'
                    tc.verifyFalse(isfile([runs '/' outname]));
                    tc.verifyNotEmpty(err);
                    tc.verifyEqual(err.identifier, 'smsim:FortranStop:Value');
                    tc.verifyFalse(isfile(fullfile(tmp, outname)));
                case 'interp5'
                    tc.verifyNotEmpty(err);
                    tc.verifyEqual(err.identifier, 'smsim:FortranStop:Value');
                otherwise
                    tc.verifyEmpty(err);
                    if ~isempty(err), disp(getReport(err)); end
                    ref = TestReff.clean_lines(fileread([runs '/' outname]));
                    tc.verifyEqual(numel(res.freq), sscanf(ref{5}(find(ref{5} == ' ', 1, 'last'):end), '%d'));
            end
            if ~strcmp(expect, 'stop')
                tc.verifyEqual(TestReff.read_bytes(fullfile(tmp, outname)), TestReff.read_bytes([runs '/' outname]), [name ' output file (bytes)']);
            end
            % screen text: all but the prompt line
            sref = TestReff.clean_lines(fileread([runs '/stdout_' name '.txt']));
            tc.verifyEqual(TestReff.clean_lines(txt), sref(2:end), [name ' screen lines']);
        end
        function program_requires_valid_frequency_line(tc)
            % The shipped control file puts 0.005 100 50 where nfreqs, freq_start, freq_stop belong. The Fortran program ends with
            % a run time error (nfreqs = 0.005 is not an integer; checked by running it on this change of c_ca_01.ctl).
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            TestCrustalAmps.copy_tables(tmp);
            text = strrep(fileread([TestCrustalAmps.runs_dir() '/c_ca_01.ctl']), '50 0.005 100', '0.005 100 50');
            ctl = fullfile(tmp, 'bad.ctl');
            fid = fopen(ctl, 'w'); fwrite(fid, text); fclose(fid);
            [~, err] = TestCrustalAmps.run_capture(ctl, tmp);
            tc.verifyNotEmpty(err);
            tc.verifyEqual(err.identifier, 'smsim:Records:bad');
        end
        function example_default_control_file_and_missing_file(tc)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            TestCrustalAmps.copy_tables(tmp);
            copyfile([TestCrustalAmps.runs_dir() '/c_ca_07.ctl'], fullfile(tmp, 'crustal_amps_interpolate.ctl'));
            old = cd(tmp);
            restore = onCleanup(@() cd(old));
            evalc('crustal_amps_interpolate();');
            tc.verifyEqual(TestReff.read_bytes(fullfile(tmp, 'out_ca_07.txt')), ...
                TestReff.read_bytes([TestCrustalAmps.runs_dir() '/out_ca_07.txt']));
            txt = evalc('r = crustal_amps_interpolate(''nope.ctl'');');
            tc.verifyEqual(strtrim(txt), '******* CONTROL FILE nope.ctl DOES NOT EXIST *******');
            tc.verifyEmpty(r);
            clear restore
        end
        function tables_larger_than_the_fortran_arrays_are_read_and_used(tc)
            % Fortran holds 2000 table points and 10000 output frequencies. The port sizes both from the input: a table of 2501
            % points with amp = 2 f, interpolated linearly at 10001 output frequencies, gives amp = 2 f.
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            n = 2501;
            fid = fopen(fullfile(tmp, 'big.txt'), 'w');
            fprintf(fid, '!h\n %d\n', n);
            for i = 1:n, fprintf(fid, ' %g %g\n', i, 2 * i); end
            fclose(fid);
            base = fileread([TestCrustalAmps.runs_dir() '/c_ca_01.ctl']);
            ctl = strrep(strrep(base, 'amps_a.txt', 'big.txt'), '50 0.005 100', '10001 1.5 2000');
            fid = fopen(fullfile(tmp, 'a.ctl'), 'w'); fwrite(fid, ctl); fclose(fid);
            evalc('res = crustal_amps_interpolate(fullfile(tmp, ''a.ctl''), tmp);');
            L = TestReff.clean_lines(fileread(fullfile(tmp, 'out_ca_01.txt')));
            rows = L(~strncmp(L, '!', 1)); rows = rows(2:end);
            tc.verifyEqual(numel(rows), 10001);
            v = cell2mat(cellfun(@(s) sscanf(s, '%f')', rows(:), 'UniformOutput', false));
            tc.verifyEqual(v(1, 1), 1.5, 'RelTol', 1e-6);
            tc.verifyEqual(v(end, 1), 2000, 'RelTol', 1e-6);
            tc.verifyEqual(v(:, 3), 2 * v(:, 1), 'RelTol', 1e-4);   % the file has five significant digits
            tc.verifyEqual(numel(res.freq), 10001);
            tc.verifyEqual(smsim.crustal_amps_interpolate_function(1234.5, 1:n, 2 * (1:n), 1), 2469);
        end
    end
end
