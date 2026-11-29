classdef TestExsimCoverage < matlab.unittest.TestCase
    %TESTEXSIMCOVERAGE  matlab/COVERAGE_matlab_exsim.md is complete and current. Port of test_exsim_coverage.py.
    %   Every program, subroutine and function of exsim_dmb.for, exsim_dmb_included_subprograms.for and the .for files that the
    %   latter includes (icmpmx.for and rdrvaa.for, in the SMSIM source folder) has a row for its file. Every row names a routine
    %   of its file, MATLAB functions that exist and tests that exist (a Test method of a class in matlab/tests).
    methods (Static)
        function names = fortran_units(path)
            %FORTRAN_UNITS  Names (lower case) of the programs, subroutines and functions of a fixed-form source file.
            ln = regexp(fileread(path), '\r?\n', 'split');
            names = {};
            pat = '^\s*(?:(?:real|integer|double\s+precision|logical|complex|character)(?:\*\d+)?\s+)?(program|subroutine|function)\s+(\w+)';
            for k = 1:numel(ln)
                s = ln{k};
                if isempty(strtrim(s)) || any(s(1) == '*cC!') || startsWith(strtrim(s), '!'), continue, end
                s = strtok(s, '!');
                tk = regexp(s, pat, 'tokens', 'once', 'ignorecase');
                if ~isempty(tk), names{end+1} = lower(tk{2}); end %#ok<AGROW>
            end
        end
        function files = source_files()
            ex = TestExsimRef.exsim_dir();
            sm = [TestRef.smsim() '/source_code'];
            files = {[ex '/exsim_dmb.for'], [ex '/exsim_dmb_included_subprograms.for']};
            for k = 1:numel(files)
                ln = regexp(fileread(files{k}), '\r?\n', 'split');
                for q = 1:numel(ln)
                    m = regexp(ln{q}, '^\s*include\s+''([^'']+\.for)''', 'tokens', 'once', 'ignorecase');
                    if ~isempty(m) && ~any(cellfun(@(f) endsWith(f, ['/' m{1}]), files))
                        if isfile([ex '/' m{1}]), files{end+1} = [ex '/' m{1}]; %#ok<AGROW>
                        elseif isfile([sm '/' m{1}]), files{end+1} = [sm '/' m{1}]; %#ok<AGROW>
                        else, error('TestExsimCoverage:include', 'included file %s not found', m{1});
                        end
                    end
                end
            end
        end
        function rows = table_rows()
            %TABLE_ROWS  Rows of the first table (under the heading Routines): struct array routine, file, matlab (cell), tests (cell).
            text = fileread([TestRef.root() '/matlab/COVERAGE_matlab_exsim.md']);
            a = strfind(text, sprintf('\n## Routines\n'));
            b = strfind(text(a + 1:end), sprintf('\n## ')) + a;
            ln = regexp(text(a:b(1)), '\r?\n', 'split');
            rows = struct('routine', {}, 'file', {}, 'matlab', {}, 'tests', {});
            for k = 1:numel(ln)
                s = ln{k};
                if ~startsWith(s, '|') || startsWith(s, '|---') || startsWith(s, '| Fortran routine'), continue, end
                c = strtrim(strsplit(strtrim(s(2:end - 1)), ' | '));
                assert(numel(c) == 4, 'bad row: %s', s);
                rows(end+1) = struct('routine', c{1}, 'file', c{2}, 'matlab', {strsplit(c{3}, ', ')}, 'tests', {strsplit(c{4}, '<br>')}); %#ok<AGROW>
            end
        end
        function ok = function_exists(ref)
            if startsWith(ref, 'examples/')
                ok = isfile([TestRef.root() '/matlab/' ref]);
            else
                ok = ~isempty(which(ref));
            end
        end
        function ok = test_exists(t)
            parts = strsplit(t, '::');
            f = [TestRef.root() '/matlab/tests/' parts{1} '.m'];
            ok = numel(parts) == 2 && isfile(f) && ~isempty(regexp(fileread(f), ['\n\s*function\s+(?:\w+\s*=\s*)?' parts{2} '\s*\('], 'once'));
        end
    end
    methods (Test)
        function source_files_are_the_expected_ones(tc)
            files = TestExsimCoverage.source_files();
            [~, n, e] = cellfun(@fileparts, files, 'UniformOutput', false);
            tc.verifyEqual(strcat(n, e), {'exsim_dmb.for', 'exsim_dmb_included_subprograms.for', 'icmpmx.for', 'rdrvaa.for'});
            tc.verifyGreaterThanOrEqual(sum(cellfun(@(f) numel(TestExsimCoverage.fortran_units(f)), files)), 60);
        end

        function list_is_complete_and_current(tc)
            files = TestExsimCoverage.source_files();
            rows = TestExsimCoverage.table_rows();
            tc.verifyGreaterThanOrEqual(numel(rows), 60);
            covered = {};
            for k = 1:numel(rows)
                for f = strsplit(rows(k).file, ', '), covered{end+1} = [lower(rows(k).routine) '|' f{1}]; end %#ok<AGROW>
            end
            missing = {};
            units = struct();
            for k = 1:numel(files)
                [~, n, e] = fileparts(files{k});
                u = TestExsimCoverage.fortran_units(files{k});
                units.(matlab.lang.makeValidName([n e])) = u;
                for q = 1:numel(u)
                    if ~any(strcmp(covered, [u{q} '|' n e])), missing{end+1} = [u{q} ' (' n e ')']; end %#ok<AGROW>
                end
            end
            tc.verifyEmpty(missing, ['routines without a row: ' strjoin(missing, ', ')]);
            % no row names a routine that is not in its file
            bad = {};
            for k = 1:numel(rows)
                for f = strsplit(rows(k).file, ', ')
                    fld = matlab.lang.makeValidName(f{1});
                    if ~isfield(units, fld) || ~any(strcmp(units.(fld), lower(rows(k).routine)))
                        bad{end+1} = [rows(k).routine ' (' f{1} ')']; %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(bad, ['rows for routines that are not in the file: ' strjoin(bad, ', ')]);
            % no routine has two rows
            keys = arrayfun(@(r) [lower(r.routine) '|' r.file], rows, 'UniformOutput', false);
            tc.verifyEqual(numel(unique(keys)), numel(keys));
            % every row names existing MATLAB functions and tests
            nofun = {}; notest = {};
            for k = 1:numel(rows)
                if isempty(strtrim(rows(k).matlab{1})), nofun{end+1} = rows(k).routine; end %#ok<AGROW>
                for q = 1:numel(rows(k).matlab)
                    if ~TestExsimCoverage.function_exists(rows(k).matlab{q}), nofun{end+1} = [rows(k).routine ': ' rows(k).matlab{q}]; end %#ok<AGROW>
                end
                if isempty(strtrim(rows(k).tests{1})), notest{end+1} = [rows(k).routine ' has no test']; end %#ok<AGROW>
                for q = 1:numel(rows(k).tests)
                    if ~TestExsimCoverage.test_exists(rows(k).tests{q}), notest{end+1} = [rows(k).routine ': ' rows(k).tests{q}]; end %#ok<AGROW>
                end
            end
            tc.verifyEmpty(nofun, ['MATLAB functions that do not exist: ' strjoin(nofun, '; ')]);
            tc.verifyEmpty(notest, ['tests that do not exist: ' strjoin(notest, '; ')]);
        end
    end
end
