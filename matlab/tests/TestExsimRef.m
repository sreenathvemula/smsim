classdef TestExsimRef
    %TESTEXSIMREF  Helpers shared by the TestExsim classes: reference paths, reading Fortran reference files, running a case
    %   in a work folder and comparing text token by token. Not a test class. Python equivalents: tests/exsim/_exref.py and
    %   _exrun.py.
    methods (Static)
        function d = root()
            d = TestRef.root();
        end
        function d = ref()
            d = [TestRef.root() '/reference/data/exsim'];
        end
        function d = harness()
            d = [TestRef.root() '/reference/harness/exsim'];
        end
        function d = exsim_dir()
            d = TestRef.fortran_dir('EXSIM_FORTRAN_DIR', 'exsim_dmb');   % EXSIM_FORTRAN_DIR, else fortran/exsim_dmb or ../05_boore_software/exsim_dmb
        end
        function t = bytes(path)
            %BYTES  File content as a char row, one char per byte (no decoding). A reference file over 20 MB is stored as
            %   <name>.gz: it is read under its plain name when the plain file is absent.
            if ~isfile(path), t = TestRef.read_ref(path); return, end
            fid = fopen(path, 'r');
            if fid < 0, error('TestExsimRef:open', 'cannot open %s', path); end
            c = onCleanup(@() fclose(fid));
            t = fread(fid, inf, 'uint8=>char')';
        end
        function names = ref_names(folder)
            names = TestRef.ref_names(folder);
        end
        function t = text(path)
            %TEXT  File content with Windows line ends turned into newlines.
            t = strrep(TestExsimRef.bytes(path), sprintf('\r\n'), sprintf('\n'));
        end
        function w = words(path)
            %WORDS  The lines of a file as a cellstr (line ends removed, empty last line dropped).
            t = TestExsimRef.text(path);
            w = regexp(t, '\n', 'split');
            if ~isempty(w) && isempty(w{end}), w(end) = []; end
        end
        function r = read_values(path)
            %READ_VALUES  'name v1 v2 ...' lines as a struct of name -> cell of token cells (one per line with that name).
            r = struct();
            ln = TestExsimRef.words(path);
            for k = 1:numel(ln)
                t = regexp(strtrim(ln{k}), '\s+', 'split');
                if isempty(t) || isempty(t{1}), continue, end
                nm = matlab.lang.makeValidName(t{1});
                if ~isfield(r, nm), r.(nm) = {}; end
                r.(nm){end+1} = t(2:end);
            end
        end
        function v = tok(t)
            %TOK  The single value of a Fortran numeric token (D or E exponent, NaN, Infinity).
            t = strrep(strrep(t, 'D', 'E'), 'd', 'e');
            if strcmpi(t, 'NaN'), v = single(NaN);
            elseif strcmpi(t, 'Infinity') || strcmpi(t, '+Infinity') || strcmpi(t, 'Inf'), v = single(Inf);
            elseif strcmpi(t, '-Infinity') || strcmpi(t, '-Inf'), v = single(-Inf);
            else, v = smsim.strtof(t);
            end
            v = single(v);
        end
        function a = arr(tokens)
            %ARR  Single column of the values of a token cell.
            a = zeros(numel(tokens), 1, 'single');
            for k = 1:numel(tokens), a(k) = TestExsimRef.tok(tokens{k}); end
        end
        function r = tokens(text, skip_prefixes)
            %TOKENS  Non-blank lines of text as a cell of token cells, without the lines that start with a skip prefix.
            if nargin < 2, skip_prefixes = {}; end
            text = strrep(text, sprintf('\r\n'), sprintf('\n'));
            ln = regexp(text, '\n', 'split');
            r = {};
            for k = 1:numel(ln)
                t = regexp(strtrim(ln{k}), '\s+', 'split');
                if isempty(t) || isempty(t{1}), continue, end
                skip = false;
                s = strtrim(ln{k});
                for q = 1:numel(skip_prefixes)
                    if strncmp(s, skip_prefixes{q}, numel(skip_prefixes{q})), skip = true; end
                end
                if ~skip, r{end+1} = t; end %#ok<AGROW>
            end
        end
        function msg = compare_tokens(got, want, what, max_report)
            %COMPARE_TOKENS  '' if two token lists are equal token by token, else a message with the first differences.
            if nargin < 4, max_report = 6; end
            bad = {};
            if numel(got) ~= numel(want)
                bad{end+1} = sprintf('%d lines in MATLAB, %d in Fortran', numel(got), numel(want));
            end
            for n = 1:min(numel(got), numel(want))
                a = got{n}; b = want{n};
                if numel(a) ~= numel(b)
                    bad{end+1} = sprintf('line %d: %d tokens in MATLAB, %d in Fortran: %s / %s', n, numel(a), numel(b), strjoin(a(1:min(5, end))), strjoin(b(1:min(5, end)))); %#ok<AGROW>
                    continue
                end
                for k = 1:numel(a)
                    if ~strcmp(a{k}, b{k})
                        bad{end+1} = sprintf('line %d token %d: MATLAB %s, Fortran %s', n, k, a{k}, b{k}); %#ok<AGROW>
                    end
                end
            end
            msg = '';
            if ~isempty(bad)
                msg = sprintf('%s: %d differences, first: %s', what, numel(bad), strjoin(bad(1:min(max_report, end)), ' | '));
            end
        end
        function [work, screen, err] = run_in_folder(work, params_name, read_amps, stages, runner)
            %RUN_IN_FOLDER  Read the params file and run the program inside the folder work (the working folder for the run).
            %   Returns the screen text (evalc) and the MException that ended the run, or [].
            if nargin < 3, read_amps = true; end
            if nargin < 4, stages = []; end
            if nargin < 5, runner = 'exsim.run_exsim'; end
            old = cd(work);
            back = onCleanup(@() cd(old));
            err = [];
            screen = evalc('try, p_ = exsim.read_params(params_name, '''', read_amps); feval(runner, p_, ''.'', stages); catch ME_, err = ME_; end');
            clear back
            fclose('all');
        end
        function work = new_work(srcdir, filter_)
            %NEW_WORK  A fresh temporary folder holding a copy of the files of srcdir (those for which filter_(name) is true).
            work = tempname();
            mkdir(work);
            d = dir(srcdir);
            for k = 1:numel(d)
                if d(k).isdir, continue, end
                if nargin < 2 || filter_(d(k).name)
                    copyfile([srcdir '/' d(k).name], [work '/' d(k).name]);
                end
            end
            work = strrep(work, '\', '/');
        end
        function l = screen_lines(text, cut_at_runtime_error)
            %SCREEN_LINES  Non-blank lines without the gfortran note on floating-point flags, trailing blanks removed.
            %   With cut_at_runtime_error the text is cut at the first line of a Fortran run-time error report.
            if nargin < 2, cut_at_runtime_error = false; end
            text = strrep(text, sprintf('\r\n'), sprintf('\n'));
            ln = regexp(text, '\n', 'split');
            l = {};
            for k = 1:numel(ln)
                s = ln{k};
                if cut_at_runtime_error && ~isempty(regexp(s, '^(At line \d+ of file|Fortran runtime error|Program received signal)', 'once'))
                    break
                end
                if isempty(strtrim(s)) || strncmp(s, 'Note: The following floating-point exceptions', 45), continue, end
                l{end+1} = regexprep(s, '\s+$', ''); %#ok<AGROW>
            end
        end
    end
end
