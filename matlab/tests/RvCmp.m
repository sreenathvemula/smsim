classdef RvCmp
    %RVCMP  Helpers of the random-vibration driver tests (not a test class): whole-file token comparison, as _cmp.py,
    %   _drv1cmp.py and _loopcmp.py compare the summary and column files, and the staging of a case in a temporary folder.
    %   compare_text(tc, got, want, what, ulps): both texts are split in lines (the timing lines are dropped) and in
    %   tokens. Every line must have the tokens of the Fortran line, and every token must be the same text, except that two
    %   decimal numbers may differ by at most ulps units of the last printed digit of the Fortran token (default 0: the same
    %   text). The Python tests allowed 1.001 units in the loop programs because 42 of several thousand numbers differed;
    %   the REAL peak factors and BT12 functions of the MATLAB port remove that difference.
    properties (Constant)
        SKIP = {'Date:', 'Time Start:', 'Time Stop:', 'Elapsed time', 'Total elapsed time'}
    end
    methods (Static)
        function txt = read(path)
            fid = fopen(path, 'r');
            if fid < 0, error('RvCmp:open', 'cannot open %s', path); end
            c = onCleanup(@() fclose(fid)); %#ok<NASGU>
            txt = fread(fid, inf, 'uint8=>char')';
        end
        function lines = splitlines(txt)
            lines = regexp(txt, '\r\n|\n|\r', 'split');
            if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end
        end
        function lines = keep(txt, skip)
            if nargin < 2, skip = RvCmp.SKIP; end
            lines = RvCmp.splitlines(txt);
            drop = false(size(lines));
            for i = 1:numel(lines)
                t = strtrim(lines{i});
                for k = 1:numel(skip)
                    if strncmp(t, skip{k}, numel(skip{k})), drop(i) = true; end
                end
            end
            lines = lines(~drop);
        end
        function u = ulp(tok)
            t = upper(tok);
            k = find(t == 'E', 1);
            if ~isempty(k)
                mant = t(1:k - 1); ex = str2double(t(k + 1:end));
                d = find(mant == '.', 1);
                if isempty(d), nd = 0; else, nd = numel(mant) - d; end
                u = 10 ^ (ex - nd);
                return
            end
            d = find(t == '.', 1);
            if ~isempty(d), u = 10 ^ -(numel(t) - d); else, u = 1; end
        end
        function v = num(tok)
            t = strrep(strrep(tok, 'D', 'E'), 'd', 'e');
            m = regexp(t, '^([+-]?\d*\.?\d+)([+-]\d{3})$', 'tokens', 'once');
            if ~isempty(m), t = [m{1} 'E' m{2}]; end
            if isempty(regexp(t, '^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$', 'once')), v = NaN; return, end
            v = str2double(t);
        end
        function compare_text(tc, got, want, what, ulps, skip)
            if nargin < 5 || isempty(ulps), ulps = 0; end
            if nargin < 6, skip = RvCmp.SKIP; end
            g = RvCmp.keep(got, skip); w = RvCmp.keep(want, skip);
            tc.verifyEqual(numel(g), numel(w), sprintf('%s: %d lines in MATLAB, %d in Fortran', what, numel(g), numel(w)));
            if numel(g) ~= numel(w), return, end
            nbad = 0;
            for n = 1:numel(g)
                ta = strsplit(strtrim(g{n})); tb = strsplit(strtrim(w{n}));
                if isequal(ta, {''}), ta = {}; end
                if isequal(tb, {''}), tb = {}; end
                if numel(ta) ~= numel(tb)
                    tc.verifyFail(sprintf('%s line %d: %d tokens in MATLAB, %d in Fortran\n%s\n%s', what, n, numel(ta), numel(tb), g{n}, w{n}));
                    nbad = nbad + 1; if nbad > 5, return, end
                    continue
                end
                for k = 1:numel(ta)
                    x = ta{k}; y = tb{k};
                    if strcmp(x, y), continue, end
                    xv = RvCmp.num(x); yv = RvCmp.num(y);
                    ok = false;
                    if ~isnan(xv) && ~isnan(yv) && ulps > 0 && any(y == '.') && any(x == '.')
                        ok = abs(xv - yv) <= ulps * RvCmp.ulp(y);
                    end
                    if ~ok
                        tc.verifyFail(sprintf('%s line %d token %d: MATLAB %s, Fortran %s\n%s\n%s', what, n, k, x, y, g{n}, w{n}));
                        nbad = nbad + 1; if nbad > 5, return, end
                    end
                end
            end
        end
        function names = output_files(refdir, inputs, extra_skip)
            d = dir(refdir);
            names = {d(~[d.isdir]).name};
            names = names(~ismember(names, [inputs extra_skip]));
            names = sort(names);
        end
        function names = list_names(folder)
            d = dir(folder);
            names = {d(~[d.isdir]).name};
        end
        function c = copy_inputs(src, dst)
            c = RvCmp.list_names(src);
            for i = 1:numel(c), copyfile(fullfile(src, c{i}), dst); end
        end
        function [ME, tmp] = run_loop_case(fn, group, name)
            %RUN_LOOP_CASE  Copy the shared inputs and the control file of a loop-program case into a new temporary
            %   folder, run fn(<name>.ctl, folder) and return the exception it threw (or []) and the folder.
            hdir = [TestRef.harness() '/loops_ctl'];
            tmp = tempname();
            mkdir(tmp);
            RvCmp.copy_inputs([hdir '/inputs'], tmp);
            copyfile([hdir '/' group '/' name '.ctl'], tmp);
            ME = [];
            try
                evalc('fn([name ''.ctl''], tmp)');
            catch ME
            end
        end
        function compare_loop_case(tc, group, name, tmp, ulps)
            %COMPARE_LOOP_CASE  Every file the Fortran program wrote must exist in tmp with the same tokens, and no other.
            hdir = [TestRef.harness() '/loops_ctl'];
            fo = [TestRef.ref() '/loops/' group '/' name];
            inputs = RvCmp.list_names([hdir '/inputs']);
            skip = {[name '.ctl'], 'screen.txt'};
            want = RvCmp.output_files(fo, inputs, skip);
            mine = RvCmp.output_files(tmp, inputs, skip);
            tc.verifyEqual(mine, want, sprintf('%s/%s: files written', group, name));
            for i = 1:numel(want)
                if ~ismember(want{i}, mine), continue, end
                RvCmp.compare_text(tc, RvCmp.read(fullfile(tmp, want{i})), RvCmp.read(fullfile(fo, want{i})), ...
                    [group '/' name '/' want{i}], ulps);
            end
        end
        function check_stop(tc, ME, group, name)
            tc.assertNotEmpty(ME, 'the run did not stop');
            tc.assertTrue(strncmp(ME.identifier, 'smsim:FortranStop', 17), ['not a Fortran stop: ' ME.identifier ' ' ME.message]);
            screen = strjoin(strsplit(strtrim(RvCmp.read([TestRef.ref() '/loops/' group '/' name '/screen.txt']))), ' ');
            lines = RvCmp.splitlines(ME.message);
            for i = 1:numel(lines)
                if isempty(strtrim(lines{i})), continue, end
                tc.verifyTrue(contains(screen, strjoin(strsplit(strtrim(lines{i})), ' ')), ...
                    sprintf('"%s" is not in the Fortran screen output', lines{i}));
            end
        end
        function rm(folder)
            %RM  Remove a temporary folder, ignoring a file that another process (an indexer) still holds.
            try, rmdir(folder, 's'); catch, end
        end
        function [ME, out] = run_driver(fn, varargin)
            %RUN_DRIVER  Call fn(varargin{:}) capturing the screen output; ME is the exception it threw, or [].
            ME = []; out = '';
            try
                out = evalc('fn(varargin{:})');
            catch ME
                % evalc loses the output printed before an error: the message of a Fortran stop holds it
            end
        end
    end
end
