classdef TdCmp
    %TDCMP  Helpers of the time-domain test classes (not a test class): whole-file token comparison of the summary and
    %   column files, as _drv1cmp.py, _cmp.py and _loopcmp.py compare them, file reading and the case lists.
    %   compare_text(tc, got, want, what, opts): both texts are split in lines (the timing lines are dropped) and in
    %   tokens. Every line must have the tokens of the Fortran line. Tokens that differ as text must be numbers whose
    %   difference is at most max(rtol*|want| + atol, print_ulps units of the last printed digit). opts fields:
    %   rtol (default 0), rtol_of (function (n, k, wantTokens) -> rtol or []), atol (number or function
    %   (n, k, wantTokens) -> number), print_ulps (default 1.5), skip (cellstr of line prefixes, default TdCmp.SKIP),
    %   exact (true: every token must be equal as text).
    properties (Constant)
        SKIP = {'Date:', 'Time Start:', 'Time Stop:', 'Elapsed time', 'Total elapsed time'}
    end
    methods (Static)
        function r = root()
            r = TestRef.root();
        end
        function d = data()
            d = TestRef.ref();
        end
        function txt = read(path)
            fid = fopen(path, 'r');
            if fid < 0, error('TdCmp:open', 'cannot open %s', path); end
            c = onCleanup(@() fclose(fid));
            txt = fread(fid, inf, 'uint8=>char')';
        end
        function lines = splitlines(txt)
            lines = regexp(txt, '\r\n|\n|\r', 'split');
            if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end
        end
        function lines = keep(txt, skip)
            if nargin < 2, skip = TdCmp.SKIP; end
            lines = TdCmp.splitlines(txt);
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
            %NUM  Value of a Fortran numeric token (D exponents, 1.5-100 three-digit exponents, NaN, Infinity), NaN if not numeric.
            t = strrep(strrep(tok, 'D', 'E'), 'd', 'e');
            m = regexp(t, '^([+-]?\d*\.?\d+)([+-]\d{3})$', 'tokens', 'once');
            if ~isempty(m), t = [m{1} 'E' m{2}]; end
            tl = lower(t);
            if strcmp(tl, 'nan') || strcmp(tl, '+nan') || strcmp(tl, '-nan'), v = NaN; return, end
            if strcmp(tl, 'infinity') || strcmp(tl, 'inf') || strcmp(tl, '+infinity') || strcmp(tl, '+inf'), v = Inf; return, end
            if strcmp(tl, '-infinity') || strcmp(tl, '-inf'), v = -Inf; return, end
            if isempty(regexp(t, '^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$', 'once')), v = NaN; return, end
            v = str2double(t);
        end
        function compare_text(tc, got, want, what, opts)
            if nargin < 5, opts = struct(); end
            rtol = TdCmp.opt(opts, 'rtol', 0);
            print_ulps = TdCmp.opt(opts, 'print_ulps', 1.5);
            skip = TdCmp.opt(opts, 'skip', TdCmp.SKIP);
            atol = TdCmp.opt(opts, 'atol', 0);
            rtol_of = TdCmp.opt(opts, 'rtol_of', []);
            exact = TdCmp.opt(opts, 'exact', false);
            g = TdCmp.keep(got, skip); w = TdCmp.keep(want, skip);
            tc.verifyEqual(numel(g), numel(w), sprintf('%s: %d lines in MATLAB, %d in Fortran', what, numel(g), numel(w)));
            if numel(g) ~= numel(w), return, end
            for n = 1:numel(g)
                ta = strsplit(strtrim(g{n})); tb = strsplit(strtrim(w{n}));
                if isequal(ta, {''}), ta = {}; end
                if isequal(tb, {''}), tb = {}; end
                if numel(ta) ~= numel(tb)
                    tc.verifyFail(sprintf('%s line %d: %d tokens in MATLAB, %d in Fortran\n%s\n%s', what, n, numel(ta), numel(tb), g{n}, w{n}));
                    return
                end
                for k = 1:numel(ta)
                    x = ta{k}; y = tb{k};
                    if strcmp(x, y), continue, end
                    if exact
                        tc.verifyFail(sprintf('%s line %d token %d: MATLAB %s, Fortran %s\n%s\n%s', what, n, k, x, y, g{n}, w{n}));
                        return
                    end
                    xv = TdCmp.num(x); yv = TdCmp.num(y);
                    if isnan(xv) || isnan(yv) || isinf(xv) || isinf(yv)
                        tc.verifyFail(sprintf('%s line %d token %d: MATLAB %s, Fortran %s\n%s\n%s', what, n, k, x, y, g{n}, w{n}));
                        return
                    end
                    rt = rtol;
                    if ~isempty(rtol_of)
                        r2 = rtol_of(n, k - 1, tb);
                        if ~isempty(r2) && r2 ~= 0, rt = r2; end
                    end
                    if isa(atol, 'function_handle'), at = atol(n, k - 1, tb); else, at = atol; end
                    tol = max(rt * abs(yv) + at, print_ulps * TdCmp.ulp(y));
                    if abs(xv - yv) > tol
                        tc.verifyFail(sprintf('%s line %d token %d: MATLAB %s, Fortran %s (tolerance %.3g)\n%s\n%s', what, n, k, x, y, tol, g{n}, w{n}));
                        return
                    end
                end
            end
        end
        function v = opt(opts, name, default)
            if isfield(opts, name), v = opts.(name); else, v = default; end
        end
        function copy_params(src, dest)
            f = dir(fullfile(src, '*.params'));
            for i = 1:numel(f), copyfile(fullfile(f(i).folder, f(i).name), dest); end
            TestRef.stage_pars(dest);   % the params files name the pars files without a folder
        end
        function names = output_names(folder)
            f = dir(folder);
            names = {};
            for i = 1:numel(f)
                if f(i).isdir, continue, end
                [~, ~, e] = fileparts(f(i).name);
                if strcmp(e, '.params') || strcmp(e, '.pars') || strcmp(f(i).name, 'screen.txt'), continue, end
                names{end + 1} = f(i).name; %#ok<AGROW>
            end
            names = sort(names);
        end
        function lines = file_lines(path)
            lines = TdCmp.splitlines(TdCmp.read(path));
        end
        function m = read_name_values_cells(path)
            %READ_NAME_VALUES_CELLS  'name v1 v2 ...' lines: a struct name -> numeric row (first token kept as text in .raw).
            m = TestRef.read_name_values(path);
        end
        function [out, scr] = run_quiet(fn)
            %RUN_QUIET  Run fn() with the screen output captured: [error or [], screen text].
            out = [];
            scr = '';
            try
                scr = evalc('fn()');
            catch ME
                out = ME;
            end
        end
    end
end
