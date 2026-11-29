classdef FastRef
    %FASTREF  Helpers of the TestFast* classes (not a test class): reference paths, staging of program inputs, running a
    %   program of examples/fast, and the token-by-token comparison of output files with measured maxima, as
    %   python/tests/_fast_cmp.py. The class has no dependence on TestRef or TdCmp, which other work edits.
    %   diff_stats(got, want, what, norm, ignore) returns the struct (rel, ulps, where): ulps is the largest difference of a
    %   numeric token in units of its last printed digit (the noise of printing), rel the largest relative difference among
    %   the tokens that differ by more than 1.001 printed units. norm 'col' divides by the largest |value| of the same token
    %   position in the Fortran file (series and Fourier spectra, which cross zero). ignore is a list of [line token] pairs
    %   (1-based line, 1-based token) that are not compared. Lines must agree in number and in tokens, and tokens that are not
    %   numbers must be equal. Lines that hold the date, the clock and the elapsed time are dropped.
    properties (Constant)
        SKIP = {'Date:', 'Time Start:', 'Time Stop:', 'Elapsed time', 'Total elapsed time'}
    end
    methods (Static)
        function d = root()
            d = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            d = strrep(d, '\', '/');
        end
        function d = ref()
            d = [FastRef.root() '/reference/data'];
        end
        function d = harness()
            d = [FastRef.root() '/reference/harness'];
        end
        function d = fast_examples()
            d = [FastRef.root() '/matlab/examples/fast'];
        end
        function d = fortran_dir()
            %FORTRAN_DIR  Boore's SMSIM folder: SMSIM_FORTRAN_DIR, else fortran/smsim in the repository, else ../05_boore_software/smsim.
            d = getenv('SMSIM_FORTRAN_DIR');
            if isempty(d)
                r = FastRef.root();
                c = {[r '/fortran/smsim'], [r '/../05_boore_software/smsim']};
                d = c{1};
                for k = 1:numel(c)
                    if isfolder(c{k}), d = c{k}; break, end
                end
            end
            d = strrep(d, '\', '/');
        end
        function d = gfortran_bin()
            %GFORTRAN_BIN  Folder of gfortran (its runtime DLLs): from GFORTRAN, else the first gfortran on the path, else ''.
            g = getenv('GFORTRAN');
            if isempty(g)
                [st, out] = system('where gfortran');
                if st == 0, g = strtrim(strtok(out, newline)); end
            end
            d = '';
            if ~isempty(g), d = strrep(fileparts(g), '\', '/'); end
        end
        function varargout = call(name, varargin)
            %CALL  Run examples/fast/<name> (the folder is the current folder during the call, so its function is the one run).
            old = cd(FastRef.fast_examples());
            cl = onCleanup(@() cd(old));
            [varargout{1:nargout}] = feval(name, varargin{:});
        end
        function f = handle(name)
            %HANDLE  Function handle that runs examples/fast/<name>.
            f = @(varargin) FastRef.call(name, varargin{:});
        end
        function txt = read(path)
            if ~isfile(path), txt = TestRef.read_ref(path); return, end   % over 20 MB: stored as .gz or .partN.gz
            fid = fopen(path, 'r');
            if fid < 0, error('FastRef:open', 'cannot open %s', path); end
            c = onCleanup(@() fclose(fid)); %#ok<NASGU>
            txt = fread(fid, inf, 'uint8=>char')';
        end
        function lines = splitlines(txt)
            lines = regexp(txt, '\r\n|\n|\r', 'split');
            if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end
        end
        function m = read_name_values(path)
            %READ_NAME_VALUES  'name v1 v2 ...' lines of a reference file: containers.Map name -> numeric row.
            lines = FastRef.splitlines(FastRef.read(path));
            m = containers.Map('KeyType', 'char', 'ValueType', 'any');
            for i = 1:numel(lines)
                if isempty(strtrim(lines{i})), continue, end
                tk = regexp(lines{i}, '^\s*(\S+)\s*(.*)$', 'tokens', 'once');
                m(tk{1}) = sscanf(tk{2}, '%f').';
            end
        end
        function p = read_params(path, tdflag)
            %READ_PARAMS  smsim.read_params with reference/harness as the current folder: the reference params files name their
            %   pars files relative to it (../data/smsim_inputs/run_ena/...).
            old = cd(FastRef.harness());
            cl = onCleanup(@() cd(old)); %#ok<NASGU>
            p = smsim.read_params(path, tdflag);
        end
        function stage_params(dest)
            %STAGE_PARAMS  Copy the params files of reference/data/drv1_params and the two Trms4osc pars files into dest.
            f = dir([FastRef.ref() '/drv1_params/*.params']);
            for i = 1:numel(f), copyfile(fullfile(f(i).folder, f(i).name), dest); end
            FastRef.stage_pars(dest);
        end
        function stage_pars(dest)
            f = dir([FastRef.ref() '/smsim_inputs/run_ena/*.pars']);
            for i = 1:numel(f), copyfile(fullfile(f(i).folder, f(i).name), dest); end
        end
        function stage_ena_rv(dest, name)
            %STAGE_ENA_RV  ena_abs_pars.params with the pars files named without a folder, as dest/name, plus the pars files.
            if nargin < 2, name = 'ena.v2.test.params'; end
            txt = fileread([FastRef.ref() '/ena_abs_pars.params']);
            txt = strrep(txt, '../data/smsim_inputs/run_ena/', '');
            fid = fopen([dest '/' name], 'w'); fwrite(fid, txt); fclose(fid);
            FastRef.stage_pars(dest);
        end
        function names = output_names(folder)
            %OUTPUT_NAMES  Sorted names of the files in folder except params files and the screen log.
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
        function names = list_names(folder)
            %LIST_NAMES  Sorted names of all files (no folders) in folder.
            f = dir(folder);
            names = sort({f(~[f.isdir]).name});
        end
        function rm(folder)
            try, rmdir(folder, 's'); catch, end %#ok<NOCOM>
        end
        function lines = keep(txt)
            lines = FastRef.splitlines(txt);
            drop = false(size(lines));
            for i = 1:numel(lines)
                t = strtrim(lines{i});
                for k = 1:numel(FastRef.SKIP)
                    if strncmp(t, FastRef.SKIP{k}, numel(FastRef.SKIP{k})), drop(i) = true; end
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
        function s = diff_stats(got, want, what, norm, ignore)
            %DIFF_STATS  See the class help. Raises an error when the files differ in structure.
            if nargin < 4, norm = ''; end
            if nargin < 5, ignore = zeros(0, 2); end
            g = FastRef.keep(got); w = FastRef.keep(want);
            if numel(g) ~= numel(w)
                error('FastRef:lines', '%s: %d lines in MATLAB, %d in Fortran', what, numel(g), numel(w));
            end
            toks_g = cellfun(@(x) FastRef.tokens(x), g, 'UniformOutput', false);
            toks_w = cellfun(@(x) FastRef.tokens(x), w, 'UniformOutput', false);
            colmax = [];
            if strcmp(norm, 'col')
                for n = 1:numel(w)
                    for k = 1:numel(toks_w{n})
                        v = FastRef.num(toks_w{n}{k});
                        if k > numel(colmax), colmax(k) = 0; end %#ok<AGROW>
                        if isfinite(v), colmax(k) = max(colmax(k), abs(v)); end %#ok<AGROW>
                    end
                end
            end
            rel = 0; ulps = 0; where = '';
            for n = 1:numel(g)
                ta = toks_g{n}; tb = toks_w{n};
                if numel(ta) ~= numel(tb)
                    error('FastRef:tokens', '%s line %d: token counts differ\n%s\n%s', what, n, g{n}, w{n});
                end
                for k = 1:numel(ta)
                    x = ta{k}; y = tb{k};
                    if strcmp(x, y) || (~isempty(ignore) && any(ignore(:, 1) == n & ignore(:, 2) == k)), continue, end
                    xv = FastRef.num(x); yv = FastRef.num(y);
                    if isnan(xv) || isnan(yv) || isinf(xv) || isinf(yv)
                        error('FastRef:token', '%s line %d: %s against %s', what, n, x, y);
                    end
                    d = abs(xv - yv);
                    ulps = max(ulps, d / FastRef.ulp(y));
                    if d > 1.001 * FastRef.ulp(y)
                        if strcmp(norm, 'col'), den = colmax(k); else, den = abs(yv); end
                        r = d / den;
                        if ~(den > 0), r = Inf; end
                        if r > rel, rel = r; where = sprintf('line %d token %d', n, k); end
                    end
                end
            end
            s = struct('rel', rel, 'ulps', ulps, 'where', where);
        end
        function t = tokens(line)
            t = strsplit(strtrim(line));
            if isequal(t, {''}), t = {}; end
        end
        function s = diff_files(got_path, want_path, what, norm, ignore)
            if nargin < 4, norm = ''; end
            if nargin < 5, ignore = zeros(0, 2); end
            s = FastRef.diff_stats(FastRef.read(got_path), FastRef.read(want_path), what, norm, ignore);
        end
        function check_stop(tc, ME, screen_path)
            %CHECK_STOP  The run stopped with a Fortran stop and every line of its message is in the Fortran screen output.
            tc.assertNotEmpty(ME, 'the run did not stop');
            tc.assertTrue(strncmp(ME.identifier, 'smsim:FortranStop', 17), ['not a Fortran stop: ' ME.identifier ' ' ME.message]);
            screen = strjoin(strsplit(strtrim(FastRef.read(screen_path))), ' ');
            lines = FastRef.splitlines(ME.message);
            for i = 1:numel(lines)
                if isempty(strtrim(lines{i})), continue, end
                tc.verifyTrue(contains(screen, strjoin(strsplit(strtrim(lines{i})), ' ')), ...
                    sprintf('"%s" is not in the Fortran screen output', lines{i}));
            end
        end
        function copy_inputs(src, dst)
            f = dir(src);
            for i = 1:numel(f)
                if ~f(i).isdir, copyfile(fullfile(src, f(i).name), dst); end
            end
        end
    end
end
