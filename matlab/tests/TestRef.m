classdef TestRef
    %TESTREF  Helpers shared by the test classes: reference paths, reading the Fortran reference files and comparing
    %   numbers. Not a test class.
    methods (Static)
        function d = root()
            d = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            d = strrep(d, '\', '/');
        end
        function d = ref()
            d = [TestRef.root() '/reference/data'];
        end
        function d = harness()
            d = [TestRef.root() '/reference/harness'];
        end
        function d = smsim()
            %SMSIM  Boore's SMSIM folder: SMSIM_FORTRAN_DIR, else fortran/smsim in the repository, else ../05_boore_software/smsim.
            d = TestRef.fortran_dir('SMSIM_FORTRAN_DIR', 'smsim');
        end
        function t = read_ref(path)
            %READ_REF  A reference file as a char row, one char per byte. A file over 20 MB is stored as <name>.gz or, when that
            %   is still over 20 MB, as parts <name>.part1.gz, <name>.part2.gz ... (gzip of whole lines, joined in order).
            if isfile(path)
                fid = fopen(path, 'r');
                c = onCleanup(@() fclose(fid)); %#ok<NASGU>
                t = fread(fid, inf, 'uint8=>char')';
                return
            end
            dd = fileparts(path);
            if isempty(dd), dd = '.'; end
            if isfile([path '.gz'])
                files = {[path '.gz']};
            else
                d = dir([path '.part*.gz']);
                if isempty(d), error('TestRef:open', 'cannot open %s', path); end
                k = cellfun(@(s) str2double(regexp(s, 'part(\d+)\.gz$', 'tokens', 'once')), {d.name});
                [~, o] = sort(k);
                files = fullfile(dd, {d(o).name});
            end
            t = '';
            for i = 1:numel(files)
                tmpd = tempname(); mkdir(tmpd);
                cz = onCleanup(@() rmdir(tmpd, 's')); %#ok<NASGU>
                gunzip(files{i}, tmpd);
                [~, base] = fileparts(files{i});
                fid = fopen(fullfile(tmpd, base), 'r');
                t = [t fread(fid, inf, 'uint8=>char')']; %#ok<AGROW>
                fclose(fid);
            end
        end
        function names = ref_names(folder)
            %REF_NAMES  Names of the files of a reference folder without the .gz or .partN.gz suffix (each name once).
            d = dir(folder);
            names = {d(~[d.isdir]).name};
            names = regexprep(names, '\.part\d+\.gz$', '');
            names = regexprep(names, '\.gz$', '');
            names = unique(names, 'stable');
        end
        function stage_pars(dest)
            %STAGE_PARS  Copy the two Trms4osc pars files into dest, the run folder of a program whose params file names them
            %   without a folder (the Fortran run folder held copies as well).
            f = dir([TestRef.ref() '/smsim_inputs/run_ena/*.pars']);
            for i = 1:numel(f), copyfile(fullfile(f(i).folder, f(i).name), dest); end
        end
        function stage_ena_rv_params(dest, name)
            %STAGE_ENA_RV_PARAMS  ena_abs_pars.params with the pars files named without a folder, as dest/name, plus the pars files.
            if nargin < 2, name = 'ena.v2.test.params'; end
            txt = fileread([TestRef.ref() '/ena_abs_pars.params']);
            txt = strrep(txt, '../data/smsim_inputs/run_ena/', '');
            fid = fopen([dest '/' name], 'w'); fwrite(fid, txt); fclose(fid);
            TestRef.stage_pars(dest);
        end
        function p = read_params_h(path, tdflag)
            %READ_PARAMS_H  smsim.read_params with reference/harness as the working folder, where the params files that the
            %   Fortran drivers read name their pars files (../data/smsim_inputs/run_ena/...).
            old = cd(TestRef.harness());
            cl = onCleanup(@() cd(old)); %#ok<NASGU>
            p = smsim.read_params(path, tdflag);
        end
        function d = fortran_dir(var, sub)
            d = getenv(var);
            if isempty(d)
                r = TestRef.root();
                c = {[r '/fortran/' sub], [r '/../05_boore_software/' sub]};
                d = c{1};
                for k = 1:numel(c)
                    if isfolder(c{k}), d = c{k}; break, end
                end
            end
            d = strrep(d, '\', '/');
        end
        function m = read_name_values(path)
            %READ_NAME_VALUES  Read 'name v1 v2 ...' lines: a containers.Map name -> struct(raw, num).
            txt = fileread(path);
            lines = regexp(txt, '\r?\n', 'split');
            m = containers.Map('KeyType', 'char', 'ValueType', 'any');
            for i = 1:numel(lines)
                ln = lines{i};
                if isempty(strtrim(ln)), continue, end
                tk = regexp(ln, '^\s*(\S+)\s*(.*)$', 'tokens', 'once');
                rest = tk{2};
                m(tk{1}) = struct('raw', rest, 'num', sscanf(rest, '%f')');
            end
        end
        function v = num(m, key)
            e = m(key);
            v = e.num;
        end
        function assertClose(tc, actual, expected, rtol, atol, what)
            %ASSERTCLOSE  |a - e| <= atol + rtol*|e| elementwise; NaN equals NaN, infinities must be equal.
            if nargin < 5 || isempty(atol), atol = 0; end
            if nargin < 6, what = ''; end
            actual = double(actual(:)); expected = double(expected(:));
            tc.assertEqual(numel(actual), numel(expected), ['size: ' what]);
            nanbad = isnan(actual) ~= isnan(expected);
            tc.assertFalse(any(nanbad), ['NaN pattern: ' what]);
            both = ~isnan(actual) & ~isnan(expected);
            infm = isinf(actual) | isinf(expected);
            tc.assertTrue(all(actual(both & infm) == expected(both & infm)), ['Infinity: ' what]);
            fin = both & ~infm;
            err = abs(actual(fin) - expected(fin));
            tol = atol + rtol * abs(expected(fin));
            bad = err > tol;
            if any(bad)
                k = find(bad, 1);
                ia = find(fin);
                tc.verifyFail(sprintf('%s: element %d: got %.9g, want %.9g (tolerance %.3g)', what, ia(k), actual(ia(k)), expected(ia(k)), tol(k)));
            end
        end
        function u = ulps(got, want)
            %ULPS  Distance in single steps between two arrays (0 for equal values, equal infinities and two NaN).
            got = single(got(:)); want = single(want(:));
            gi = double(typecast(got, 'int32')); wi = double(typecast(want, 'int32'));
            gi(gi < 0) = -2147483648 - gi(gi < 0);
            wi(wi < 0) = -2147483648 - wi(wi < 0);
            u = abs(gi - wi);
            same = got == want | (isnan(got) & isnan(want));
            u(same) = 0;
            bad = isnan(got) ~= isnan(want);
            u(bad) = 2^30;
        end
        function assertUlp(tc, got, want, maxulp, what)
            u = TestRef.ulps(got, want);
            [mx, k] = max(u);
            g = single(got(:)); w = single(want(:));
            if mx > maxulp
                tc.verifyFail(sprintf('%s: %d ulp at element %d, got %.9g want %.9g', what, mx, k, g(k), w(k)));
            end
        end
    end
end
