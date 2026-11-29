classdef TestAtsDrvr < matlab.unittest.TestCase
    %TESTATSDRVR  End to end: examples/a_ts_drvr.m against the Fortran a_ts_drvr outputs, as test_a_ts_drvr.py.
    %   (1) run_ena holds the .sum and .smc files that Boore's executable wrote for the ENA params at M5 and M6,
    %   R = 20 km, three simulations, seed 123. The MATLAB run uses a control file with the same content and writes into
    %   a temporary folder. Boore's executable is a different compiler build, so the tolerances are those of the Python
    %   test: te, peak accelerations, arithmetic mean and all smc header values except the peak values equal, geometric
    %   mean within one printed unit, smc header peak values relative 1.6e-5, series samples 7e-5 of the file peak
    %   (measured here as in Python: 6.2e-5 of the peak).
    %   (2) reference/data/ats_fortran/<case> holds the summary file and the smc files of the gfortran build of the
    %   original program for seven control files (harness/a_ts_drvr_ctl). Tolerance: none. Every token of the summary and
    %   every line of the smc files equals the Fortran text (measured maximum difference 0), because the time-domain
    %   series equal the Fortran series bit for bit (TestTdStages).
    properties (Constant)
        RUN = [TestRef.smsim() '/run_ena']
    end
    properties (TestParameter)
        mag = {5.0, 6.0}
        full_case = {'box_lowcut_m6', 'box_m5', 'dt01_m6_skip', 'ena_m5', 'ena_m6', 'exp_lowcut_m5', 'uniform_m5'}
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Static)
        function ctl = make_ctl(tmp, mg)
            text = fileread([TestAtsDrvr.RUN '/a_ts_drvr.ctl']);
            text = strrep(text, 'ena_m6.0_r20_', sprintf('ena_m%.1f_r20_', mg));
            text = strrep(text, ' 6.0 20.0', sprintf(' %.1f 20.0', mg));
            text = strrep(text, ' ena.params', [' ' TestAtsDrvr.RUN '/ena.params']);
            ctl = fullfile(tmp, 'a_ts_drvr.ctl');
            fid = fopen(ctl, 'w'); fwrite(fid, text); fclose(fid);
        end
        function out = parse_sum(path)
            text = fileread(path);
            m = regexp(text, 'nstart, nstop =\s+(\d+)\s+(\d+)', 'tokens', 'once');
            out.nstart = str2double(m{1}); out.nstop = str2double(m{2});
            m = regexp(text, 'npw2, te =\s+(\d+)\s+([\d.]+)', 'tokens', 'once');
            out.npw2 = str2double(m{1}); out.te = str2double(m{2});
            k1 = strfind(text, 'index'); k2 = strfind(text, 'arithmetic');
            block = text(k1(1) + 5:k2(1) - 1);
            rows = regexp(block, '^\s*(\d+)\s+([-+\d.Ee]+)\s*$', 'tokens', 'lineanchors');
            out.index = cellfun(@(c) str2double(c{1}), rows);
            out.pga = cellfun(@(c) str2double(c{2}), rows);
            m = regexp(text, 'arithmetic mean =\s+([-+\d.Ee]+)', 'tokens', 'once');
            out.arith = str2double(m{1});
            m = regexp(text, 'geometric mean =\s+([-+\d.Ee]+)', 'tokens', 'once');
            out.geom = str2double(m{1});
        end
        function d = read_smc(path)
            lines = TdCmp.splitlines(TdCmp.read(path));
            d.title = lines{1};
            d.text = lines(2:11);
            ints = zeros(1, 48);
            for i = 0:5
                ln = lines{12 + i};
                for k = 0:7, ints(i * 8 + k + 1) = str2double(ln(10 * k + 1:10 * k + 10)); end
            end
            reals = zeros(1, 50);
            for i = 0:9
                ln = lines{18 + i};
                for k = 0:4, reals(i * 5 + k + 1) = str2double(ln(15 * k + 1:15 * k + 15)); end
            end
            d.ints = ints; d.reals = reals;
            ncomm = ints(16);
            d.comments = lines(28:27 + ncomm);
            data = [];
            for i = 28 + ncomm:numel(lines)
                ln = lines{i};
                for k = 0:10:numel(ln) - 1
                    f = ln(k + 1:min(numel(ln), k + 10));
                    if ~isempty(strtrim(f)), data(end + 1) = str2double(f); end %#ok<AGROW>
                end
            end
            d.data = data;
            d.npts = ints(17);
        end
        function c = without(comments)
            keep = true(size(comments));
            for i = 1:numel(comments)
                if startsWith(comments{i}, '|   on ') || startsWith(comments{i}, '|    using control') || startsWith(comments{i}, '|    and params')
                    keep(i) = false;
                end
            end
            c = comments(keep);
        end
    end
    methods (Test)
        function summary_numbers_against_boore_run(tc, mag)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            ctl = TestAtsDrvr.make_ctl(tmp.Folder, mag);
            scr = evalc('res = a_ts_drvr(ctl, tmp.Folder);');
            want = TestAtsDrvr.parse_sum(sprintf('%s/a_ts_M%.1f.sum', TestAtsDrvr.RUN, mag));
            got = TestAtsDrvr.parse_sum(res.sum_file);
            tc.verifyEqual([got.nstart got.nstop got.npw2], [want.nstart want.nstop want.npw2]);
            tc.verifyEqual(got.te, want.te);
            tc.verifyEqual(got.index, want.index);   % same order of the three simulations by peak
            tc.verifyEqual(got.pga, want.pga);
            tc.verifyEqual(got.arith, want.arith);
            unit = 10 ^ (floor(log10(want.geom)) - 3);   % last printed digit of four significant digits
            tc.verifyLessThanOrEqual(abs(got.geom - want.geom), 1.01 * unit);
            % the unrounded peaks lie within half a printed unit of the printed peaks
            by_index = containers.Map(num2cell(want.index), num2cell(want.pga));
            for i = 1:3
                w = by_index(i);
                tc.verifyLessThanOrEqual(abs(double(res.pga(i)) - w), 0.5 * 10 ^ (floor(log10(abs(w))) - 3) * 1.001);
            end
        end
        function smc_files_against_boore_run(tc, mag)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            ctl = TestAtsDrvr.make_ctl(tmp.Folder, mag);
            scr = evalc('res = a_ts_drvr(ctl, tmp.Folder);');
            tc.assertEqual(numel(res.smc_files), 3);
            for k = 1:3
                name = sprintf('ena_m%.1f_r20_%05d.smc', mag, k);
                want = TestAtsDrvr.read_smc([TestAtsDrvr.RUN '/' name]);
                got = TestAtsDrvr.read_smc(fullfile(tmp.Folder, name));
                tc.verifyEqual(got.title, want.title);
                tc.verifyEqual(got.text(1:5), want.text(1:5));
                tc.verifyEqual(got.ints, want.ints);
                tc.verifyEqual([got.npts want.npts], [131072 131072]);
                peaks = [30 32];   % real_head(29 ... 32): the peak values come from the series (measured relative 1.57e-5)
                keep = setdiff(1:50, peaks);
                tc.verifyEqual(got.reals(keep), want.reals(keep));
                TestRef.assertClose(tc, got.reals(peaks), want.reals(peaks), 1.6e-5, 0, 'smc header peaks');
                tc.verifyEqual(TestAtsDrvr.without(got.comments), TestAtsDrvr.without(want.comments));
                pk = max(abs(want.data));
                tc.verifyLessThanOrEqual(max(abs(got.data - want.data)), 7e-5 * pk);   % measured 6.2e-5 of the peak
            end
        end
        function summary_file_whole(tc, full_case)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            F = [TestRef.ref() '/ats_fortran/' full_case];
            copyfile([TestRef.harness() '/a_ts_drvr_ctl/' full_case '.ctl'], fullfile(tmp.Folder, 'a_ts_drvr.ctl'));
            % the control file names the params file without a folder: the run folder holds a copy, as the Fortran run folder did
            pf = dir([F '/*.params']);
            for q = 1:numel(pf), copyfile([F '/' pf(q).name], tmp.Folder); end
            scr = evalc('res = a_ts_drvr(fullfile(tmp.Folder, ''a_ts_drvr.ctl''), tmp.Folder);');
            TdCmp.compare_text(tc, TdCmp.read(res.sum_file), TdCmp.read([F '/a_ts_drvr.sum']), full_case, struct('exact', true));
            % the smc files: same names, every line equal apart from the date, control file and params lines of the comments
            want = dir([F '/*.smc']);
            got_names = cellfun(@(f) [f(find(f == '\' | f == '/', 1, 'last') + 1:end)], res.smc_files, 'UniformOutput', false);
            tc.verifyEqual(sort(got_names), sort({want.name}));
            for k = 1:numel(want)
                a = TdCmp.splitlines(TdCmp.read([F '/' want(k).name]));
                b = TdCmp.splitlines(TdCmp.read(fullfile(tmp.Folder, want(k).name)));
                tc.assertEqual(numel(a), numel(b), want(k).name);
                skip = startsWith(a, '|   on ') | startsWith(a, '|    using control') | startsWith(a, '|    and params');
                bad = find(~strcmp(strtrim(a(:)), strtrim(b(:))) & ~skip(:), 3);
                tc.verifyEmpty(bad, sprintf('%s: first differing lines %s', want(k).name, mat2str(bad)));
            end
        end
    end
end
