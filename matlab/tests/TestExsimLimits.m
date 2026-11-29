classdef TestExsimLimits < matlab.unittest.TestCase
    %TESTEXSIMLIMITS  Limits beyond the fixed Fortran array sizes, and more than 999 sites. Port of test_exsim_limits.py and
    %   test_exsim_extreme_sites.py.
    %   The Fortran program has fixed array sizes (3000 sites, 10 spreading segments, 6 path-duration hinges, 10 output
    %   frequencies, 500 response frequencies, 500 amplification-table points, 70000 samples in padding and MavroPapa). The
    %   MATLAB port has none. Each test runs an input beyond one of these sizes and compares it with an equivalent input that is
    %   inside the Fortran size: the same function written with more table points, or the same sites in a shorter list. The runs
    %   use one subfault, one simulation and a short record so that they stay small. For the site numbers: Fortran writes the site
    %   number with i3 (h_f0 and duration records, the parameters echo), i2 (the elapsed-time line), i4, i5 and i3.3 (the file
    %   names), so site 1000 and above print as *** and all of those sites would write the one file named s***. The MATLAB
    %   program widens a field, or the number in a file name, only when the site number needs more digits; every field and name
    %   that Fortran can write stays the same.
    properties (Constant)
        SITES_BASE = sprintf('  15              45\n  40            90\n stop\n')
        SPREADING_BASE = sprintf('    3\n      1.0 -1.3 0.0 6.5\n     70.0 +0.2 0.0 6.5\n    140.0 -0.5 0.0 6.5\n')
        HINGES_BASE = sprintf('    4\n    0.0 0.0\n   10.0 0.0\n   70.0 9.6\n  130.0 7.8\n')
    end
    methods (Static)
        function d = variants()
            d = [TestExsimRef.ref() '/run_variants'];
        end
        function t = base_text()
            t = TestExsimRef.text([TestExsimLimits.variants() '/base.params']);
        end
        function text = make_text(stem, changes)
            %MAKE_TEXT  The text of base.params for one subfault, one simulation and a 1 s pad, with the replaced blocks.
            %   changes is a struct whose fields are among the names below and hold the new text of that block.
            if nargin < 2, changes = struct(); end
            nf = sprintf(' 4 \n!frequency (-1.0, 99.0 for pgv, pga):\n -1.0 99.0 0.5 5.0\n');
            blocks = {
                'fault', sprintf('  6.0  4.0  1.5 1.5 70.0\n'), sprintf('  1.4  1.2  1.5 1.5 70.0\n');
                'time', sprintf(' 4.0 4.0 0.01 309.0 2\n'), sprintf(' 1.0 1.0 0.02 309.0 1\n');
                'site_files', sprintf(' Y\n!Output file names stem:\n'), sprintf(' N\n!Output file names stem:\n');
                'stem', sprintf(' run_base\n'), sprintf(' %s\n', stem);
                'nfreq', sprintf('  8 0.2   20.\n'), sprintf('  8 0.2   20.\n');
                'nfout', nf, nf;
                'sites', TestExsimLimits.SITES_BASE, TestExsimLimits.SITES_BASE;
                'spreading', TestExsimLimits.SPREADING_BASE, TestExsimLimits.SPREADING_BASE;
                'hinges', TestExsimLimits.HINGES_BASE, TestExsimLimits.HINGES_BASE;
                'crustal', sprintf('  crustal_amps_sample.txt\n'), sprintf('  crustal_amps_sample.txt\n');
                'site_amps', sprintf('  site_amps_sample.txt\n'), sprintf('  site_amps_sample.txt\n')};
            text = TestExsimLimits.base_text();
            fn = fieldnames(changes);
            for k = 1:numel(fn)
                assert(any(strcmp(blocks(:, 1), fn{k})), 'unknown block %s', fn{k});
            end
            for k = 1:size(blocks, 1)
                old = blocks{k, 2}; new = blocks{k, 3};
                if isfield(changes, blocks{k, 1}), new = changes.(blocks{k, 1}); end
                assert(contains(text, old), 'block %s not in base.params', blocks{k, 1});
                text = strrep(text, old, new);
            end
        end
        function work = run_text(stem, text, files)
            %RUN_TEXT  Run the program on params text in its own folder (a copy of the variants folder plus the extra files).
            %   The run must not stop. Returns the folder.
            work = TestExsimRef.new_work(TestExsimLimits.variants(), @(n) ~endsWith(n, '.params'));
            write_(work, [stem '.params'], text);
            if nargin > 2
                fn = fieldnames(files);
                for k = 1:numel(fn), write_(work, strrep(fn{k}, '__', '.'), files.(fn{k})); end
            end
            [work, screen, err] = TestExsimRef.run_in_folder(work, [stem '.params'], true);
            if ~isempty(err), error('TestExsimLimits:run', '%s%s', getReport(err), screen(max(1, end - 500):end)); end
        end
        function r = rows_of(work, stem, kind)
            if nargin < 3, kind = 'distances_psa'; end
            r = TestExsimRef.tokens(TestExsimRef.text([work '/' stem '_' kind '.out']));
        end
        function msg = same_rows(a, b, rtol, what)
            %SAME_ROWS  '' if the token rows are equal, numbers within rtol (runs whose single roundings can differ in the last digit).
            msg = '';
            if numel(a) ~= numel(b), msg = sprintf('%s: %d rows against %d', what, numel(a), numel(b)); return, end
            for n = 1:numel(a)
                if numel(a{n}) ~= numel(b{n}), msg = sprintf('%s: row %d has %d against %d tokens', what, n, numel(a{n}), numel(b{n})); return, end
                for k = 1:numel(a{n})
                    x = a{n}{k}; y = b{n}{k};
                    if ~strcmp(x, y)
                        fx = str2double(x); fy = str2double(y);
                        if isnan(fx) || isnan(fy) || abs(fx - fy) > rtol * abs(fy)
                            msg = sprintf('%s: row %d token %d: %s against %s', what, n, k, x, y); return
                        end
                    end
                end
            end
        end
        function t = amps_file(freq, amp)
            t = sprintf('%d ! nfrequencies\n', numel(freq));
            for k = 1:numel(freq), t = [t sprintf(' %.17g %.17g\n', double(single(freq(k))), double(single(amp(k))))]; end %#ok<AGROW>
        end
        function t = small_text(stem, sites)
            %SMALL_TEXT  base.params with one subfault, one simulation, a short record and the given site list.
            text = TestExsimLimits.base_text();
            rep = {sprintf('  6.0  4.0  1.5 1.5 70.0\n'), sprintf('  1.4  1.2  1.5 1.5 70.0\n');
                sprintf(' 4.0 4.0 0.01 309.0 2\n'), sprintf(' 0.5 0.5 0.1 309.0 1\n');
                sprintf('  8 0.2   20.\n'), sprintf('  3 0.5   5.\n');
                sprintf(' run_base\n'), sprintf(' %s\n', stem);
                sprintf('  15              45\n  40            90\n stop\n'), [sprintf('  %s\n', sites{:}) ' stop' newline]};
            for k = 1:size(rep, 1)
                assert(contains(text, rep{k, 1}));
                text = strrep(text, rep{k, 1}, rep{k, 2});
            end
            t = text;
        end
        function [work, p] = run_sites(stem, sites)
            work = TestExsimRef.new_work(TestExsimLimits.variants(), @(n) ~endsWith(n, '.params'));
            write_(work, [stem '.params'], TestExsimLimits.small_text(stem, sites));
            [work, screen, err] = TestExsimRef.run_in_folder(work, [stem '.params'], true); %#ok<ASGLU>
            if ~isempty(err), error('TestExsimLimits:run', '%s', getReport(err)); end
            p = exsim.read_params([work '/' stem '.params'], work, false);
        end
    end
    methods (Test)
        function padding_above_fortran_limit(tc)
            [out, n] = exsim.padding(ones(140000, 1, 'single'), 140000);   % Fortran stops with "Burp" above 131072 points
            tc.verifyEqual(n, 262144);
            tc.verifyTrue(numel(out) == 262144 && all(out(1:140000)) && ~any(out(140001:end)));
        end

        function more_than_3000_sites(tc)
            % 3001 sites: the first sites give the same results as a run with only those sites (the generator state runs
            % on from site to site, so the sites before the extra ones are not affected by them).
            sites = cell(3001, 1);
            for k = 0:3000, sites{k + 1} = sprintf('%d %.2f', 10 + mod(k, 10), 45 + 0.01 * mod(k, 7)); end
            long_sites = [sprintf('  %s\n', sites{:}) ' stop' newline];
            lw = TestExsimLimits.run_text('sites_3001', TestExsimLimits.make_text('sites_3001', struct('sites', long_sites)));
            short_sites = [sprintf('  %s\n', sites{1:5}) ' stop' newline];
            sw = TestExsimLimits.run_text('sites_5', TestExsimLimits.make_text('sites_5', struct('sites', short_sites)));
            a = TestExsimLimits.rows_of(lw, 'sites_3001');
            b = TestExsimLimits.rows_of(sw, 'sites_5');
            tc.assertEqual(numel(a), 3001 + 1 + 1);
            tc.verifyEqual(a{end}{1}, '3001');   % header text, column header, one row per site
            tc.verifyEqual(a(3:7), b(3:end));
            p = exsim.read_params([lw '/sites_3001.params'], lw);
            tc.verifyEqual(p.numberOfSites, 3001);
        end

        function more_than_ten_spreading_segments(tc)
            % Twelve segments, the first segment of the base table split at ten points with the same slope: the same function.
            rlow = [1 8 15 22 29 36 43 50 57 64];
            block = sprintf('   12\n');
            for r = rlow, block = [block sprintf('  %g -1.3 0.0 6.5\n', r)]; end %#ok<AGROW>
            block = [block sprintf('     70.0 +0.2 0.0 6.5\n    140.0 -0.5 0.0 6.5\n')];
            text12 = TestExsimLimits.make_text('segs_12', struct('spreading', block));
            text3 = TestExsimLimits.make_text('segs_3');
            w12 = TestExsimRef.new_work(TestExsimLimits.variants()); write_(w12, 'segs_12.params', text12);
            p12 = exsim.read_params([w12 '/segs_12.params'], w12);
            p3 = exsim.read_params([TestExsimLimits.variants() '/base.params'], TestExsimLimits.variants());
            p3.rlow = single([1 70 140]'); p3.a_s = single([-1.3 0.2 -0.5]'); p3.b_s = zeros(3, 1, 'single'); p3.m_s = single([6.5 6.5 6.5]'); p3.nsprd_segs = 3;
            tc.verifyEqual(p12.nsprd_segs, 12);
            r = single([0.5 1 5 8 20 40 63.9 64 69 70 100 139 140 300]);
            g12 = exsim.gsprd_f_params(p12); g3 = exsim.gsprd_f_params(p3);
            a = arrayfun(@(x) double(exsim.gsprd(g12, x)), r); b = arrayfun(@(x) double(exsim.gsprd(g3, x)), r);
            tc.verifyLessThanOrEqual(max(abs(a - b) ./ abs(b)), 2e-6);
            lr = TestExsimLimits.run_text('segs_12', text12);
            sr = TestExsimLimits.run_text('segs_3', text3);
            m = TestExsimLimits.same_rows(TestExsimLimits.rows_of(lr, 'segs_12'), TestExsimLimits.rows_of(sr, 'segs_3'), 1e-4, 'distances_psa');
            tc.verifyEmpty(m, m);
        end

        function more_than_six_path_duration_hinges(tc)
            % Nine hinges, five of them added on the straight line between two hinges of the base table: the same function.
            pts = [0 0; 10 0; 20 1.6; 30 3.2; 40 4.8; 50 6.4; 60 8.0; 70 9.6; 130 7.8];
            block = sprintf('    %d\n', size(pts, 1));
            for k = 1:size(pts, 1), block = [block sprintf('  %g %g\n', pts(k, 1), pts(k, 2))]; end %#ok<AGROW>
            r4 = [0 10 70 130]; d4 = [0 0 9.6 7.8];
            x = single([0 5 10 15 25 33.3 40 59 69.9 70 100 130 200]);
            a = double(exsim.dur_path_cmp(x, pts(:, 1)', pts(:, 2)', 0.04)); b = double(exsim.dur_path_cmp(x, r4, d4, 0.04));
            tc.verifyLessThanOrEqual(max(abs(a - b) - (5e-6 + 1e-5 * abs(b))), 0);
            text9 = TestExsimLimits.make_text('hinges_9', struct('hinges', block));
            lr = TestExsimLimits.run_text('hinges_9', text9);
            sr = TestExsimLimits.run_text('hinges_4', TestExsimLimits.make_text('hinges_4'));
            m = TestExsimLimits.same_rows(TestExsimLimits.rows_of(lr, 'hinges_9'), TestExsimLimits.rows_of(sr, 'hinges_4'), 1e-4, 'distances_psa');
            tc.verifyEmpty(m, m);
            p = exsim.read_params([lr '/hinges_9.params'], lr);
            tc.verifyEqual(p.ndur_hinges, 9);
        end

        function more_than_500_response_frequencies(tc)
            % 501 log-spaced response frequencies: the first, middle and last are those of a run with 3 frequencies and have
            % the same PSA and Fourier amplitude.
            y = sprintf(' Y\n!Output file names stem:\n');
            lr = TestExsimLimits.run_text('nfreq_501', TestExsimLimits.make_text('nfreq_501', struct('nfreq', sprintf('  501 0.2   20.\n'), 'site_files', y)));
            sr = TestExsimLimits.run_text('nfreq_3', TestExsimLimits.make_text('nfreq_3', struct('nfreq', sprintf('  3 0.2   20.\n'), 'site_files', y)));
            a = TestExsimLimits.rows_of(lr, 'nfreq_501', 'psa_fs_s001'); a = a(end - 500:end);
            b = TestExsimLimits.rows_of(sr, 'nfreq_3', 'psa_fs_s001'); b = b(end - 2:end);
            tc.assertEqual(numel(a), 501);
            m = TestExsimLimits.same_rows(a([1 251 501]), b, 1e-3, 'psa_fs_s001');
            tc.verifyEmpty(m, m);
            tc.verifyEqual(str2double(a{251}{1}), str2double(b{2}{1}), 'RelTol', 1e-4);
        end

        function more_than_500_amplification_points(tc)
            % Crustal and site tables with 501 or more points, on the straight lines of the short tables: the same function.
            f0 = [0.5 1 2 5 10]; a0 = [1 1.13 1.22 1.36 1.41];
            fc = unique([f0, linspace(0.5, 10, 499)]);
            ac = interp1(f0, a0, fc);
            fs = linspace(0.1, 50, 501);
            tc.assertTrue(numel(fc) > 500 && numel(fs) > 500);
            files = struct('crustal_big__txt', TestExsimLimits.amps_file(fc, ac), 'site_big__txt', TestExsimLimits.amps_file(fs, ones(1, 501)));
            bigtext = TestExsimLimits.make_text('amps_big', struct('crustal', sprintf('  crustal_big.txt\n'), 'site_amps', sprintf('  site_big.txt\n')));
            lr = TestExsimLimits.run_text('amps_big', bigtext, files);
            sr = TestExsimLimits.run_text('amps_small', TestExsimLimits.make_text('amps_small'));
            p = exsim.read_params([lr '/amps_big.params'], lr);
            tc.verifyEqual(p.n_crustal_amps, numel(fc));
            tc.verifyEqual(p.n_site_amps, 501);
            x = single([0.1 0.5 0.7 1.0 1.5 3.0 7.5 10.0 12.0]);
            a = double(exsim.amplf(x, p.freq_crustal_amps, p.amp_crustal_amps, p.n_crustal_amps));
            b = double(exsim.amplf(x, single(f0), single(a0), 5));
            tc.verifyLessThanOrEqual(max(abs(a - b) ./ abs(b)), 2e-6);
            tc.verifyTrue(all(exsim.amplf(x, p.freq_site_amps, p.amp_site_amps, p.n_site_amps) == 1));
            m = TestExsimLimits.same_rows(TestExsimLimits.rows_of(lr, 'amps_big'), TestExsimLimits.rows_of(sr, 'amps_small'), 1e-4, 'distances_psa');
            tc.verifyEmpty(m, m);
        end

        function more_than_ten_output_frequencies(tc)
            % Twelve output frequencies: the first ten groups of every row equal those of a run with ten.
            tmpl = ' %d \n!frequency (-1.0, 99.0 for pgv, pga):\n -1.0 99.0 0.1 0.5 1.0 2.5 5.0 9.99 10.0 25.0%s\n';
            runs = struct();
            stems = {'nfout_10', 'nfout_12'}; ns = [10 12]; mores = {'', ' 3.0 7.0'};
            for q = 1:2
                w = TestExsimLimits.run_text(stems{q}, TestExsimLimits.make_text(stems{q}, struct('nfout', sprintf(tmpl, ns(q), mores{q}))));
                runs.(stems{q}) = TestExsimLimits.rows_of(w, stems{q});
            end
            a = runs.nfout_12; b = runs.nfout_10;
            tc.verifyEqual([numel(a{end - 1}) numel(a{end})], [11 + 36, 11 + 36]);
            tc.verifyEqual([numel(b{end - 1}) numel(b{end})], [11 + 30, 11 + 30]);
            for q = 0:1
                ra = a{end - 1 + q}; rb = b{end - 1 + q};
                tc.verifyEqual(ra(1:41), rb(1:41));
                tc.verifyTrue(strcmp(ra{42}, '3.000E+00') && strcmp(ra{45}, '7.000E+00'));
            end
        end

        function site_field_width(tc)
            % Fortran width for a number that fits, more only when it does not.
            tc.verifyEqual(arrayfun(@(n) exsim.site_w(3, n), [1 999 1000 99999]), [3 3 4 5]);
            tc.verifyEqual(arrayfun(@(n) exsim.site_w(2, n), [1 99 100 1005]), [2 2 3 4]);
            tc.verifyEqual(arrayfun(@(n) exsim.site_w(5, n), [1 3001 99999 100000]), [5 5 5 6]);
        end

        function more_than_999_sites_get_their_own_files(tc)
            n = 1005;
            sites = cell(n, 1);
            for k = 0:n - 1, sites{k + 1} = sprintf('%d %g', 10 + mod(k, 10), 45 + 0.5 * mod(k, 7)); end
            stem = 'sites_1005';
            [work, p] = TestExsimLimits.run_sites(stem, sites);
            tc.assertEqual(p.numberOfSites, n);
            kinds = {'times', 'acc', 'husid', 'psa_fs'};
            d = dir(work);
            names = {d(~[d.isdir]).name};
            tc.verifyFalse(any(contains(names, '*')), 'a file name with ***');
            for q = 1:numel(kinds)
                kind = kinds{q};
                got = names(startsWith(names, [stem '_' kind '_s']));
                want = arrayfun(@(i) sprintf('%s_%s_s%03d.out', stem, kind, i), 1:n, 'UniformOutput', false);
                tc.verifyEqual(sort(got), sort(want), kind);
            end
            % every file holds the number of its own site
            for i = [1 999 1000 1001 1005]
                acc = TestExsimRef.words(sprintf('%s/%s_acc_s%03d.out', work, stem, i));
                hus = TestExsimRef.words(sprintf('%s/%s_husid_s%03d.out', work, stem, i));
                psa = TestExsimRef.words(sprintf('%s/%s_psa_fs_s%03d.out', work, stem, i));
                tc.verifyEqual(acc{3}, sprintf('*** Site #%4d', i));
                tc.verifyEqual(hus{3}, sprintf('*** Site #%4d', i));
                tc.verifyEqual(psa{3}, sprintf('*******     Site #%4d', i));
            end
            % a shared file name would leave the data of the last site in all of them
            tc.verifyNotEqual(TestExsimRef.text([work '/' stem '_acc_s1000.out']), TestExsimRef.text([work '/' stem '_acc_s1001.out']));
            % the summary files and the parameters echo name every site in full
            for nm = {'h_f0', 'hypo_info_dur_75_05', 'distances_psa'}
                text = TestExsimRef.text([work '/' stem '_' nm{1} '.out']);
                tc.verifyFalse(contains(text, '***'), nm{1});
                tk = TestExsimRef.tokens(text);
                first = cellfun(@(r) r{1}, tk, 'UniformOutput', false);
                first = first(cellfun(@(s) all(isstrprop(s, 'digit')), first));
                tc.verifyTrue(strcmp(first{end}, num2str(n)) && any(strcmp(first, '1000')) && any(strcmp(first, '999')), nm{1});
            end
            par = TestExsimRef.text([work '/' stem '_parameters.out']);
            tc.verifyFalse(contains(par, '***'));
            tc.verifyFalse(contains(strrep(par, '*****', ''), '**'));
            tc.verifyTrue(contains(par, 'For site 1000 siteLocation') && contains(par, 'For site 1005 siteLocation'));
            tc.verifyNotEmpty(regexp(par, 'For site +1000 elapsed time', 'once'));
            tc.verifyNotEmpty(regexp(par, 'For site +1005 elapsed time', 'once'));
            % sites 1 to 999 are written as in Fortran: the files of the first sites equal those of a run with only 7 sites
            stem7 = 'sites_7';
            short = TestExsimLimits.run_sites(stem7, sites(1:7));
            for q = 1:numel(kinds)
                for i = [1 7]
                    a = TestExsimRef.tokens(strrep(TestExsimRef.text(sprintf('%s/%s_%s_s%03d.out', work, stem, kinds{q}, i)), stem, 'S'));
                    b = TestExsimRef.tokens(strrep(TestExsimRef.text(sprintf('%s/%s_%s_s%03d.out', short, stem7, kinds{q}, i)), stem7, 'S'));
                    tc.verifyEqual(a, b, sprintf('%s site %d', kinds{q}, i));
                end
            end
            for nm = {'h_f0', 'hypo_info_dur_75_05', 'distances_psa'}
                a = TestExsimRef.tokens(TestExsimRef.text([work '/' stem '_' nm{1} '.out'])); a = a(1:6);
                b = TestExsimRef.tokens(TestExsimRef.text([short '/' stem7 '_' nm{1} '.out'])); b = b(1:6);
                tc.verifyEqual(a, b, nm{1});
            end
        end
    end
end

function write_(folder, name, text)
fid = fopen([folder '/' name], 'w', 'n', 'ISO-8859-1');
fwrite(fid, text, 'char');
fclose(fid);
end
