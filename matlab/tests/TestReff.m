classdef TestReff < matlab.unittest.TestCase
    %TESTREFF  The program reff and its subprograms (reff.for, reff_included_subprograms.for), as test_reff_program.py and
    %   test_reff_subs.py.
    %   Program: examples/reff.m runs on every control file c_<case>.ctl of reference/data/reff_runs/ (made by
    %   reference/harness/make_reff_cases.py, run by the original reff.exe through build_standalone.sh). Both output files
    %   must equal the Fortran files byte for byte (the Fortran files have CRLF line ends, so does the MATLAB output), and the
    %   screen lines must equal the Fortran screen file apart from the prompt line and the PAUSE text of libgfortran (written
    %   to the error unit).
    %   Subprograms: reference/data/reff_subs.txt, written by reference/harness/test_reff_subs.for. Every REAL result equals
    %   the Fortran value bit for bit (0 ulp). The Python port had to allow one ulp for find_subfault_distance and
    %   an angle tolerance for dist_3df, because it rounds a double result where Fortran calls powf, cosf and atan2f of the C
    %   runtime. This port calls the C runtime functions (smsim.powf, cosf, sinf, log10f, misc_atan2f, misc_acosf).
    properties (TestParameter)
        reff_case = TestReff.cases('reff_cases.list')
    end
    methods (TestClassSetup)
        function add_paths(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Static)
        function c = cases(listname)
            % struct case name -> {name, expect} for the lines "name expect" of a case list file.
            ln = regexp(fileread([TestRef.ref() '/' listname]), '\r?\n', 'split');
            c = struct();
            for i = 1:numel(ln)
                t = strsplit(strtrim(ln{i}));
                if numel(t) < 2, continue, end
                c.(t{1}) = {t{1}, t{2}};
            end
        end
        function L = lines_of(file)
            persistent cache
            if isempty(cache), cache = containers.Map(); end
            if ~isKey(cache, file)
                cache(file) = regexp(fileread(file), '\r?\n', 'split');
            end
            L = cache(file);
        end
        function r = tag(prefix, file)
            % Rows of reff_subs.txt that start with prefix: a cell array of token cell arrays (prefix removed).
            if nargin < 2, file = [TestRef.ref() '/reff_subs.txt']; end
            L = TestReff.lines_of(file);
            r = {};
            for i = 1:numel(L)
                ln = L{i};
                if strncmp(ln, [prefix ' '], numel(prefix) + 1) || strcmp(ln, prefix)
                    r{end+1} = strsplit(strtrim(ln(numel(prefix) + 1:end))); %#ok<AGROW>
                end
            end
        end
        function r = tag_raw(prefix)
            L = TestReff.lines_of([TestRef.ref() '/reff_subs.txt']);
            r = {};
            for i = 1:numel(L)
                if strncmp(L{i}, prefix, numel(prefix))
                    r{end+1} = regexprep(L{i}(numel(prefix) + 1:end), '^ +', ''); %#ok<AGROW>
                end
            end
        end
        function v = f(tok)
            v = single(str2double(tok));
        end
        function v = fs(toks)
            v = single(cellfun(@str2double, toks));
        end
        function same(tc, got, toks, ctx)
            tc.verifyEqual(single(got(:)'), TestReff.fs(toks), ctx);
        end
        function out = ctl_text(name)
            out = strrep(fileread([TestRef.ref() '/reff_runs/c_' name '.ctl']), [char(13) newline], newline);
        end
        function bytes = read_bytes(file)
            fid = fopen(file, 'r');
            c = onCleanup(@() fclose(fid));
            bytes = fread(fid, inf, 'uint8')';
        end
        function [out, err] = run_capture(ctl, dir_)
            % Run examples/reff.m and return the screen text and the exception (or []).
            err = [];
            out = evalc('try, reff(ctl, dir_, true); catch ME, err = ME; end');
        end
        function lines = clean_lines(text)
            lines = regexp(text, '\r?\n', 'split');
            if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end
        end
        function t = stem_of(name)
            if strcmp(name, 'shipped')
                t = 'reff_m7.0_140b_dip_90_fl_29.4_fw_9.0_dl_dw_1.5';
            else
                t = ['reff_' name];
            end
        end
    end
    methods (Test)
        % ------------------------------------------------------------------------------------------- the program
        function reff_outputs_match_fortran(tc, reff_case)
            name = reff_case{1}; expect = reff_case{2};
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            runs = [TestRef.ref() '/reff_runs'];
            ctl = fullfile(tmp, ['c_' name '.ctl']);
            copyfile([runs '/c_' name '.ctl'], ctl);
            stem = TestReff.stem_of(name);
            [txt, err] = TestReff.run_capture(ctl, tmp);
            switch expect
                case 'stop'
                    % Fortran stops before it opens an output file
                    tc.verifyFalse(isfile([runs '/' stem '_distances.out']));
                    tc.verifyFalse(isfile([runs '/' stem '_parameters.out']));
                    tc.verifyNotEmpty(err);
                    tc.verifyEqual(err.identifier, 'smsim:FortranStop:Value');
                    tc.verifyEmpty(dir(fullfile(tmp, '*.out')));
                case 'pause'
                    % Fortran pauses in zbrent (the root is not bracketed) and ends at the end of its input. The parameters
                    % file is complete and the distances file holds the header line only.
                    tc.verifyNotEmpty(err);
                    tc.verifyEqual(err.identifier, 'smsim:FortranStop:Runtime');
                    tc.verifyEqual(err.message, 'root must be bracketed for zbrent');
                otherwise
                    tc.verifyEmpty(err);
                    if ~isempty(err), disp(getReport(err)); end
            end
            if ~strcmp(expect, 'stop')
                for suffix = {'_parameters.out', '_distances.out'}
                    got = TestReff.read_bytes(fullfile(tmp, [stem suffix{1}]));
                    ref = TestReff.read_bytes([runs '/' stem suffix{1}]);
                    tc.verifyEqual(got, ref, [name suffix{1} ' (bytes)']);
                end
            end
            % screen lines: all but the prompt (first line) and the PAUSE text of libgfortran
            sref = TestReff.clean_lines(fileread([runs '/stdout_' name '.txt']));
            sref = sref(~strncmp(sref, 'PAUSE', 5) & ~strncmp(sref, 'To resume execution', 19));
            sref = sref(2:end);
            got = TestReff.clean_lines(txt);
            got = got(~strncmp(got, 'PAUSE', 5));   % fpause writes PAUSE to the error unit, which evalc also captures
            tc.verifyEqual(got, sref, [name ' screen lines']);
        end
        function all_options_are_covered_by_the_cases(tc)
            c = TestReff.cases('reff_cases.list');
            names = fieldnames(c);
            flags = []; moves = []; sl = []; sw = []; ft = ''; ns = [];
            for i = 1:numel(names)
                if ~strcmp(c.(names{i}){2}, 'ok'), continue, end
                evalc('p = smsim.getinputparameters(smsim.Records.from_file([TestRef.ref() ''/reff_runs/c_'' names{i} ''.ctl'']), false);');
                flags(end+1) = p.isitecoordflag; %#ok<AGROW>
                moves(end+1, :) = [p.move_site, p.isitecoordflag]; %#ok<AGROW>
                sl(end+1) = p.specify_length; sw(end+1) = p.specify_width; %#ok<AGROW>
                ft(end+1) = p.fault_type(1); ns(end+1) = p.nsprd_segs; %#ok<AGROW>
            end
            tc.verifyEqual(sort(unique(flags)), [1 2 3]);
            tc.verifyTrue(ismember([1 3], moves, 'rows') && ismember([1 1], moves, 'rows') && ismember([0 3], moves, 'rows'));
            tc.verifyEqual(sort(unique(sl)), [0 1]);
            tc.verifyEqual(sort(unique(sw)), [0 1]);
            tc.verifyTrue(all(ismember('SRNUX', ft)));
            tc.verifyTrue(all(ismember(1:4, ns)));
        end
        function example_defaults_and_missing_control_file(tc)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            ctl = fullfile(tmp, 'c_wc_s.ctl');
            copyfile([TestRef.ref() '/reff_runs/c_wc_s.ctl'], ctl);
            evalc('st = reff(ctl, tmp, false);');
            tc.verifyEqual(st, 0);
            for suffix = {'_parameters.out', '_distances.out'}
                tc.verifyEqual(TestReff.read_bytes(fullfile(tmp, ['reff_wc_s' suffix{1}])), ...
                    TestReff.read_bytes([TestRef.ref() '/reff_runs/reff_wc_s' suffix{1}]));
            end
            txt = evalc('st = reff(fullfile(tmp, ''nope.ctl''));');
            tc.verifyEqual(st, 1);
            tc.verifyEqual(strtrim(txt), '******* FILE DOES NOT EXIST *******');
            % the default control file name is reff.ctl in the current folder
            old = cd(tmp);
            restore = onCleanup(@() cd(old));
            copyfile(ctl, fullfile(tmp, 'reff.ctl'));
            delete(fullfile(tmp, 'reff_wc_s_distances.out'));
            evalc('st = reff();');
            tc.verifyEqual(st, 0);
            tc.verifyTrue(isfile(fullfile(tmp, 'reff_wc_s_distances.out')));
            clear restore
        end
        function inputs_larger_than_the_fortran_arrays_are_accepted(tc)
            % Fortran holds 10 spreading segments, 300 sites and 200 subfaults along strike or dip. The port sizes these
            % from the input.
            base = TestReff.ctl_text('wc_s');
            lines = regexp(base, '\r?\n', 'split');
            k = find(strcmp(strtrim(lines), '3'), 1);
            segs = arrayfun(@(i) sprintf('      %g -1.0 0.0 6.5', 1.0 + 10 * i), 0:10, 'UniformOutput', false);
            text = strjoin([lines(1:k - 1), {'    11'}, segs, lines(k + 4:end)], newline);
            evalc('p = smsim.getinputparameters(smsim.Records(text), false);');
            tc.verifyEqual([p.nsprd_segs, numel(p.rlow), p.rlow(11)], [11 11 101]);
            sites = repmat(sprintf(' 10.0 45.0\n'), 1, 301);
            text = strrep(base, '   4 3', '   301 3');
            text = strrep(text, sprintf(' 14.7 2.5\n 14.7 160.0\n 31.9 0.0\n 189.4 0.0\n'), sites);
            evalc('p301 = smsim.getinputparameters(smsim.Records(text), false);');
            tc.verifyEqual([p301.numberOfSites, size(p301.siteLocation, 1)], [301 301]);
            % 201 subfaults along strike: the effective distance of a 20 km fault changes by less than 1 percent
            % against 101 subfaults
            txt = evalc('p = smsim.getinputparameters(smsim.Records(base), true);');
            tc.verifyTrue(contains(txt, 'Type of coordinates') && contains(txt, 'SiteLat,SiteLon for Site # '));
            tc.verifyEqual(TestReff.reff_for(p, 201), TestReff.reff_for(p, 101), 'RelTol', 1e-2);
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            txt = evalc('reff([TestRef.ref() ''/reff_runs/c_dl_big.ctl''], tmp, true);');
            tc.verifyTrue(contains(txt, 'Working on Site #'));
        end
        % ------------------------------------------------------------------------------------------- locate, zbrent
        function locate_nr_and_locate_d(tc)
            xa = single([1 2 4 8 16 32]); xd = fliplr(xa);
            xs = single([0.5 1.5 1.5 2.5 100 200 1e6]);
            xg = [0.5 1.0 1.5 2.0 3.0 4.0 5.0 8.0 10.0 16.0 20.0 31.9 32.0 40.0 0.0];
            dg = [0.5 1.0 1.5 2.0 3.0 4.0 5.0 8.0 10.0 16.0 20.0 31.9 32.0 40.0 0.1];
            loca = TestReff.tag('LOCA'); locd = TestReff.tag('LOCD'); locs = TestReff.tag('LOCS');
            lda = TestReff.tag('LDA'); ldd = TestReff.tag('LDD');
            tc.assertEqual([numel(loca) numel(locd) numel(locs) numel(lda) numel(ldd)], 15 * ones(1, 5));
            for i = 1:15
                tc.verifyEqual(smsim.locate(xa, single(xg(i))), str2double(loca{i}{2}));
                tc.verifyEqual(smsim.locate(xd, single(xg(i))), str2double(locd{i}{2}));
                tc.verifyEqual(smsim.locate(xs, single(xg(i))), str2double(locs{i}{2}));
                tc.verifyEqual(smsim.locate_d(double(xa), dg(i)), str2double(lda{i}{2}));
                tc.verifyEqual(smsim.locate_d(double(xd), dg(i)), str2double(ldd{i}{2}));
            end
        end
        function zbrent_on_polynomials_and_rational_functions(tc)
            fn = TestReff.funcs();
            brackets = [1 2; 0 3; 1 5; 0.5 10; 0 4; -1 1; 0.1 100; -3 4.5];
            tols = [0.1 0.001 1e-6 1e-8];
            for idx = 1:9
                rows = TestReff.tag(sprintf('ZB%d', idx));
                tc.assertEqual(numel(rows), 4);
                for k = 1:4
                    if idx < 9, f = fn{idx}; br = brackets(idx, :); else, f = fn{2}; br = [3 0]; end
                    got = smsim.zbrent(f, br(1), br(2), tols(k));
                    tc.verifyEqual(single(got), TestReff.f(rows{k}{2}), sprintf('ZB%d tol %g', idx, tols(k)));
                end
            end
        end
        function zbrent_unbracketed_root_pauses(tc)
            tc.verifyError(@() evalc('smsim.zbrent(@(x) x * x + single(1), 0, 1, 0.001)'), 'smsim:FortranStop:Runtime');
            try
                evalc('smsim.zbrent(@(x) x * x + single(1), 0, 1, 0.001)');
            catch ME
                tc.verifyEqual(ME.message, 'root must be bracketed for zbrent');
            end
        end
        function zbrent_iteration_limit_pauses(tc)
            % sign(x) has its root at a jump, so bisection toward 0 never meets the tolerance 2*EPS*|b| before the 100
            % iterations are used up
            try
                evalc('smsim.zbrent(@(x) single(sign(x)), -0.7, 1.0, 0.0)');
                tc.verifyFail('no pause');
            catch ME
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Runtime');
                tc.verifyEqual(ME.message, 'zbrent exceeding maximum iterations');
            end
        end
        % ------------------------------------------------------------------------------------------- find_h, dist_3df
        function find_h_all_cases_and_nan(tc)
            rxs = [-3 2 5 10 14]; rzs = [-2 1 3 6 9];
            rows = TestReff.tag('FINDH');
            tc.assertEqual(numel(rows), 25);
            cases = [];
            k = 1;
            for rx = rxs
                for rz = rzs
                    [h, ic] = smsim.find_h(rx, rz, 1, 6, 2, 10);
                    tc.verifyEqual(single(h), TestReff.f(rows{k}{3}), sprintf('h %g %g', rx, rz));
                    tc.verifyEqual(ic, str2double(rows{k}{4}));
                    cases(end+1) = ic; %#ok<AGROW>
                    k = k + 1;
                end
            end
            tc.verifyEqual(sort(unique(cases)), 1:9);
            ref = TestReff.tag('FINDHNAN'); ref = ref{1};
            txt = evalc('[h, ic] = smsim.find_h(NaN, 1, 1, 6, 2, 10, -1.5, -3);');
            tc.verifyEqual([h, ic], [-1.5, -3]);
            tc.verifyEqual([single(h), ic], [TestReff.f(ref{1}), str2double(ref{2})]);
            tc.verifyEqual(strtrim(txt), 'ERROR: Region not found in find_h');
        end
        function dist_3df_grid(tc)
            rlat = [34 0 -20 60]; rlon = [-118 0 150 10];
            strikes = [0 45 120 300]; dips = [90 60 30 0]; hs = [0 5];
            offs = single([-0.3 0 0.1 0.2 0.5]);
            rows = TestReff.tag('D3DF');
            tc.assertEqual(numel(rows), 4 * 4 * 4 * 2 * 25);
            n = 0; sjb = []; scd = []; sc = []; worst = 0;
            for ir = 1:4
                for st = strikes
                    for dp = dips
                        for h = hs
                            for oa = offs
                                for ob = offs
                                    n = n + 1;
                                    alat = single(rlat(ir)) + oa; alon = single(rlon(ir)) + ob;
                                    r = smsim.dist_3df(alat, alon, rlat(ir), rlon(ir), h, st, dp, 0, 9, 0, 29.4, 3);
                                    ref = rows{n};
                                    got = single([r.d_jb r.az_jb r.d_cd2f r.az_cd2f r.d_c r.az_c r.d_sta_n r.d_sta_e]);
                                    want = TestReff.fs(ref(2:9));
                                    if ~isequal(got, want)
                                        tc.verifyEqual(got, want, sprintf('row %d', n));
                                        worst = worst + 1;
                                        if worst > 5, return, end
                                    end
                                    tc.verifyEqual([r.icase_cd2f r.icase_c r.icase_jb], cellfun(@str2double, ref(10:12)), sprintf('cases row %d', n));
                                    sjb(end+1) = r.icase_jb; scd(end+1) = r.icase_cd2f; sc(end+1) = r.icase_c; %#ok<AGROW>
                                end
                            end
                        end
                    end
                end
            end
            tc.verifyEqual(sort(unique(sjb)), 1:9);
            tc.verifyEqual(sort(unique(scd)), 1:9);
            tc.verifyEqual(sort(unique(sc)), 1:9);
        end
        function dist_3df_stops_when_no_region_matches(tc)
            % NaN input: find_h prints its message and leaves icase unset (0 here), then dist_3df stops
            try
                txt = evalc('smsim.dist_3df(NaN, 0, 0, 0, 0, 0, 90, 0, 9, 0, 29.4, 3)');
                tc.verifyFail('no stop');
            catch ME
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Value');
                tc.verifyTrue(contains(ME.message, 'icase_jb /= 1-9'));
            end
            txt = evalc('try, smsim.dist_3df(NaN, 0, 0, 0, 0, 0, 90, 0, 9, 0, 29.4, 3); catch, end');
            tc.verifyTrue(contains(txt, 'Region not found in find_h') && contains(txt, 'Computing az_jb in dist_3df, icase_jb /= 1-9; QUIT!'));
        end
        % ------------------------------------------------------------------------------------------- km2deg_f, deg2km_f
        function km2deg_f_grid(tc)
            vns = [-50 0 12.5 300]; ves = [-80 0 7.5 250];
            lats = [0 0.5 14.7 34 69.99 70 45]; lons = [-118 0 150.25];
            rows = TestReff.tag('K2D');
            tc.assertEqual(numel(rows), 4 * 4 * 7 * 3);
            n = 0;
            for vn = vns
                for ve = ves
                    for lat = lats
                        for lon = lons
                            n = n + 1;
                            [a, b] = smsim.km2deg_f(vn, ve, lat, lon);
                            tc.verifyEqual(single([a b]), TestReff.fs(rows{n}), sprintf('km2deg_f(%g, %g, %g, %g)', vn, ve, lat, lon));
                        end
                    end
                end
            end
        end
        function km2deg_f_outside_table_is_undefined(tc)
            for lat = [-0.5 70.5]
                tc.verifyError(@() smsim.km2deg_f(1, 1, lat, 0), 'smsim:reff:undefined');
            end
        end
        function deg2km_f_grid(tc)
            lats = [-60.5 -1 0 0.3 34 45.5 70 69.5]; offs = [-2 0 0.7 5];
            rows = TestReff.tag('D2K');
            tc.assertEqual(numel(rows), 8 * 4 * 4);
            n = 0;
            for lat = lats
                for oi = offs
                    for oj = offs
                        n = n + 1;
                        [a, b] = smsim.deg2km_f(single(lat) + single(oi), single(10) + single(oj), lat, 10);
                        tc.verifyEqual(single([a b]), TestReff.fs(rows{n}), sprintf('deg2km_f(%g, %g, %g)', lat, oi, oj));
                    end
                end
            end
        end
        function deg2km_f_beyond_70_is_undefined(tc)
            tc.verifyError(@() smsim.deg2km_f(0, 0, 70.5, 0), 'smsim:reff:undefined');
        end
        function km2deg_and_deg2km_are_inverse_to_within_table_error(tc)
            [n, e] = smsim.deg2km_f(35, 11, 34, 10);
            [lat, lon] = smsim.km2deg_f(n, e, 34, 10);
            tc.verifyEqual([lat lon], [35 11], 'AbsTol', 1e-3);
        end
        % ------------------------------------------------------------------------------------------- yintrf
        function yintrf(tc)
            xa = [1 2 4 8]; ya = [10 20 15 5];
            xd = fliplr(xa); yd = fliplr(ya);
            xg = [0.5 1.0 1.5 2.0 3.0 4.0 6.0 8.0 9.0 3.3 7.77];
            rows = TestReff.tag('YINT');
            tc.assertEqual(numel(rows), 11);
            for i = 1:11
                tc.verifyEqual(single(smsim.yintrf(xg(i), xa, ya)), TestReff.f(rows{i}{2}), sprintf('x %g', xg(i)));
                tc.verifyEqual(single(smsim.yintrf(xg(i), xd, yd)), TestReff.f(rows{i}{3}), sprintf('x %g (descending)', xg(i)));
            end
        end
        % ------------------------------------------------------------------------------------------- q_f, gsprd
        function q_f(tc)
            cfg = [1 1000 0 1.4242 1.4242 1 893 0.32 3.7; 1 600 0.4 2 6 3 200 0.8 3.5; ...
                1 1000 0 3 3 3 500 0.5 3.7; 0.5 200 0.2 1 2 10 800 0.9 3.7];
            fs = [0 0.1 0.5 1 1.4242 2 3 5.5 6 10 100];
            rows = TestReff.tag('QF');
            tc.assertEqual(numel(rows), 44);
            n = 0;
            for k = 1:4
                c = num2cell(cfg(k, :));
                s = smsim.q_f_setup(c{:});
                sff = smsim.ff_q_f_setup(c{:});
                for f = fs
                    n = n + 1;
                    tc.assertEqual(str2double(rows{n}{1}), k);
                    tc.verifyEqual(single(smsim.q_f(s, f)), TestReff.f(rows{n}{3}), sprintf('q_f cfg %d f %g', k, f));
                    tc.verifyEqual(smsim.q_f(sff, f), smsim.q_f(s, f));
                end
            end
        end
        function gsprd_f_gsprd_q_f_gsprd_q_avg_f(tc)
            [rl, aa, bb, mm] = TestReff.gsprd_configs();
            rg = [0.1 0.5 1.0 1.5 4.0 10.0 50.0 69.9 70.0 100.0 139.99 140.0 300.0 1000.0];
            mags = [5.0 6.5 7.5];
            rows = TestReff.tag('GSPRD');
            tc.assertEqual(numel(rows), 4 * 3 * 14);
            n = 0;
            for ic = 1:4
                for im = 1:3
                    mag = mags(im);
                    g1 = smsim.gsprd_f_setup(1.0, numel(rl{ic}), rl{ic}, aa{ic}, bb{ic}, mm{ic}, mag);
                    g2 = smsim.gsprd_q_f_setup(1.0, numel(rl{ic}), rl{ic}, aa{ic}, bb{ic}, mm{ic}, mag, 1000.0, 3.7, 10.0);
                    g3 = smsim.gsprd_q_avg_f_setup(1.0, numel(rl{ic}), rl{ic}, aa{ic}, bb{ic}, mm{ic}, mag, 893.0, 3.5, 2.5, 0.01);
                    for r = rg
                        n = n + 1;
                        row = rows{n};
                        tc.assertEqual([str2double(row{1}) str2double(row{2})], [ic im]);
                        got = single([smsim.gsprd_f(g1, r), smsim.gsprd_q_f(g2, r), smsim.gsprd_q_avg_f(g3, r)]);
                        tc.verifyEqual(got, TestReff.fs(row(4:6)), sprintf('cfg %d mag %g r %g', ic, mag, r));
                    end
                    tc.verifyEqual([smsim.gsprd_deallocate(g1) smsim.gsprd_deallocate(g2) smsim.gsprd_deallocate(g3)], [1 1 1]);
                end
            end
        end
        function gsprd_f_reference_distance_not_one(tc)
            rg = [0.1 0.5 1.0 1.5 4.0 10.0 50.0 69.9 70.0 100.0 139.99 140.0 300.0 1000.0];
            rows = TestReff.tag('GSPRDR');
            g = smsim.gsprd_f_setup(2.0, 2, [2.0 40.0], [-1.2 0.1], [0 0], [6 6], 6.0);
            tc.assertEqual(numel(rows), numel(rg));
            for i = 1:numel(rg)
                tc.verifyEqual(single(smsim.gsprd_f(g, rg(i))), TestReff.f(rows{i}{2}), sprintf('r %g', rg(i)));
            end
        end
        function gsprd_setup_accepts_more_than_ten_segments(tc)
            % Fortran dimensions geff for 10 segments. Eleven segments of slope -1 give gsprd = r_ref/r.
            g = smsim.gsprd_f_setup(1.0, 11, 1:11, -ones(1, 11), zeros(1, 11), 6 * ones(1, 11), 6.0);
            for r = [0.5 1.0 5.5 10.5 30.0]
                tc.verifyEqual(smsim.gsprd_f(g, r), 1 / r, 'RelTol', 1e-6);
            end
        end
        function zbrent_on_gsprd_q_avg_f(tc)
            avgs = [1e-3 1e-2 3e-2 0.1 0.5];
            rows = TestReff.tag('ZBG');
            tc.assertEqual(numel(rows), 5);
            for k = 1:5
                g = smsim.gsprd_q_avg_f_setup(1.0, 3, [1 70 140], [-1.3 0.2 -0.5], [0 0 0], [6.5 6.5 6.5], 7.0, 893.0, 3.7, 10.0, avgs(k));
                root = smsim.zbrent(@(x) smsim.gsprd_q_avg_f(g, x), 1, 2000, 0.001);
                tc.verifyEqual(single(root), TestReff.f(rows{k}{3}), sprintf('avg %g', avgs(k)));
            end
        end
        % ------------------------------------------------------------------------------------------- reff.for subroutines
        function finddistanceandazimuth(tc)
            fl = [0 34 -10]; fo = [0 -118 170];
            sx = single([0.5 -0.5 3 -3 0 0 10 0.25]); sy = single([0.5 0.5 -3 -3 0.7 -0.7 0 -9]);
            rows = TestReff.tag('FDA'); rows0 = TestReff.tag('FDA0');
            tc.assertEqual([numel(rows) numel(rows0)], [72 3]);
            n = 0;
            for kf = 1:3
                for i = 1:3
                    for j = 1:8
                        n = n + 1;
                        if kf == 1
                            sla = single(fl(i)) + sx(j); slo = single(fo(i)) + sy(j);
                        elseif kf == 2
                            sla = single(20) * abs(sx(j)) + single(1); slo = single(45) * single(j);
                        else
                            sla = single(20) * sx(j); slo = single(20) * sy(j);
                        end
                        [epi, azi] = smsim.finddistanceandazimuth(fl(i), fo(i), sla, slo, kf);
                        tc.assertEqual(str2double(rows{n}{1}), kf);
                        tc.verifyEqual(single([epi azi]), TestReff.fs(rows{n}(2:3)), sprintf('kf %d i %d j %d', kf, i, j));
                    end
                end
                [epi, azi] = smsim.finddistanceandazimuth(fl(1), fo(1), fl(1), fo(1), kf);
                tc.verifyEqual(single([epi azi]), TestReff.fs(rows0{kf}(2:3)));
            end
        end
        function findsubfaultdistance(tc)
            rs = [5 30]; hs = [0 3]; sts = [0 30]; f2s = [0 45 90]; dips = [90 45 20]; dls = [1.5 2]; ii = [1 2 5]; jj = [1 3 4];
            rows = TestReff.tag('FSD');
            tc.assertEqual(numel(rows), 2 * 2 * 2 * 3 * 3 * 2 * 3);
            n = 0;
            for r = rs
                for h = hs
                    for st = sts
                        for f2 = f2s
                            for dp = dips
                                for dl = dls
                                    for q = 1:3
                                        n = n + 1;
                                        d = smsim.findsubfaultdistance(r, h, st, f2, dp, dl, dl, ii(q), jj(q));
                                        tc.verifyEqual(single(d), TestReff.f(rows{n}{1}), sprintf('row %d', n));
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
        function site_coords_in_degrees(tc)
            sx = [0.3 -0.3 10 0 100 20]; sy = [0.4 0.4 45 90 200 -30];
            rows = TestReff.tag('SCD');
            tc.assertEqual(numel(rows), 3 * 3 * 6);
            n = 0;
            for kf = 1:3
                for i = 1:3
                    flat = single(5) + single(20) * single(i); flon = single(-100) + single(40) * single(i);
                    for j = 1:6
                        n = n + 1;
                        if kf == 1
                            sla = flat + single(sx(j)); slo = flon + single(sy(j));
                        elseif kf == 2
                            sla = abs(single(sx(j))) * single(10); slo = abs(single(sy(j))) * single(3);
                        else
                            sla = single(sx(j)); slo = single(sy(j));
                        end
                        [a, b] = smsim.site_coords_in_degrees(flat, flon, sla, slo, kf);
                        tc.verifyEqual(single([a b]), TestReff.fs(rows{n}(2:3)), sprintf('scd %d %d %d', kf, i, j));
                    end
                end
            end
        end
        % ------------------------------------------------------------------------------------------- getinputparameters
        function getinputparameters_all_cases(tc)
            blocks = TestReff.gip_blocks();
            c = TestReff.cases('reff_cases.list');
            names = fieldnames(c);
            ok = {};
            for i = 1:numel(names), if strcmp(c.(names{i}){2}, 'ok'), ok{end+1} = names{i}; end, end %#ok<AGROW>
            tc.assertEqual({blocks.name}, ok);
            tc.assertGreaterThanOrEqual(numel(ok), 34);
            for b = blocks
                evalc('p = smsim.getinputparameters(smsim.Records.from_file([TestRef.ref() ''/reff_runs/c_'' b.name ''.ctl'']), false);');
                ctx = b.name;
                tc.verifyEqual(single([p.FaultStrike p.FaultDip p.h p.FaultLat p.FaultLon]), TestReff.fs(b.GIP1), ctx);
                tc.verifyEqual(single([p.FaultLength p.FaultWidth p.dl p.dw p.stress_ref p.amag p.stress]), TestReff.fs(b.GIP3), ctx);
                tc.verifyEqual(single([p.fr1 p.qr1 p.s1 p.ft1 p.ft2 p.fr2 p.qr2 p.s2 p.c_q p.fq p.r_ref]), TestReff.fs(b.GIP4), ctx);
                g2 = b.GIP2;
                tc.verifyEqual([double(p.move_site) p.isitecoordflag p.numberOfSites p.nl p.nw p.nsubs double(p.specify_length) ...
                    double(p.specify_width) p.nsprd_segs], cellfun(@str2double, g2(1:9)), ctx);
                tc.verifyEqual(g2{10}, ['|' strtrim(p.fault_type)], ctx);
                tc.verifyEqual(size(b.S, 1), p.nsprd_segs, ctx);
                for i = 1:p.nsprd_segs
                    tc.verifyEqual(single([p.rlow(i) p.a_s(i) p.b_s(i) p.m_s(i)]), TestReff.fs(b.S{i}), ctx);
                end
                tc.verifyEqual(size(b.L, 1), p.numberOfSites, ctx);
                for i = 1:p.numberOfSites
                    tc.verifyEqual(single(p.siteLocation(i, :)), TestReff.fs(b.L{i}), ctx);
                end
                stem = b.GIPF(2:41);
                stem40 = [p.f_stem repmat(' ', 1, 40)];
                tc.verifyEqual(stem, stem40(1:40), ctx);
            end
        end
        function getinputparameters_stops(tc)
            runs = [TestRef.ref() '/reff_runs'];
            try
                evalc('smsim.getinputparameters(smsim.Records.from_file([runs ''/c_bad_version.ctl'']), false)');
                tc.verifyFail('no stop');
            catch ME
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Value');
                tc.verifyTrue(contains(ME.message, 'wrong version'));
            end
            try
                evalc('smsim.getinputparameters(smsim.Records.from_file([runs ''/c_bad_move_strike.ctl'']), false)');
                tc.verifyFail('no stop');
            catch ME
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Value');
                tc.verifyTrue(contains(ME.message, 'strike'));
            end
        end
        % ------------------------------------------------------------------------------------------- text routines of the reff copy
        function reff_copies_of_trim_c_upstr_and_skipcmnt_match_matlab(tc)
            txt = fileread([TestRef.ref() '/standalone_str_cases.txt']);
            ln = regexp(txt, '\r?\n', 'split'); ln = ln(1:end - 1);
            cases = cellfun(@(s) [s(5:end) repmat(' ', 1, 60 - numel(s(5:end)))], ln, 'UniformOutput', false);
            trim = TestReff.tag_raw('RTRIM'); ups = TestReff.tag_raw('RUPSTR');
            tc.assertEqual(numel(trim), numel(cases));
            tc.assertEqual(numel(ups), numel(cases));
            for i = 1:numel(cases)
                s = cases{i};
                [t, nc] = smsim.trim_c(s);
                bar = find(trim{i} == '|', 1);
                tc.verifyEqual(str2double(trim{i}(1:bar - 1)), nc, sprintf('nchar of %s', s));
                tc.verifyEqual(trim{i}(bar + 1:bar + 60), t(1:60), sprintf('trim_c of %s', s));
                bar = find(ups{i} == '|', 1);
                tc.verifyEqual(ups{i}(bar + 1:bar + 60), smsim.upstr(s), sprintf('upstr of %s', s));
            end
            out = TestReff.tag_raw('RSK');
            pos = 1;
            for k = 1:5
                rec = smsim.Records.from_file(sprintf('%s/standalone_sk%d.txt', TestRef.ref(), k));
                while true
                    comments = rec.skipcmnt();
                    tc.assertTrue(strncmp(out{pos}, sprintf('N%2d', k), 3));
                    nums = sscanf(out{pos}(4:end), '%d');
                    tc.verifyEqual(nums(end), numel(comments));
                    pos = pos + 1;
                    for j = 1:numel(comments)
                        tc.assertTrue(strncmp(out{pos}, sprintf('C%2d%3d |', k, j), 8));
                        bar = find(out{pos} == '|', 1);
                        c = comments{j};
                        tc.verifyEqual(out{pos}(bar + 1:bar + 80), [c repmat(' ', 1, 80 - numel(c))]);
                        pos = pos + 1;
                    end
                    if rec.eof(), break, end
                    nxt = rec.read_a(100);
                    tc.assertTrue(strncmp(out{pos}, sprintf('L%2d |', k), 5));
                    bar = find(out{pos} == '|', 1);
                    nxt50 = [nxt repmat(' ', 1, 50 - numel(nxt))];
                    tc.verifyEqual(out{pos}(bar + 1:bar + 50), nxt50(1:50));
                    pos = pos + 1;
                    if rec.eof()
                        nums = sscanf(out{pos}(4:end), '%d');
                        tc.verifyEqual(nums(end), 0);
                        pos = pos + 1;
                        break
                    end
                end
            end
            tc.verifyEqual(pos, numel(out) + 1);
        end
    end
    methods (Static)
        function r = reff_for(p, nl)
            d = smsim.compute_distances(p.FaultLat, p.FaultLon, p.FaultLength, p.FaultWidth, p.FaultStrike, p.FaultDip, ...
                p.h, 10.0, 45.0, 2, 20.0 / nl, 0.1, nl, 1, p.fr1, p.qr1, p.s1, p.ft1, p.ft2, p.fr2, ...
                p.qr2, p.s2, p.c_q, p.fq, p.r_ref, p.nsprd_segs, p.rlow, p.a_s, p.b_s, p.m_s, p.amag);
            r = d.reff;
        end
        function fn = funcs()
            o = single(1); t = single(2); h = single(3);
            fn = {@(x) x * x - t, @(x) x * x * x - x - o, @(x) x - o, @(x) o / x - single(0.3), @(x) single(5) - x * x * x, ...
                @(x) x * x * x * x * x - h * x + o, @(x) single(50) / (x + o) - single(7) + single(0.01) * x, ...
                @(x) (x - o) * (x - o) * (x - o) - single(0.5) * x};
        end
        function [rl, aa, bb, mm] = gsprd_configs()
            rl = {[1 70 140], 1, [1 50], [1 5 12 30 60 90 140 200 400 800]};
            aa = {[-1.3 0.2 -0.5], -1, [-1.1 -0.5], [-1 -0.8 -0.5 0.1 0.3 -0.2 -1 -1.4 -0.3 0]};
            bb = {[0 0 0], 0.1, [0.05 0.05], [0 0.01 0 0.02 0 0.03 0 0 0.01 0]};
            mm = {[6.5 6.5 6.5], 6.0, [6.5 6.5], 6 * ones(1, 10)};
        end
        function blocks = gip_blocks()
            L = TestReff.lines_of([TestRef.ref() '/reff_subs.txt']);
            blocks = struct('name', {}, 'GIP1', {}, 'GIP2', {}, 'GIP3', {}, 'GIP4', {}, 'GIPF', {}, 'S', {}, 'L', {});
            cur = 0;
            for i = 1:numel(L)
                ln = L{i};
                if strncmp(ln, 'GIP ', 4)
                    cur = cur + 1;
                    blocks(cur).name = strtrim(ln(5:end));
                    blocks(cur).S = {}; blocks(cur).L = {};
                elseif cur > 0 && strncmp(ln, 'GIP', 3)
                    tk = strtok(ln);
                    rest = strtrim(ln(numel(tk) + 1:end));
                    switch tk
                        case 'GIPS', blocks(cur).S{end+1, 1} = strsplit(rest);
                        case 'GIPL', blocks(cur).L{end+1, 1} = strsplit(rest);
                        case 'GIPF', blocks(cur).GIPF = ln(numel(tk) + 2:end);
                        otherwise, blocks(cur).(tk) = strsplit(rest);
                    end
                end
            end
        end
    end
end
