classdef TestExsimSame < matlab.unittest.TestCase
    %TESTEXSIMSAME  Routines of exsim_dmb_included_subprograms.for that are identical to routines already ported in smsim, run
    %   against Fortran drivers that include the EXSIM file, and the helper routines that the extreme-input runs needed.
    %   Port of test_exsim_same.py and the MATLAB-relevant parts of test_exsim_extreme_units.py.
    %   Reference: reference/data/exsim/same_*.txt and same_*.out, written by reference/harness/exsim/test_exsim_same.for
    %   (make_exsim_same.py, run_exsim_same.sh). The routines are trim_c, upstr, skip, skipcmnt, get_lun, avg_std, time_diff,
    %   ran1, gasdev, locate, locate_d, yintrf, zbrent, find_h, dist_3df, km2deg_f, deg2km_f, gsprd_f and buttrlcf.
    %   zbrent, find_h and dist_3df are the ff_subprograms.for versions (smsim.ff_zbrent, smsim.ff_find_h, smsim.ff_dist_3df).
    %   Tolerance: none, every single value equals the Fortran value (the float64 buttrlcf of smsim is compared at 1e-5).
    %   Each method runs the cases of one Python test and collects the failures, so the results table stays short.
    methods (Static)
        function r = rows(name, prefix)
            %ROWS  Token cells (without the prefix) of the lines 'prefix ...' of reference/data/exsim/same_<name>.txt.
            ln = TestExsimRef.words([TestExsimRef.ref() '/same_' name '.txt']);
            r = {};
            for k = 1:numel(ln)
                if strncmp(ln{k}, [prefix ' '], numel(prefix) + 1) || strcmp(ln{k}, prefix)
                    t = regexp(strtrim(ln{k}(numel(prefix) + 1:end)), '\s+', 'split');
                    if isequal(t, {''}), t = {}; end
                    r{end+1} = t; %#ok<AGROW>
                end
            end
        end
        function r = lines(name, prefix)
            %LINES  Raw lines 'prefix ...' of the extra output.
            ln = TestExsimRef.words([TestExsimRef.ref() '/same_' name '.txt']);
            r = ln(strncmp(ln, [prefix ' '], numel(prefix) + 1));
        end
        function s = bars(line)
            s = line(find(line == '|', 1) + 1:find(line == '|', 1, 'last') - 1);
        end
        function out = stdout(name)
            %STDOUT  Lines of same_<name>.out without the gfortran note on signalling flags.
            ln = TestExsimRef.words([TestExsimRef.ref() '/same_' name '.out']);
            out = ln(~strncmp(ln, 'Note:', 5));
        end
        function tf = same(a, b)
            %SAME  True if two arrays are equal as single, a NaN equalling a NaN.
            tf = isequaln(single(a), single(b));
        end
        function f = zfuncs()
            %ZFUNCS  The eight functions of the zbrent test, in single precision.
            one = single(1); two = single(2); three = single(3);
            f = {@(x) x * x - two, @(x) x * x * x - x - one, @(x) x - one, @(x) one / x - single(0.3), ...
                @(x) single(5) - x * x * x, @(x) x * x * x * x * x - three * x + one, ...
                @(x) single(50) / (x + one) - single(7) + single(0.01) * x, ...
                @(x) (x - one) * (x - one) * (x - one) - single(0.5) * x};
        end
        function j = fortran_locate(xx, x)
            %FORTRAN_LOCATE  Literal transcription of the Numerical Recipes locate of exsim_dmb_included_subprograms.for (1-based).
            n = numel(xx);
            jl = 0; ju = n + 1;
            ascnd = xx(n) >= xx(1);
            while ju - jl > 1
                jm = floor((ju + jl) / 2);
                if (x >= xx(jm)) == ascnd, jl = jm; else, ju = jm; end
            end
            if x == xx(1), j = 1; elseif x == xx(n), j = n - 1; else, j = jl; end
        end
        function [out, R] = d3df_run()
            %D3DF_RUN  The geographic and Cartesian grids of the dist_3df test: screen text and the result matrices
            %   (one row per call: d_jb az_jb d_cd2f az_cd2f d_c az_c d_sta_n d_sta_e rx_nga ry0_nga icase_cd2f icase_c icase_jb).
            F = @single;
            rlat = [34 0 -20 60]; rlon = [-118 0 150 10];
            strikes = [0 45 120 300]; dips = [90 60 30 0]; hs = [0 5]; w1s = [0 2.5];
            offs = F([-0.3 0 0.1 0.2 0.5]);
            kn = [-15 -3 0 4 12 35];
            kref = [0 0; 10 -20];
            fn = @d3df_calls_;
            out = evalc('R = fn(rlat, rlon, strikes, dips, hs, w1s, offs, kn, kref);');
        end
    end
    methods (Test)
        function trim_c_and_upstr(tc)
            tab = sprintf('\t');
            inputs = {' abc ', 'abc', '   leading', 'trailing   ', '  both  ends  ', [tab 'tab lead'], ['tab trail' tab], 'x', ' ', ...
                'a  b   c', ['a' tab 'b'], '1234567890123456789012345678901234567890', '  123456789012345678901234567890123456', ...
                [tab ' mix' tab ' of ' tab 'tabs ']};
            rows = TestExsimSame.lines('extra', 'TRIM');
            tc.assertEqual(numel(rows), numel(inputs));
            bad = {};
            for k = 1:numel(inputs)
                s = inputs{k};
                [got, nc] = smsim.trim_c([s repmat(' ', 1, 40 - numel(s))]);
                t = strsplit(strtrim(rows{k}));
                if nc ~= str2double(t{2}) || ~strcmp(got, TestExsimSame.bars(rows{k}))
                    bad{end+1} = sprintf('trim_c case %d: [%s] %d vs [%s]', k, got, nc, rows{k}); %#ok<AGROW>
                end
            end
            ups = {'MiXed Case 123 [ ] { } ~ `', 'abcxyz ABCXYZ @ ` {', 'already UPPER', 'z{|}~ a@[]^_'};
            rows = TestExsimSame.lines('extra', 'UP');
            tc.assertEqual(numel(rows), 4);
            for k = 1:4
                s = ups{k};
                if ~strcmp(smsim.upstr([s repmat(' ', 1, 40 - numel(s))]), TestExsimSame.bars(rows{k}))
                    bad{end+1} = sprintf('upstr case %d', k); %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function skip_and_skipcmnt(tc)
            a = {'! comment 1', '! comment 2', '  | bar comment', 'data line A', '!c after', 'data line B', 'plain line', ...
                'plain line 2', '! trailing c1', '   ! trailing c2'};
            ref = TestExsimRef.words([TestExsimRef.ref() '/same_extra.txt']);
            com = {}; k = 0;
            for i = 1:numel(ref)
                if strncmp(ref{i}, 'SKCMNT', 6)
                    t = strsplit(strtrim(ref{i})); k = str2double(t{2}); com{k} = {}; %#ok<AGROW>
                elseif strncmp(ref{i}, 'CM ', 3)
                    com{k}{end+1} = TestExsimSame.bars(ref{i}); %#ok<AGROW>
                end
            end
            lines = cellfun(@TestExsimSame.bars, ref(strncmp(ref, 'LINE ', 5)), 'UniformOutput', false);
            r = smsim.Records(a);
            g = cell(1, 4);
            g{1} = r.skipcmnt(); l1 = r.read_a(80);
            g{2} = r.skipcmnt(); l2 = r.read_a(80);
            smsim.skip(r, -3); smsim.skip(r, 0); smsim.skip(r, 1);
            l3 = r.read_a(80);
            g{3} = r.skipcmnt();
            r2 = smsim.Records({'not a comment', '! c', 'data'});
            g{4} = r2.skipcmnt(); l4 = r2.read_a(80);
            tc.verifyEqual({l1, l2, l3, l4}, lines);
            tc.verifyEqual(lines, {'data line A', 'data line B', 'plain line 2', 'data'});
            tc.verifyEqual(cellfun(@numel, g), [3 1 2 2]);
            for q = 1:4, tc.verifyEqual(g{q}, com{q}, sprintf('comments %d', q)); end
        end

        function get_lun_matches_fortran(tc)
            rows = TestExsimSame.rows('extra', 'LUN');
            tc.assertEqual(numel(rows), 91);
            open_units = 40; bad = {};
            for q = 1:numel(rows)
                k = str2double(rows{q}{1}); lun = str2double(rows{q}{2});
                if k == 0
                    if smsim.get_lun(40) ~= lun || lun ~= 99, bad{end+1} = 'k=0'; end %#ok<AGROW>
                    continue
                end
                if k == -1
                    if smsim.get_lun(40) ~= lun, bad{end+1} = 'k=-1'; end %#ok<AGROW>
                    continue
                end
                open_units(end+1) = k; %#ok<AGROW>
                if smsim.get_lun(open_units) ~= lun, bad{end+1} = sprintf('k=%d', k); end %#ok<AGROW>
            end
            tc.verifyEqual(str2double(rows{end}{2}), 99);
            tc.verifyEqual(smsim.get_lun(10:99), -1);
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function ran1_exact_and_state(tc)
            seeds = [1 309 12345 2147483646 0 -77];
            ran = TestExsimSame.rows('extra', 'RAN'); st = TestExsimSame.rows('extra', 'RANST');
            bad = {};
            for s = seeds
                want = [];
                for q = 1:numel(ran), if str2double(ran{q}{1}) == s, want(end+1, 1) = TestExsimRef.tok(ran{q}{3}); end, end %#ok<AGROW>
                idum = NaN;
                for q = 1:numel(st), if str2double(st{q}{1}) == s, idum = str2double(st{q}{2}); end, end
                if s < 0, is = s; else, is = -abs(s); end
                rng = smsim.Rng(is);
                got = rng.ran1_array(300);
                if numel(want) ~= 300 || ~TestExsimSame.same(got, want) || rng.idum ~= idum
                    bad{end+1} = sprintf('ran1 seed %d', s); %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function gasdev_exact_and_state(tc)
            seeds = [1 309 12345 2147483646 0 -77];
            gas = TestExsimSame.rows('extra', 'GAS'); st = TestExsimSame.rows('extra', 'GASST');
            gr = TestExsimSame.rows('extra', 'GASRAN'); gg = TestExsimSame.rows('extra', 'GASGAS');
            bad = {};
            for s = seeds
                want = [];
                for q = 1:numel(gas), if str2double(gas{q}{1}) == s, want(end+1, 1) = TestExsimRef.tok(gas{q}{3}); end, end %#ok<AGROW>
                idum = NaN; nr = []; ng = [];
                for q = 1:numel(st), if str2double(st{q}{1}) == s, idum = str2double(st{q}{2}); end, end
                for q = 1:numel(gr), if str2double(gr{q}{1}) == s, nr = TestExsimRef.tok(gr{q}{2}); end, end
                for q = 1:numel(gg), if str2double(gg{q}{1}) == s, ng = TestExsimRef.tok(gg{q}{2}); end, end
                if s < 0, is = s; else, is = -abs(s); end
                rng = smsim.Rng(is);
                got = rng.gasdev_array(301);
                ok = numel(want) == 301 && TestExsimSame.same(got, want) && rng.idum == idum;
                ok = ok && TestExsimSame.same(rng.ran1(), nr) && TestExsimSame.same(rng.gasdev(), ng);
                if ~ok, bad{end+1} = sprintf('gasdev seed %d', s); end %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function avg_std_matches_fortran(tc)
            F = @single;
            rows = TestExsimSame.rows('extra', 'AVGSTD');
            tc.assertEqual(numel(rows), 12);
            sets = [1 1; 2 2; 3 5; 4 17; 5 60; 6 3];
            bad = {};
            for k = 1:6
                ic = sets(k, 1); n = sets(k, 2);
                d = zeros(n, 1, 'single');
                for i = 1:n
                    d(i) = F(1.5) + F(2) * smsim.sinf(F(0.7) * F(i * ic)) + F(0.03) * F(i);
                    if ic == 6, d(i) = F(1.0e-3) * smsim.powf(F(10), F(i)); end
                end
                idx = d <= 0;
                d(idx) = F(0.01) * F(find(idx));
                for it = 1:2
                    ref = rows{2 * k + it - 2};
                    [a, s] = smsim.avg_std(d, it);
                    if str2double(ref{2}) ~= n || ~TestExsimSame.same([a s], [TestExsimRef.tok(ref{4}) TestExsimRef.tok(ref{5})])
                        bad{end+1} = sprintf('avg_std set %d itype %d: %.9g %.9g vs %s %s', ic, it, a, s, ref{4}, ref{5}); %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function time_diff_matches_fortran(tc)
            rows = TestExsimSame.rows('extra', 'TD');
            tc.assertEqual(numel(rows), 7);
            bad = {};
            for k = 1:7
                if ~TestExsimSame.same(smsim.time_diff(rows{k}{1}, rows{k}{2}), TestExsimRef.tok(rows{k}{3}))
                    bad{end+1} = rows{k}{1}; %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function buttrlcf_float64_and_float32_versions(tc)
            fcv = [0 0.05 0.5 2]; nov = [1 2 4 8];
            rows = TestExsimSame.rows('extra', 'BUTT');
            tc.assertEqual(numel(rows), 4 * 4 * 24);
            n = 0; bad = {};
            for fc = fcv
                for no = nov
                    fv = zeros(24, 1, 'single'); ref = fv;
                    for k = 1:24
                        fv(k) = TestExsimRef.tok(rows{n + k}{3});
                        ref(k) = TestExsimRef.tok(rows{n + k}{4});
                    end
                    g64 = smsim.buttrlcf(fv, fc, no);
                    g32 = exsim.buttrlcf(fv, fc, no);
                    if ~(all(abs(double(g64(:)) - double(ref)) <= 1e-30 + 1e-5 * abs(double(ref))))
                        bad{end+1} = sprintf('float64 fc %g norder %d', fc, no); %#ok<AGROW>
                    end
                    if ~isa(g32, 'single') || ~TestExsimSame.same(g32, ref)
                        bad{end+1} = sprintf('float32 fc %g norder %d', fc, no); %#ok<AGROW>
                    end
                    n = n + 24;
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function locate_and_locate_d(tc)
            xa = single([1 2 4 8 16 32]); xd = fliplr(xa);
            xs = single([0.5 1.5 1.5 2.5 100 200 1e6]);
            xg = [0.5 1 1.5 2 3 4 5 8 10 16 20 31.9 32 40 0];
            dg = [0.5 1 1.5 2 3 4 5 8 10 16 20 31.9 32 40 0.1];
            loca = TestExsimSame.rows('main', 'LOCA'); locd = TestExsimSame.rows('main', 'LOCD'); locs = TestExsimSame.rows('main', 'LOCS');
            lda = TestExsimSame.rows('main', 'LDA'); ldd = TestExsimSame.rows('main', 'LDD');
            tc.assertEqual([numel(loca) numel(locd) numel(locs) numel(lda) numel(ldd)], 15 * ones(1, 5));
            bad = {};
            for i = 1:15
                x = single(xg(i));
                if smsim.locate(xa, x) ~= str2double(loca{i}{2}), bad{end+1} = sprintf('loca %d', i); end %#ok<AGROW>
                if smsim.locate(xd, x) ~= str2double(locd{i}{2}), bad{end+1} = sprintf('locd %d', i); end %#ok<AGROW>
                if smsim.locate(xs, x) ~= str2double(locs{i}{2}), bad{end+1} = sprintf('locs %d', i); end %#ok<AGROW>
                if smsim.locate_d(double(xa), dg(i)) ~= str2double(lda{i}{2}), bad{end+1} = sprintf('lda %d', i); end %#ok<AGROW>
                if smsim.locate_d(double(xd), dg(i)) ~= str2double(ldd{i}{2}), bad{end+1} = sprintf('ldd %d', i); end %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function zbrent_converges_like_the_exsim_version(tc)
            brackets = [1 2; 0 3; 1 5; 0.5 10; 0 4; -1 1; 0.1 100; -3 4.5];
            tols = [0.1 0.001 1e-6 1e-8];
            funcs = TestExsimSame.zfuncs();
            bad = {};
            for idx = 1:9
                rows = TestExsimSame.rows('main', sprintf('ZB%d', idx));
                tc.assertEqual(numel(rows), 4);
                for k = 1:4
                    if idx < 9, f = funcs{idx}; b = brackets(idx, :); else, f = funcs{2}; b = [3 0]; end
                    got = single(smsim.ff_zbrent(f, b(1), b(2), tols(k)));
                    if ~TestExsimSame.same(got, TestExsimRef.tok(rows{k}{2}))
                        bad{end+1} = sprintf('zbrent func %d tol %g: %.9g vs %s', idx, tols(k), got, rows{k}{2}); %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function zbrent_unbracketed_root_prints_and_stops(tc)
            err = [];
            out = evalc('try, smsim.ff_zbrent(@(x) x * x + single(1), 0, 1, 0.001); catch ME_, err = ME_; end');
            tc.assertNotEmpty(err);
            tc.verifyEqual(err.identifier, 'smsim:FortranStop:Runtime');
            tc.verifyEqual(splitlines_(out), TestExsimSame.stdout('zb_stop'));
        end

        function zbrent_iteration_limit_prints_and_returns_b(tc)
            fsgn = @(x) single(x > 0) - single(x < 0);
            got = [];
            out = evalc('got = smsim.ff_zbrent(fsgn, -0.7, 1.0, 0.0);');
            tc.verifyEqual(splitlines_(out), TestExsimSame.stdout('zb_iter'));
            tc.verifyEqual(TestExsimSame.stdout('zb_iter'), {'  zbrent exceeding maximum iterations'});
            ref = TestExsimSame.rows('zb_iter', 'ZBITER');
            tc.verifyTrue(TestExsimSame.same(got, TestExsimRef.tok(ref{1}{1})));
        end

        function find_h_all_cases_and_nan(tc)
            rxs = [-3 2 5 10 14]; rzs = [-2 1 3 6 9];
            rows = TestExsimSame.rows('main', 'FINDH');
            tc.assertEqual(numel(rows), 25);
            cases = []; k = 0; bad = {};
            out = evalc(['for rx_ = rxs, for rz_ = rzs, k = k + 1; [h_, ic_] = smsim.ff_find_h(rx_, rz_, 1, 6, 2, 10); ' ...
                'cases(end+1) = ic_; if ~TestExsimSame.same(h_, TestExsimRef.tok(rows{k}{3})) || ic_ ~= str2double(rows{k}{4}), ' ...
                'bad{end+1} = sprintf(''%g %g'', rx_, rz_); end, end, end']);
            tc.verifyEqual(sort(unique(cases)), 1:9);
            tc.verifyEmpty(out);
            tc.verifyEmpty(bad, strjoin(bad, newline));
            ref = TestExsimSame.rows('findh_nan', 'FINDHNAN');
            out = evalc('[h2, ic2] = smsim.ff_find_h(NaN, 1, 1, 6, 2, 10, -1.5, -3);');
            tc.verifyEqual([double(h2) ic2], [double(TestExsimRef.tok(ref{1}{1})) str2double(ref{1}{2})]);
            tc.verifyEqual([double(h2) ic2], [-1.5 -3]);
            tc.verifyEqual(splitlines_(out), TestExsimSame.stdout('findh_nan'));
            tc.verifyEqual(TestExsimSame.stdout('findh_nan'), {' ERROR: Region not found in find_h'});
        end

        function dist_3df_geographic_and_cartesian_grids_and_debug_lines(tc)
            geo = TestExsimSame.rows('d3df', 'D3DG'); cart = TestExsimSame.rows('d3df', 'D3DC');
            tc.assertEqual([numel(geo) numel(cart)], [6400 4608]);
            [out, R] = TestExsimSame.d3df_run();
            tc.assertEqual(size(R.geo, 1), 6400);
            tc.assertEqual(size(R.cart, 1), 4608);
            bad = {};
            for w = 1:2
                if w == 1, ref = geo; M = R.geo; nm = 'geographic'; else, ref = cart; M = R.cart; nm = 'cartesian'; end
                for n = 1:numel(ref)
                    want = zeros(1, 10, 'single');
                    for q = 1:10, want(q) = TestExsimRef.tok(ref{n}{q + 1}); end
                    wi = [str2double(ref{n}{12}) str2double(ref{n}{13}) str2double(ref{n}{14})];
                    if ~TestExsimSame.same(M(n, 1:10), want) || ~isequal(M(n, 11:13), wi)
                        bad{end+1} = sprintf('%s row %d', nm, n); %#ok<AGROW>
                        if numel(bad) > 8, break, end
                    end
                end
            end
            tc.verifyEqual(sort(unique([R.geo(:, 11:13); R.cart(:, 11:13)])).', sort(unique([R.geo(:, 11:13); R.cart(:, 11:13)])).');
            icj = [R.geo(:, 13); R.cart(:, 13)];
            tc.verifyEqual(unique(icj(:)).', 1:9);
            got = splitlines_(out);
            want = TestExsimSame.stdout('d3df');
            tc.verifyEqual(numel(got), numel(want));
            tc.verifyEqual(numel(got), 2 * (6400 + 4608));
            tc.verifyTrue(isequal(got, want), 'DEBUG lines of dist_3df differ from the Fortran');
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function km2deg_f_matches_fortran(tc)
            vns = [-50 0 12.5 300]; ves = [-80 0 7.5 250];
            lats = [0 0.5 14.7 34 69.99 70 45]; lons = [-118 0 150.25];
            rows = TestExsimSame.rows('main', 'K2D');
            tc.assertEqual(numel(rows), 336);
            n = 0; bad = {};
            for vn = vns, for ve = ves, for lat = lats, for lon = lons
                n = n + 1;
                [a, b] = smsim.km2deg_f(single(vn), single(ve), single(lat), single(lon));
                if ~TestExsimSame.same([a b], [TestExsimRef.tok(rows{n}{1}) TestExsimRef.tok(rows{n}{2})])
                    bad{end+1} = sprintf('%g %g %g %g', vn, ve, lat, lon); %#ok<AGROW>
                end
            end, end, end, end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function deg2km_f_matches_fortran(tc)
            lats = [-60.5 -1 0 0.3 34 45.5 70 69.5]; offs = [-2 0 0.7 5];
            rows = TestExsimSame.rows('main', 'D2K');
            tc.assertEqual(numel(rows), 128);
            n = 0; bad = {};
            for lat = lats, for oi = offs, for oj = offs
                n = n + 1;
                [a, b] = smsim.deg2km_f(single(lat) + single(oi), single(10) + single(oj), single(lat), single(10));
                if ~TestExsimSame.same([a b], [TestExsimRef.tok(rows{n}{1}) TestExsimRef.tok(rows{n}{2})])
                    bad{end+1} = sprintf('%g %g %g', lat, oi, oj); %#ok<AGROW>
                end
            end, end, end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function yintrf_matches_fortran(tc)
            xa = [1 2 4 8]; ya = [10 20 15 5];
            xd = fliplr(xa); yd = fliplr(ya);
            xg = [0.5 1 1.5 2 3 4 6 8 9 3.3 7.77];
            rows = TestExsimSame.rows('main', 'YINT');
            tc.assertEqual(numel(rows), 11);
            bad = {};
            for i = 1:11
                if ~TestExsimSame.same(smsim.yintrf(xg(i), xa, ya), TestExsimRef.tok(rows{i}{2})), bad{end+1} = sprintf('asc %g', xg(i)); end %#ok<AGROW>
                if ~TestExsimSame.same(smsim.yintrf(xg(i), xd, yd), TestExsimRef.tok(rows{i}{3})), bad{end+1} = sprintf('desc %g', xg(i)); end %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function gsprd_f_with_entry_setup(tc)
            rl = {[1 70 140], 1, [1 50], [1 5 12 30 60 90 140 200 400 800]};
            aa = {[-1.3 0.2 -0.5], -1.0, [-1.1 -0.5], [-1.0 -0.8 -0.5 0.1 0.3 -0.2 -1.0 -1.4 -0.3 0.0]};
            bb = {[0 0 0], 0.1, [0.05 0.05], [0 0.01 0 0.02 0 0.03 0 0 0.01 0]};
            mm = {[6.5 6.5 6.5], 6.0, [6.5 6.5], 6.0 * ones(1, 10)};
            rg = [0.1 0.5 1 1.5 4 10 50 69.9 70 100 139.99 140 300 1000];
            rows = TestExsimSame.rows('main', 'GSPRD');
            tc.assertEqual(numel(rows), 168);
            n = 0; bad = {};
            for ic = 1:4
                for mag = [5 6.5 7.5]
                    g = smsim.gsprd_f_setup(1.0, numel(rl{ic}), rl{ic}, aa{ic}, bb{ic}, mm{ic}, mag);
                    for r = rg
                        n = n + 1;
                        if ~TestExsimSame.same(smsim.gsprd_f(g, single(r)), TestExsimRef.tok(rows{n}{4}))
                            bad{end+1} = sprintf('cfg %d mag %g r %g', ic, mag, r); %#ok<AGROW>
                        end
                    end
                end
            end
            rowsr = TestExsimSame.rows('main', 'GSPRDR');
            g = smsim.gsprd_f_setup(2.0, 2, [2 40], [-1.2 0.1], [0 0], [6 6], 6.0);
            for i = 1:numel(rg)
                if ~TestExsimSame.same(smsim.gsprd_f(g, single(rg(i))), TestExsimRef.tok(rowsr{i}{2}))
                    bad{end+1} = sprintf('reset setup r %g', rg(i)); %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        % ------------------------------------------------------------ test_exsim_extreme_units.py

        function fint_and_wrap32(tc)
            tc.verifyEqual(smsim.ifix([2.9 -2.9 0 2147483520]), [2 -2 0 2147483520]);
            % the x86 conversion gives -2**31 for NaN, Infinity and anything outside the 32-bit range
            tc.verifyEqual(smsim.ifix([NaN Inf -Inf 2147483648 -3.0e9 1.0e38]), -2147483648 * ones(1, 6));
            tc.verifyEqual([smsim.wrap32(2147483647 + 1) smsim.wrap32(-2147483648 - 1)], [-2147483648 2147483647]);
            tc.verifyEqual(smsim.wrap32(-smsim.ifix(2147483648)), -2147483648);   % iseed of a seed of 2147483648
            tc.verifyEqual(smsim.wrap32(12345), 12345);
        end

        function get_npw2_gives_powers_of_two_and_zero_below_one(tc)
            bad = {};
            for n = [1:299 511 512 513 1000 65535 65536 65537 1000000]
                up = 2^ceil(log2(n)); dn = 2^floor(log2(n));
                if exsim.get_npw2(n, 1.0) ~= up, bad{end+1} = sprintf('up %d', n); end %#ok<AGROW>
                if exsim.get_npw2(n, -1.0) ~= dn, bad{end+1} = sprintf('down %d', n); end %#ok<AGROW>
            end
            tc.verifyEqual(arrayfun(@(n) exsim.get_npw2(n, 1.0), [0 -1 -500 -2147483648]), [0 0 0 0]);
            tc.verifyEqual(exsim.get_npw2(2^40, 1.0), -2147483648);   % 2.0**41 is INT of a value beyond the range
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function log_functions_give_ieee_values(tc)
            tc.verifyTrue(smsim.log10f(single(0)) == -Inf && isnan(smsim.log10f(single(-1))) && smsim.log10f(single(1000)) == single(3));
            tc.verifyTrue(smsim.logf(single(0)) == -Inf && isnan(smsim.logf(single(-2))));
        end

        function locate_follows_the_fortran_bisection_for_nan_unsorted_and_equal_tables(tc)
            F = @single;
            tabs = {[1 2 3 4 5], [5 4 3 2 1], [1 1 1 1], [1 NaN 3 4], [NaN NaN NaN NaN], [1 2], [2 1], [1 3 2 4], [1 2 3 Inf], ...
                [-Inf 0 1], [0 0], [1 2 3 NaN], [NaN 2 3 4], [-1 NaN NaN NaN]};
            rs = RandStream('mt19937ar', 'Seed', 3);
            for n = [3 7 16 50]
                t = sort(100 * rand(rs, 1, n));
                tabs{end+1} = t; tabs{end+1} = fliplr(t); %#ok<AGROW>
            end
            pts = [0 1 1.5 2 3 3.5 4 5 6 -1 NaN Inf -Inf 0.5 2.5 50];
            bad = {};
            for q = 1:numel(tabs)
                xx = F(tabs{q});
                want = zeros(size(pts));
                for k = 1:numel(pts)
                    want(k) = TestExsimSame.fortran_locate(xx, F(pts(k)));
                    if smsim.locate(xx, F(pts(k))) ~= want(k), bad{end+1} = sprintf('table %d point %g', q, pts(k)); end %#ok<AGROW>
                end
                if ~isequal(reshape(smsim.locate(xx, F(pts)), size(pts)), want), bad{end+1} = sprintf('table %d array form', q); end %#ok<AGROW>
            end
            % a table of NaN: every test x >= xx(jm) is false and xx(n) >= xx(1) is false, so jl moves up to n - 1
            tc.verifyEqual(smsim.locate(F([-1 NaN NaN NaN]), F(1)), 4);
            % a NaN point: ascending table, x >= xx(jm) false every time, so ju moves down to 1 and j = 0
            tc.verifyEqual(smsim.locate(F(0:4), F(NaN)), 0);
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function c_runtime_float_functions_take_arrays_and_equal_the_scalar_results(tc)
            v = single([0 -1 1e-45 3.4e38 1e39 Inf -Inf NaN 88 -110 2.5 0.3 1e-20]);
            names = {'sinf', 'cosf', 'atanf', 'expf', 'sqrtf', 'log10f', 'logf'};
            refs = {@sin, @cos, @atan, @exp, @(x) sqrt_(x), @(x) log10_(x), @(x) log_(x)};
            bad = {};
            for q = 1:numel(names)
                f = str2func(['smsim.' names{q}]);
                got = f(v);
                sc = zeros(size(v), 'single');
                for k = 1:numel(v), sc(k) = f(v(k)); end
                if ~isa(got, 'single') || ~isequaln(got, sc), bad{end+1} = [names{q} ': array differs from scalar']; end %#ok<AGROW>
                if ~isa(f(v(3)), 'single'), bad{end+1} = [names{q} ': scalar not single']; end %#ok<AGROW>
                want = single(refs{q}(double(v)));
                u = TestRef.ulps(got, want);
                if any(u > 1), bad{end+1} = sprintf('%s: %d ulp from the double result', names{q}, max(u)); end %#ok<AGROW>
            end
            [PA, PB] = ndgrid(v, v);
            grid = smsim.powf(PA, PB);
            loop = zeros(numel(v), 'single');
            for a = 1:numel(v), for b = 1:numel(v), loop(a, b) = smsim.powf(v(a), v(b)); end, end
            if ~isa(grid, 'single') || ~isequaln(grid, loop), bad{end+1} = 'powf: grid differs from scalar results'; end %#ok<AGROW>
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function yintrf_pads_with_zeros_where_smsim_cannot(tc)
            xin = single([1 2 4 8]); yin = single([5 3 9 1]);
            for x = [0.5 1 1.5 3 8 9]
                tc.verifyEqual(exsim.yintrf(x, xin, yin), single(smsim.yintrf(x, xin, yin)));
                tc.verifyEqual(exsim.yintrf(x, fliplr(xin), fliplr(yin)), single(smsim.yintrf(x, fliplr(xin), fliplr(yin))));
            end
            % xin(n) < xin(1) is false for NaN, so Fortran takes the increasing branch and the part beyond n is zero
            tc.verifyTrue(isnan(exsim.yintrf(1.0, single([-1 NaN NaN NaN]), single([338 NaN NaN NaN]))));
            nan_tab = single([NaN NaN NaN NaN]);
            tc.verifyTrue(isnan(exsim.yintrf(1.0, nan_tab, single(0:3))));
            % smsim.yintrf has tables of exactly n values: j + 1 = n is an index error there (IndexError in the Python port)
            threw = false;
            try, smsim.yintrf(1.0, nan_tab, single(0:3)); catch, threw = true; end %#ok<NOCOMMA>
            tc.verifyTrue(threw, 'smsim.yintrf should fail where exsim.yintrf reads the zeros beyond n');
            up_nan_last = single([1 2 3 NaN]);
            tc.verifyEqual(exsim.yintrf(2.5, up_nan_last, single([1 11 21 31])), single(2.5));   % j = 0 reads xin(0) = yin(0) = 0
        end

        function findpeakvalue_ignores_nan_and_keeps_infinity(tc)
            tc.verifyEqual(exsim.findpeakvalue(4, single([NaN NaN NaN NaN])), single(0));
            tc.verifyEqual(exsim.findpeakvalue(4, single([1 NaN -3 2])), single(3));
            tc.verifyEqual(exsim.findpeakvalue(3, single([1 -Inf 2])), single(Inf));
            tc.verifyEqual(exsim.findpeakvalue(2, single([1 7 99])), single(7));
        end


        function computeresponse_damping_above_100_percent_gives_zero(tc)
            % sqrt(1 - damp^2) of a negative number is NaN in Fortran, so every state is NaN and sd = 0. FAILS while
            % smsim.rdrvaa uses MATLAB sqrt, which returns a complex number there (psa about 1 instead of 0).
            acc = ones(600, 1, 'single');
            psa = exsim.computeresponse(acc, single(0.01), single(6), 1000, 1, 3.3);
            tc.verifyEqual(psa, single(0));
        end
        function computeresponse_peak_displacement_for_degenerate_input(tc)
            % computeResponse on a 600-sample series with dt = 0.01 (dur = 6 so that n = ntime = 600, nothing is zeroed). The
            % PSA is sd*omega*omega of the peak displacement sd of smsim.rdrvaa. Fortran values for degenerate input: omega = 0,
            % damping 100 percent (omd = 0) and damping above 100 percent give sd = 0 (every state NaN, never above the peak);
            % an Infinity in the series gives Infinity.
            dt = single(0.01);
            acc = ones(600, 1, 'single');
            ok = true; msg = {};
            freqs = [1 10 3.3];
            for damp_pct = [5 50 0]
                [psa, ~] = exsim.computeresponse(acc, dt, single(6), damp_pct, numel(freqs), freqs);
                for k = 1:numel(freqs)
                    om = single(2) * smsim.f32_pi() * single(freqs(k));
                    sd = smsim.rdrvaa(acc, om, single(damp_pct) * single(0.01), dt);
                    want = single(single(single(sd) * om) * om);
                    if psa(k) ~= want, ok = false; msg{end+1} = sprintf('finite case damp %g freq %g', damp_pct, freqs(k)); end %#ok<AGROW>
                end
            end
            % omega = 0
            psa = exsim.computeresponse(acc, dt, single(6), 5, 1, 0);
            if psa ~= 0, ok = false; msg{end+1} = 'omega 0'; end
            % damping 100 percent
            psa = exsim.computeresponse(acc, dt, single(6), 100, 1, 3.3);
            if psa ~= 0, ok = false; msg{end+1} = 'damping 100 percent'; end
            % an Infinity in the series
            acc2 = acc; acc2(11) = Inf;
            psa = exsim.computeresponse(acc2, dt, single(6), 5, 1, 3.3);
            if ~isinf(psa), ok = false; msg{end+1} = 'Infinity in the series'; end
            tc.verifyTrue(ok, strjoin(msg, ', '));
        end
    end
end

function c = splitlines_(t)
%SPLITLINES_  Lines of screen text, the trailing empty line dropped, a gfortran note on flags removed.
c = regexp(strrep(t, sprintf('\r\n'), sprintf('\n')), '\n', 'split');
if ~isempty(c) && isempty(c{end}), c(end) = []; end
c = c(~strncmp(c, 'Note:', 5));
end

function y = sqrt_(x)
y = sqrt(x); y(x < 0) = NaN;
end

function y = log10_(x)
y = log10(max(x, 0)); y(x < 0) = NaN; y(isnan(x)) = NaN;
end

function y = log_(x)
y = log(max(x, 0)); y(x < 0) = NaN; y(isnan(x)) = NaN;
end

function R = d3df_calls_(rlat, rlon, strikes, dips, hs, w1s, offs, kn, kref)
F = @single;
geo = zeros(0, 13); cart = zeros(0, 13);
for ir = 1:4
    for st = strikes
        for dp = dips
            for h = hs
                for w1 = w1s
                    for oa = offs
                        for ob = offs
                            r = smsim.ff_dist_3df(false, F(rlat(ir)) + oa, F(rlon(ir)) + ob, F(rlat(ir)), F(rlon(ir)), F(h), ...
                                F(st), F(dp), F(w1), F(9), F(0), F(29.4), F(3));
                            geo(end+1, :) = rowof_(r); %#ok<AGROW>
                        end
                    end
                end
            end
        end
    end
end
for ir = 1:2
    for st = strikes
        for dp = dips
            for h = hs
                for w1 = w1s
                    for a = kn
                        for b = kn
                            r = smsim.ff_dist_3df(true, F(kref(ir, 1)) + F(a), F(kref(ir, 2)) + F(b), F(kref(ir, 1)), F(kref(ir, 2)), ...
                                F(h), F(st), F(dp), F(w1), F(9), F(0), F(29.4), F(3));
                            cart(end+1, :) = rowof_(r); %#ok<AGROW>
                        end
                    end
                end
            end
        end
    end
end
R = struct('geo', geo, 'cart', cart);
end

function v = rowof_(r)
v = [double(single([r.d_jb r.az_jb r.d_cd2f r.az_cd2f r.d_c r.az_c r.d_sta_n r.d_sta_e r.rx_nga r.ry0_nga])) ...
    r.icase_cd2f r.icase_c r.icase_jb];
end
