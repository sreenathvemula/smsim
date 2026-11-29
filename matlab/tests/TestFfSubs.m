classdef TestFfSubs < matlab.unittest.TestCase
    %TESTFFSUBS  The routines of ff_subprograms.for against the original file, as test_ff_subs.py. Driver:
    %   reference/harness/test_ff_subs.for, built by build_ff_rv.sh (it includes ff_subprograms.for unedited); its results are
    %   reference/data/ff_rv/ff_<case>.txt and the screen text <case>.out.
    %   smsim.ff_zbrent, smsim.ff_dist_3df, smsim.ff_find_h and smsim.ff_q_f_setup port the four routines of that file that
    %   differ from reff_included_subprograms.for (TestSourceCopies shows which differ). The other routines of the file
    %   (km2deg_f, deg2km_f, yintrf, locate_d, gsprd_f, gsprd_q_f, gsprd_q_avg_f) have the same code as the main library, so
    %   their ports are tested here too, against the ff_subprograms.for build. Every REAL result equals the Fortran value bit
    %   for bit. The Python port compared the azimuth az_jb within 1e-4 degrees, because it rounds a double atan2; this port
    %   calls atan2f of the C runtime and is exact.
    methods (Static)
        function r = rows(case_, prefix)
            r = TestReff.tag(prefix, sprintf('%s/ff_rv/ff_%s.txt', TestRef.ref(), case_));
        end
        function lines = stdout(case_)
            L = TestReff.clean_lines(fileread(sprintf('%s/ff_rv/%s.out', TestRef.ref(), case_)));
            lines = L(~strncmp(L, 'Note:', 5));
        end
    end
    methods (Test)
        % ------------------------------------------------------------------------------------------- zbrent
        function zbrent_converges_like_the_ff_version(tc)
            fn = TestReff.funcs();
            brackets = [1 2; 0 3; 1 5; 0.5 10; 0 4; -1 1; 0.1 100; -3 4.5];
            tols = [0.1 0.001 1e-6 1e-8];
            for idx = 1:9
                rows = TestFfSubs.rows('main', sprintf('ZB%d', idx));
                tc.assertEqual(numel(rows), 4);
                for k = 1:4
                    if idx < 9, f = fn{idx}; br = brackets(idx, :); else, f = fn{2}; br = [3 0]; end
                    got = smsim.ff_zbrent(f, br(1), br(2), tols(k));
                    tc.verifyEqual(single(got), TestReff.f(rows{k}{2}), sprintf('ZB%d tol %g', idx, tols(k)));
                    tc.verifyEqual(got, smsim.zbrent(f, br(1), br(2), tols(k)));   % same arithmetic as the main library
                end
            end
        end
        function zbrent_unbracketed_root_prints_and_stops(tc)
            err = [];
            txt = evalc('try, smsim.ff_zbrent(@(x) x * x + single(1), 0, 1, 0.001); catch ME, err = ME; end');
            tc.verifyNotEmpty(err);
            tc.verifyEqual(err.identifier, 'smsim:FortranStop:Runtime');
            tc.verifyEqual(TestReff.clean_lines(txt), TestFfSubs.stdout('zb_stop'));
            tc.verifyEqual(TestFfSubs.stdout('zb_stop'), {'  root must be bracketed for zbrent; STOPPING EXECUTION'});
        end
        function zbrent_iteration_limit_prints_and_returns_b(tc)
            % sign(x) jumps at its root, so bisection toward 0 never meets the tolerance 2*EPS*|b| in 100 iterations
            fsgn = @(x) single(sign(x));
            txt = evalc('got = smsim.ff_zbrent(fsgn, -0.7, 1.0, 0.0);');
            tc.verifyEqual(TestReff.clean_lines(txt), TestFfSubs.stdout('zb_iter'));
            tc.verifyEqual(TestFfSubs.stdout('zb_iter'), {'  zbrent exceeding maximum iterations'});
            ref = TestFfSubs.rows('zb_iter', 'ZBITER');
            tc.verifyEqual(single(got), TestReff.f(ref{1}{1}));
        end
        % ------------------------------------------------------------------------------------------- find_h
        function find_h_all_cases_and_nan(tc)
            rxs = [-3 2 5 10 14]; rzs = [-2 1 3 6 9];
            rows = TestFfSubs.rows('main', 'FINDH');
            tc.assertEqual(numel(rows), 25);
            cases = []; k = 1;
            txt = evalc(['for rx = rxs, for rz = rzs, [h, ic] = smsim.ff_find_h(rx, rz, 1, 6, 2, 10); ' ...
                'tc.verifyEqual(single(h), TestReff.f(rows{k}{3}), sprintf(''h %g %g'', rx, rz)); ' ...
                'tc.verifyEqual(ic, str2double(rows{k}{4})); cases(end+1) = ic; k = k + 1; end, end']);
            tc.verifyEqual(sort(unique(cases)), 1:9);
            tc.verifyEqual(strtrim(txt), '');
            ref = TestFfSubs.rows('findh_nan', 'FINDHNAN'); ref = ref{1};
            txt = evalc('[h, ic] = smsim.ff_find_h(NaN, 1, 1, 6, 2, 10, -1.5, -3);');
            tc.verifyEqual([single(h), ic], [TestReff.f(ref{1}), str2double(ref{2})]);
            tc.verifyEqual([h, ic], [-1.5, -3]);
            tc.verifyEqual(TestReff.clean_lines(txt), TestFfSubs.stdout('findh_nan'));
            tc.verifyEqual(TestFfSubs.stdout('findh_nan'), {' ERROR: Region not found in find_h'});
        end
        % ------------------------------------------------------------------------------------------- dist_3df
        function dist_3df_geographic_and_cartesian_grids_and_debug_lines(tc)
            geo = TestFfSubs.rows('d3df', 'D3DG'); cart = TestFfSubs.rows('d3df', 'D3DC');
            tc.assertEqual([numel(geo) numel(cart)], [4 * 4 * 4 * 2 * 2 * 25, 2 * 4 * 4 * 2 * 2 * 36]);
            txt = evalc('[bad_geo, bad_cart, seen] = TestFfSubs.run_grids(geo, cart);');
            tc.verifyEmpty(bad_geo);
            tc.verifyEmpty(bad_cart);
            tc.verifyEqual(sort(unique(seen.jb)), 1:9);
            tc.verifyEqual(sort(unique(seen.cd)), 1:9);
            tc.verifyEqual(sort(unique(seen.c)), 1:9);
            tc.verifyGreaterThan(seen.ry0_pos, 0);
            tc.verifyGreaterThan(seen.ry0_zero, 0);
            % the DEBUG lines written at every call: icase_jb, rx_jb, s2_jb, s1_jb, ry0_nga, rx_nga
            got = TestReff.clean_lines(txt);
            want = TestFfSubs.stdout('d3df');
            tc.verifyEqual(numel(got), numel(want));
            tc.verifyEqual(numel(got), 2 * (numel(geo) + numel(cart)));
            tc.verifyTrue(isequal(got, want));
        end
        % ------------------------------------------------------------------------------------------- q_f
        function q_f_matches_ff_build(tc)
            cfg = [1 1000 0 1.4242 1.4242 1 893 0.32 3.7; 1 600 0.4 2 6 3 200 0.8 3.5; ...
                1 1000 0 3 3 3 500 0.5 3.7; 0.5 200 0.2 1 2 10 800 0.9 3.7];
            fs = [0 0.1 0.5 1 1.4242 2 3 5.5 6 10 100];
            rows = TestFfSubs.rows('main', 'QF');
            tc.assertEqual(numel(rows), 44);
            n = 0;
            for k = 1:4
                c = num2cell(cfg(k, :));
                s = smsim.ff_q_f_setup(c{:});
                for f = fs
                    n = n + 1;
                    tc.assertEqual(str2double(rows{n}{1}), k);
                    tc.verifyEqual(single(smsim.q_f(s, f)), TestReff.f(rows{n}{3}), sprintf('q_f cfg %d f %g', k, f));
                end
            end
        end
        % ------------------------------------------------------------------------------------------- routines with the main-library code
        function locate_d_matches_ff_build(tc)
            xa = [1 2 4 8 16 32]; xd = fliplr(xa);
            dg = [0.5 1.0 1.5 2.0 3.0 4.0 5.0 8.0 10.0 16.0 20.0 31.9 32.0 40.0 0.1];
            lda = TestFfSubs.rows('main', 'LDA'); ldd = TestFfSubs.rows('main', 'LDD');
            tc.assertEqual([numel(lda) numel(ldd)], [15 15]);
            for i = 1:15
                tc.verifyEqual(smsim.locate_d(xa, dg(i)), str2double(lda{i}{2}));
                tc.verifyEqual(smsim.locate_d(xd, dg(i)), str2double(ldd{i}{2}));
            end
        end
        function km2deg_f_matches_ff_build(tc)
            vns = [-50 0 12.5 300]; ves = [-80 0 7.5 250];
            lats = [0 0.5 14.7 34 69.99 70 45]; lons = [-118 0 150.25];
            rows = TestFfSubs.rows('main', 'K2D');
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
        function deg2km_f_matches_ff_build(tc)
            lats = [-60.5 -1 0 0.3 34 45.5 70 69.5]; offs = [-2 0 0.7 5];
            rows = TestFfSubs.rows('main', 'D2K');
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
        function yintrf_matches_ff_build(tc)
            xa = [1 2 4 8]; ya = [10 20 15 5];
            xg = [0.5 1.0 1.5 2.0 3.0 4.0 6.0 8.0 9.0 3.3 7.77];
            rows = TestFfSubs.rows('main', 'YINT');
            tc.assertEqual(numel(rows), 11);
            for i = 1:11
                tc.verifyEqual(single(smsim.yintrf(xg(i), xa, ya)), TestReff.f(rows{i}{2}), sprintf('x %g', xg(i)));
                tc.verifyEqual(single(smsim.yintrf(xg(i), fliplr(xa), fliplr(ya))), TestReff.f(rows{i}{3}), sprintf('x %g (descending)', xg(i)));
            end
        end
        function gsprd_functions_and_zbrent_on_gsprd_q_avg_f_match_ff_build(tc)
            [rl, aa, bb, mm] = TestReff.gsprd_configs();
            rg = [0.1 0.5 1.0 1.5 4.0 10.0 50.0 69.9 70.0 100.0 139.99 140.0 300.0 1000.0];
            mags = [5.0 6.5 7.5];
            rows = TestFfSubs.rows('main', 'GSPRD');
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
                        got = single([smsim.gsprd_f(g1, r), smsim.gsprd_q_f(g2, r), smsim.gsprd_q_avg_f(g3, r)]);
                        tc.verifyEqual(got, TestReff.fs(rows{n}(4:6)), sprintf('cfg %d mag %g r %g', ic, mag, r));
                    end
                end
            end
            rowsr = TestFfSubs.rows('main', 'GSPRDR');
            g = smsim.gsprd_f_setup(2.0, 2, [2.0 40.0], [-1.2 0.1], [0 0], [6 6], 6.0);
            for i = 1:numel(rg)
                tc.verifyEqual(single(smsim.gsprd_f(g, rg(i))), TestReff.f(rowsr{i}{2}));
            end
            avgs = [1e-3 1e-2 3e-2 0.1 0.5];
            rowsz = TestFfSubs.rows('main', 'ZBG');
            tc.assertEqual(numel(rowsz), 5);
            for k = 1:5
                g = smsim.gsprd_q_avg_f_setup(1.0, 3, [1 70 140], [-1.3 0.2 -0.5], [0 0 0], [6.5 6.5 6.5], 7.0, 893.0, 3.7, 10.0, avgs(k));
                root = smsim.ff_zbrent(@(x) smsim.gsprd_q_avg_f(g, x), 1, 2000, 0.001);
                tc.verifyEqual(single(root), TestReff.f(rowsz{k}{3}), sprintf('avg %g', avgs(k)));
            end
        end
    end
    methods (Static)
        function [bad_geo, bad_cart, seen] = run_grids(geo, cart)
            rlat = [34 0 -20 60]; rlon = [-118 0 150 10];
            strikes = [0 45 120 300]; dips = [90 60 30 0]; hs = [0 5]; w1s = [0 2.5];
            offs = single([-0.3 0 0.1 0.2 0.5]);
            kn = single([-15 -3 0 4 12 35]);
            kref = [0 0; 10 -20];
            seen = struct('jb', [], 'cd', [], 'c', [], 'ry0_pos', 0, 'ry0_zero', 0);
            bad_geo = {}; bad_cart = {};
            n = 0;
            for ir = 1:4
                for st = strikes
                    for dp = dips
                        for h = hs
                            for w1 = w1s
                                for oa = offs
                                    for ob = offs
                                        n = n + 1;
                                        alat = single(rlat(ir)) + oa; alon = single(rlon(ir)) + ob;
                                        r = smsim.ff_dist_3df(false, alat, alon, rlat(ir), rlon(ir), h, st, dp, w1, 9, 0, 29.4, 3);
                                        [ok, seen] = TestFfSubs.check_row(r, geo{n}, seen, true);
                                        if ~ok, bad_geo{end+1} = n; end %#ok<AGROW>
                                    end
                                end
                            end
                        end
                    end
                end
            end
            n = 0;
            for ir = 1:2
                for st = strikes
                    for dp = dips
                        for h = hs
                            for w1 = w1s
                                for a = kn
                                    for b = kn
                                        n = n + 1;
                                        r = smsim.ff_dist_3df(true, single(kref(ir, 1)) + a, single(kref(ir, 2)) + b, kref(ir, 1), kref(ir, 2), ...
                                            h, st, dp, w1, 9, 0, 29.4, 3);
                                        [ok, seen] = TestFfSubs.check_row(r, cart{n}, seen, false);
                                        if ~ok, bad_cart{end+1} = n; end %#ok<AGROW>
                                    end
                                end
                            end
                        end
                    end
                end
            end
        end
        function [ok, seen] = check_row(r, ref, seen, count_ry0)
            vals = single([r.d_jb r.az_jb r.d_cd2f r.az_cd2f r.d_c r.az_c r.d_sta_n r.d_sta_e r.rx_nga r.ry0_nga]);
            want = TestReff.fs(ref(2:11));
            ok = isequal(vals, want) && isequal([r.icase_cd2f r.icase_c r.icase_jb], cellfun(@str2double, ref(12:14)));
            seen.jb(end+1) = r.icase_jb; seen.cd(end+1) = r.icase_cd2f; seen.c(end+1) = r.icase_c;
            if count_ry0
                if r.ry0_nga > 0, seen.ry0_pos = seen.ry0_pos + 1; else, seen.ry0_zero = seen.ry0_zero + 1; end
            end
        end
    end
end
