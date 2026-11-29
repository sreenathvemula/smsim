classdef TestExsimGeometry < matlab.unittest.TestCase
    %TESTEXSIMGEOMETRY  exsim geometry, path, site, spectrum and pulse routines against exsim_dmb.for. Port of
    %   test_exsim_geometry.py.
    %   Reference: reference/data/exsim/geom_<name>.txt, written by reference/harness/exsim/test_exsim_geom.for. Random
    %   routines: the drawn values, the generator state (iseed) and the next three ran1 draws, for several seeds and
    %   subfault grids. Every comparison is exact (0 ulp), except that the MavroPapa input series is built here with the
    %   C-runtime single functions as the driver builds it, so the output is exact too.
    methods (Static)
        function r = rows(name, tag)
            %ROWS  The lines 'tag t1 t2 ...' of geom_<name>.txt as a cell of token cells (without the tag).
            ln = TestExsimRef.words([TestExsimRef.ref() '/geom_' name '.txt']);
            r = {};
            for k = 1:numel(ln)
                t = regexp(strtrim(ln{k}), '\s+', 'split');
                if strcmp(t{1}, tag), r{end+1} = t(2:end); end %#ok<AGROW>
            end
        end
        function v = f(tok)
            v = TestExsimRef.tok(tok);
        end
        function a = fvec(tokens)
            a = TestExsimRef.arr(tokens);
        end
    end
    methods (Test)
        function find_subfault_depth(tc)
            r = TestExsimGeometry.rows('depth', 'DEPTH');
            tc.assertEqual(numel(r), 4 * 5 * 3 * 12);
            worst = 0;
            for k = 1:numel(r)
                x = r{k};
                got = exsim.find_subfault_depth(str2double(x{1}), TestExsimGeometry.f(x{2}), TestExsimGeometry.f(x{3}), TestExsimGeometry.f(x{4}));
                worst = max(worst, TestRef.ulps(got, TestExsimGeometry.f(x{5})));
            end
            tc.verifyEqual(worst, 0);   % measured largest difference: 0 ulp
            js = (1:12)';
            arr = exsim.find_subfault_depth(js, 1.6, 50.0, 2.0);
            tc.verifyClass(arr, 'single');
            tc.verifyEqual(size(arr), [12 1]);
            for k = 1:12, tc.verifyEqual(arr(k), exsim.find_subfault_depth(k, 1.6, 50.0, 2.0)); end
        end

        function find_subfault_moment(tc)
            r = TestExsimGeometry.rows('moment', 'MOM');
            wl = TestExsimGeometry.rows('moment', 'W');
            tc.assertEqual(numel(r), 15);
            k = 0;
            for q = 1:numel(r)
                nl = str2double(r{q}{1}); nw = str2double(r{q}{2}); tot = TestExsimGeometry.f(r{q}{4});
                sw = zeros(nl, nw, 'single');
                for i = 1:nl
                    for j = 1:nw
                        sw(i, j) = single(0.2 + 0.1 * mod(7 * (i + nl * (j - 1)), 11));
                    end
                end
                got = exsim.find_subfault_moment(sw, tot);
                ref = zeros(nl, nw, 'single');
                for i = 1:nl, ref(i, :) = TestExsimGeometry.fvec(wl{k + i}(2:end))'; end
                tc.verifyEqual(got, ref, sprintf('case %d', q));
                k = k + nl;
            end
            tc.verifyEqual(k, numel(wl));
        end

        function locate_hypocentre_randomly_values_and_state(tc)
            draws = TestExsimGeometry.rows('hypo', 'HYPO');
            states = TestExsimGeometry.rows('hypo', 'HSTATE');
            tc.assertEqual(numel(draws), 6 * 6 * 40);
            tc.assertEqual(numel(states), 36);
            n = 0;
            for q = 1:numel(states)
                st = states{q};
                seed = str2double(st{1}); nl = str2double(st{2}); nw = str2double(st{3}); idum = str2double(st{4});
                rng = smsim.Rng(-seed);
                for k = 1:40
                    row = draws{n + 1};
                    tc.assertEqual(cellfun(@str2double, row(1:4)), [seed nl nw k]);
                    [i0, j0] = exsim.locate_hypocentre_randomly(rng, nl, nw);
                    tc.assertEqual([i0 j0], [str2double(row{5}) str2double(row{6})], sprintf('seed %d nl %d nw %d draw %d', seed, nl, nw, k));
                    n = n + 1;
                end
                nxt = [rng.ran1(), rng.ran1(), rng.ran1()];
                tc.verifyEqual(nxt, [TestExsimGeometry.f(st{5}) TestExsimGeometry.f(st{6}) TestExsimGeometry.f(st{7})]);
                tc.verifyEqual(rng.idum, idum);   % the driver writes iseed after the three draws
            end
            % the clamps keep i0 in 1..nl: a grid with nl = 1 always gives (1, 1)
            r = smsim.Rng(-5);
            for k = 1:20
                [i0, j0] = exsim.locate_hypocentre_randomly(r, 1, 1);
                tc.verifyEqual([i0 j0], [1 1]);
            end
        end

        function create_random_weight_values_and_state(tc)
            head = TestExsimGeometry.rows('weight', 'WGT');
            wl = TestExsimGeometry.rows('weight', 'W');
            states = TestExsimGeometry.rows('weight', 'WSTATE');
            tc.assertEqual(numel(head), 20);
            tc.assertEqual(numel(states), 20);
            k = 0;
            for q = 1:numel(head)
                seed = str2double(head{q}{1}); nl = str2double(head{q}{2}); nw = str2double(head{q}{3});
                rng = smsim.Rng(-seed);
                got = exsim.create_random_weight(rng, nl, nw);
                ref = zeros(nl, nw, 'single');
                for i = 1:nl, ref(i, :) = TestExsimGeometry.fvec(wl{k + i}(2:end))'; end
                tc.verifyEqual(got, ref);
                k = k + nl;
                st = states{q};
                tc.verifyEqual([rng.ran1(), rng.ran1(), rng.ran1()], [TestExsimGeometry.f(st{5}) TestExsimGeometry.f(st{6}) TestExsimGeometry.f(st{7})]);
                tc.verifyEqual(rng.idum, str2double(st{4}));
            end
        end

        function create_random_weight_zero_draw_becomes_0_001(tc)
            % A ran1 value of 0 cannot occur (the generator is in (0, 1)), so Fortran cannot reach this branch.
            z = ZeroDraw_();
            tc.verifyEqual(exsim.create_random_weight(z, 2, 2), repmat(single(0.001), 2, 2));
        end

        function ggnqf_values_and_state(tc)
            gg = TestExsimGeometry.rows('ggnqf', 'GG');
            st = TestExsimGeometry.rows('ggnqf', 'GSTATE');
            tc.assertEqual(numel(gg), 100);
            tc.assertEqual(numel(st), 4);
            n = 0;
            for q = 1:numel(st)
                s = st{q};
                rng = smsim.Rng(-str2double(s{1}));
                for k = 1:25
                    tc.verifyEqual(exsim.ggnqf(rng), TestExsimGeometry.f(gg{n + 1}{3}), sprintf('seed %s draw %d', s{1}, k));
                    n = n + 1;
                end
                tc.verifyEqual([rng.ran1(), rng.ran1()], [TestExsimGeometry.f(s{3}) TestExsimGeometry.f(s{4})]);
                tc.verifyEqual(rng.idum, str2double(s{2}));
            end
        end

        function number_of_pulsing_subs_and_effective_count(tc)
            r = TestExsimGeometry.rows('pulse', 'PULSE');
            tc.assertEqual(numel(r), 7848);
            seen = [];
            bad = 0;
            for k = 1:numel(r)
                v = cellfun(@str2double, r{k});
                got = exsim.number_of_pulsing_subs(v(3), v(4), v(6), v(7), v(1), v(2), v(5));
                if got ~= v(8), bad = bad + 1; end
                seen(end+1) = v(8); %#ok<AGROW>
            end
            tc.verifyEqual(bad, 0);
            tc.verifyTrue(any(seen == 0) && numel(unique(seen)) > 8);
            ne = TestExsimGeometry.rows('neff', 'NEFF');
            tc.assertEqual(numel(ne), 42);
            for k = 1:numel(ne)
                tc.verifyEqual(exsim.no_of_effective_subfaults(str2double(ne{k}{1}), TestExsimGeometry.f(ne{k}{2})), str2double(ne{k}{3}));
            end
        end

        function dur_path_cmp(tc)
            r = TestExsimGeometry.rows('dur', 'DUR');
            tc.assertEqual(numel(r), 240);
            rps = {[0 10 70 130], [0 50], [0 10 30 50 70 130], 0};
            pds = {[0 0 9.6 7.8], [0 0], [0 1 3 5.5 9.6 7.8], 2};
            dsl = [0.04 0.05 0.04 0.1];
            for q = 1:numel(r)
                k = str2double(r{q}{1}); nh = str2double(r{q}{2});
                got = exsim.dur_path_cmp(TestExsimGeometry.f(r{q}{3}), single(rps{k}), single(pds{k}), dsl(k), nh);
                tc.verifyEqual(got, TestExsimGeometry.f(r{q}{4}), sprintf('config %d distance %s', k, r{q}{3}));
            end
            d = TestExsimGeometry.fvec(cellfun(@(x) x{3}, r(1:60), 'UniformOutput', false));
            w = TestExsimGeometry.fvec(cellfun(@(x) x{4}, r(1:60), 'UniformOutput', false));
            tc.verifyEqual(exsim.dur_path_cmp(d, rps{1}, pds{1}, 0.04), w);
        end

        function q_func(tc)
            par = {};
            qp = TestExsimGeometry.rows('qfunc', 'QPAR');
            for k = 1:numel(qp), par{str2double(qp{k}{1})} = TestExsimGeometry.fvec(qp{k}(2:end)); end %#ok<AGROW>
            r = TestExsimGeometry.rows('qfunc', 'Q');
            tc.assertEqual(numel(r), 4 * 61);
            worst = 0;
            for k = 1:numel(r)
                P = par{str2double(r{k}{1})};
                ff = TestExsimGeometry.f(r{k}{2});
                got = exsim.q_func(ff, P(2), P(1), P(3), P(9), P(4), P(10), P(5), P(7), P(6), P(8));
                worst = max(worst, TestRef.ulps(got, TestExsimGeometry.f(r{k}{3})));
                if ff == 0, tc.verifyEqual(got, single(9999)); end
            end
            tc.verifyEqual(worst, 0);   % measured largest difference: 0 ulp
            P = par{2};
            sel = r(cellfun(@(x) strcmp(x{1}, '2'), r));
            fs = TestExsimGeometry.fvec(cellfun(@(x) x{2}, sel, 'UniformOutput', false));
            want = TestExsimGeometry.fvec(cellfun(@(x) x{3}, sel, 'UniformOutput', false));
            arr = exsim.q_func(fs, P(2), P(1), P(3), P(9), P(4), P(10), P(5), P(7), P(6), P(8));
            tc.verifyClass(arr, 'single');
            tc.verifyEqual(arr, want);
        end

        function amplf(tc)
            af = {[0.5 1 2 5 10], 1, [0.5 2 20]};
            am = {[1 1.13 1.22 1.36 1.41], 1, [1 1.5 0.8]};
            r = TestExsimGeometry.rows('amplf', 'AMP');
            tc.assertEqual(numel(r), 3 * 81);
            for q = 1:numel(r)
                k = str2double(r{q}{1});
                got = exsim.amplf(TestExsimGeometry.f(r{q}{2}), single(af{k}), single(am{k}), numel(af{k}));
                tc.verifyEqual(got, TestExsimGeometry.f(r{q}{3}), sprintf('table %d f %s', k, r{q}{2}));
            end
            rn = TestExsimGeometry.rows('amplf', 'AMPNODE');
            for q = 1:numel(rn)
                k = str2double(rn{q}{1});
                got = exsim.amplf(TestExsimGeometry.f(rn{q}{2}), single(af{k}), single(am{k}));
                tc.verifyEqual(got, TestExsimGeometry.f(rn{q}{3}), sprintf('table %d f %s', k, rn{q}{2}));
            end
            % array input equals the scalar results
            sel = r(cellfun(@(x) strcmp(x{1}, '3'), r));
            fs = TestExsimGeometry.fvec(cellfun(@(x) x{2}, sel, 'UniformOutput', false));
            want = TestExsimGeometry.fvec(cellfun(@(x) x{3}, sel, 'UniformOutput', false));
            tc.verifyEqual(exsim.amplf(fs, single(af{3}), single(am{3})), want);
        end

        function amplf_table_not_ascending(tc)
            % Fortran visits the table in order. A descending table gives the value of its first interval that holds f.
            af = single([1 5 3 10]); am = single([1 2 4 8]);
            tc.verifyEqual(exsim.amplf(single(2), af, am), single(1.25));   % first interval (1, 5)
            tc.verifyEqual(exsim.amplf(single(0.5), af, am), single(1));
            tc.verifyEqual(exsim.amplf(single(10), af, am), single(8));
        end

        function sample(tc)
            r = TestExsimGeometry.rows('sample', 'SAMPLE');
            fa = TestExsimGeometry.rows('sample', 'FA');
            tc.assertEqual(numel(r), 3);
            tc.assertEqual(numel(fa), 300);
            for ic = 1:3
                npts = str2double(r{ic}{1}); df = TestExsimGeometry.f(r{ic}{2}); nfreq = str2double(r{ic}{3});
                i = (1:npts)';
                % x is built with the C-runtime sinf, as the Fortran driver builds it
                x = single(1) + smsim.sinf(single(0.3) * single(i)) + single(0.01) * single(mod(i, 7));
                if ic == 3, x(101:139) = 0; end
                chunk = fa((ic - 1) * 100 + 1:ic * 100);
                freq = TestExsimGeometry.fvec(cellfun(@(c) c{2}, chunk, 'UniformOutput', false));
                ref = TestExsimGeometry.fvec(cellfun(@(c) c{3}, chunk, 'UniformOutput', false));
                got = exsim.sample(x, npts, df, nfreq, freq);
                tc.verifyEqual(got, ref, sprintf('case %d', ic));
                tc.verifyTrue(nnz(got == single(-9.999)) == nnz(ref == single(-9.999)) && nnz(ref == single(-9.999)) >= 1);
            end
        end

        function sample_exact_on_given_spectrum(tc)
            % sample on a spectrum of small integers: no rounding, so the result is the exact root of the mean square.
            x = single((1:40)');
            df = single(0.5);
            freq = single([0.0 0.5 1.4 1.5 3.0 10.0]);
            got = exsim.sample(x, 40, df, 6, freq);
            tc.verifyEqual(got(1:3), repmat(single(-9.999), 3, 1));   % itarg = 1, 2, 3 are below 4
            tg = [3 4; 4 7; 5 21];
            for q = 1:3
                k = tg(q, 1); itarg = tg(q, 2);
                idx = itarg - 2:itarg + 2;
                want = single(sqrt(0.2 * sum(double(x(idx)) .^ 2)));
                tc.verifyLessThanOrEqual(abs(double(got(k + 1)) - double(want)), 3e-6 * double(want));
            end
            tc.verifyError(@() exsim.sample(x, 40, df, 1, single(20)), 'MATLAB:badsubscript');   % bin 41 + 2 is beyond the array
        end

        function site_coords_and_distance_azimuth(tc)
            s = TestExsimGeometry.rows('coords', 'SITE');
            d = TestExsimGeometry.rows('coords', 'DAZ');
            tc.assertEqual(numel(s), 4 * 3 * 8);
            tc.assertEqual(numel(d), 4 * 3 * 8);
            for k = 1:numel(s)
                sr = s{k}; dr = d{k};
                isf = str2double(sr{2});
                v = TestExsimGeometry.fvec(sr(3:8));
                [lat, lon] = exsim.site_coords_in_degrees(v(1), v(2), v(3), v(4), isf);
                tc.verifyEqual([lat lon], v(5:6)', sprintf('site row %d', k));
                [epi, azi] = exsim.find_distance_and_azimuth(v(1), v(2), v(3), v(4), isf);
                w = TestExsimGeometry.fvec(dr(7:8));
                tc.verifyEqual([epi azi], w', sprintf('distance row %d', k));
            end
        end

        function subfault_distance_scalar_and_grid(tc)
            r = TestExsimGeometry.rows('subdist', 'SD');
            tc.assertEqual(numel(r), 4 * 2 * 3 * 4 * 3 * 4 * 3);
            worst = 0;
            for k = 1:numel(r)
                row = r{k};
                i = str2double(row{1}); j = str2double(row{2});
                v = TestExsimGeometry.fvec(row(3:10));
                got = exsim.find_subfault_distance(v(1), v(2), v(3), v(4), v(5), v(6), v(7), i, j);
                worst = max(worst, TestRef.ulps(got, v(8)));
            end
            tc.verifyEqual(worst, 0);
            % the grid function equals the scalar one element by element
            grid = exsim.subfault_distances(18.0, 2.0, 30.0, 45.0, 50.0, 1.51, 1.6, 23, 9);
            tc.verifyEqual(size(grid), [23 9]);
            tc.verifyClass(grid, 'single');
            for i = [1 5 23]
                for j = [1 4 9]
                    tc.verifyEqual(grid(i, j), exsim.find_subfault_distance(18.0, 2.0, 30.0, 45.0, 50.0, 1.51, 1.6, i, j));
                end
            end
        end

        function padding_and_make_it_complex(tc)
            pr = TestExsimGeometry.rows('padding', 'PAD');
            sr = TestExsimGeometry.rows('padding', 'PADSUM');
            tc.assertEqual(numel(pr), 8);
            tc.assertEqual(numel(sr), 8);
            for q = 1:numel(pr)
                n_in = str2double(pr{q}{1}); n_out = str2double(pr{q}{2});
                xin = TestExsimGeometry.f(pr{q}{3}); xout = TestExsimGeometry.f(pr{q}{4});
                x = single(1.0 + 0.001 * mod((1:70000)', 13));
                [out, n] = exsim.padding(x(1:n_in), n_in);
                tc.verifyEqual(n, n_out);
                tc.verifyGreaterThanOrEqual(numel(out), n_out);
                tc.verifyTrue(out(n_in) == xin || n_in == n_out);
                if n_in == n_out, tc.verifyEqual(out(n_out), xout); else, tc.verifyEqual(out(n_out), single(0)); end
                tc.verifyEqual(sum(double(out(n_in + 1:n_out))), 0);
            end
            cx = TestExsimGeometry.rows('padding', 'CX');
            x = single(0.25 * (1:20)' - 2.0);
            c = exsim.makeitcomplex(x, 20);
            tc.verifyClass(c, 'single');
            tc.verifyFalse(isreal(c));
            ref = TestExsimGeometry.fvec(cx{1}(1:2:39));
            tc.verifyEqual(real(c), ref);
            tc.verifyEqual(imag(c), zeros(20, 1, 'single'));
            % no size limit (Fortran stops above 70000 values)
            [out, n] = exsim.padding(ones(70001, 1, 'single'), 70001);
            tc.verifyEqual(n, 131072);
            tc.verifyTrue(numel(out) == 131072 && sum(double(out(1:70001))) == 70001 && ~any(out(70002:end)));
            [~, n] = exsim.padding(ones(3, 1, 'single'), 3);
            tc.verifyEqual(n, 4);
        end

        function mavropapa_beyond_the_fortran_array_size(tc)
            % 131072 samples (Fortran dimension 70000): with a zero pulse peak the amplitude |A| - 0 and the phase of the
            % spectrum are kept, so the result is the input series (up to the single round trip of the FFT).
            n = 2 ^ 17;
            s = RandStream('mt19937ar', 'Seed', 3);
            tw = single(randn(s, n, 1));
            [got, nout] = exsim.mavropapa(tw, n, 1.0, 90.0, 4.0, 7.0, 0.0, 0.01);
            tc.verifyEqual(nout, n);
            tc.verifyEqual(numel(got), n);
            tc.verifyLessThanOrEqual(max(abs(got - tw)), 1e-4 * max(abs(tw)));
            % a length that is not a power of 2 is padded with zeros to the next power of 2
            [got2, n2] = exsim.mavropapa(tw(1:100000), 100000, 1.0, 90.0, 4.0, 7.0, 0.0, 0.01);
            tc.verifyEqual(n2, 131072);
            tc.verifyLessThanOrEqual(max(abs(got2(1:100000) - tw(1:100000))), 1e-4 * max(abs(tw)));
        end

        function mavropapa(tc)
            mp = TestExsimGeometry.rows('mavro', 'MP');
            out = TestExsimGeometry.rows('mavro', 'OUT');
            tc.assertEqual(numel(mp), 5);
            tc.assertEqual(numel(out), 5);
            F = @single;
            for q = 1:numel(mp)
                m = mp{q};
                np_in = str2double(m{2}); n_out = str2double(m{3});
                v = TestExsimGeometry.fvec(m(4:9));
                dtv = v(6);
                i = (1:np_in)';
                t = F(i - 1) * dtv;
                tw = F(50.0) * smsim.sinf(F(2.0) * F(3.14159) * F(1.7) * t) .* smsim.expf(F(-0.15) * t) ...
                    + F(20.0) * smsim.cosf(F(2.0) * F(3.14159) * F(0.45) * t + F(1.0)) ...
                    + F(5.0) * smsim.sinf(F(0.9) * F(mod(i .* i, 97)));
                tw = F(tw);
                [got, n] = exsim.mavropapa(tw, np_in, v(1), v(2), v(3), v(4), v(5), dtv);
                o = out{q};
                tc.verifyEqual(n, n_out);
                tc.verifyEqual(n, str2double(o{2}));
                tc.verifyEqual(numel(got), n);
                ref = TestExsimGeometry.fvec(o(3:end));
                tc.verifyEqual(got, ref, sprintf('case %d', q));
            end
            % the input is not changed
            tw = single((0:1023)');
            keep = tw;
            exsim.mavropapa(tw, 1024, 1.0, 90.0, 4.0, 7.0, 10.0, 0.01);
            tc.verifyEqual(tw, keep);
        end
    end
end

function z = ZeroDraw_()
z = TestExsimZeroDraw();
end
