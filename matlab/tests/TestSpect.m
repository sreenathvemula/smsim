classdef TestSpect < matlab.unittest.TestCase
    %TESTSPECT  Spectrum routines against the original Fortran (reference/harness/test_spect.for), as test_spect.py and
    %   test_f32_exact.py. Each case is one params file (the ENA, OFR, Stafford and WNA files of the reference set, plus
    %   ena.params variants that switch on every option branch). The Fortran driver evaluates, for M in 3.5, 5, 6, 7.5
    %   and Rjb in 1, 10, 20, 50, 150, 400 km on 100 log-spaced frequencies from 0.01 to 100 Hz: rmod_calc, spect_scale,
    %   dursource, durpath, const_am0_gsprd, spect_amp and each factor spect_amp multiplies.
    %   Tolerances: the double functions (spect_shape, crustal_amp_factor, dimin, q, ...) use relative 1e-5 as in the
    %   Python tests. The single-precision chain (rmod_calc, spect_scale, const_am0_gsprd, smsim.Spect32, spect_amp) is
    %   compared bit for bit (0 ulp) with the C runtime functions of smsim.powf and the others. If smsim.crt_available is
    %   false (no .NET Core) the allowed difference is 1 ulp.
    properties (Constant)
        RTOL = 1e-5
    end
    properties (TestParameter)
        label = TestSpect.labels()
    end
    methods (Static)
        function c = labels()
            txt = fileread([TestRef.harness() '/test_spect.cases']);
            ln = regexp(txt, '\r?\n', 'split');
            c = {};
            for i = 1:numel(ln)
                if ~isempty(strtrim(ln{i}))
                    t = strsplit(strtrim(ln{i}));
                    c{end+1} = t{1}; %#ok<AGROW>
                end
            end
        end
        function [p, d] = load_case(label)
            persistent cache
            if isempty(cache), cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); end
            if isKey(cache, label)
                e = cache(label);
                p = e{1}; d = e{2};
                return
            end
            txt = fileread([TestRef.harness() '/test_spect.cases']);
            ln = regexp(txt, '\r?\n', 'split');
            path = '';
            for i = 1:numel(ln)
                t = strsplit(strtrim(ln{i}));
                if strcmp(t{1}, label)
                    kv = strsplit(t{2}, ':');
                    if strcmp(kv{1}, 'smsim'), path = [TestRef.smsim() '/' kv{2}]; else, path = [TestRef.ref() '/' kv{2}]; end
                end
            end
            p = smsim.read_params(path, true);
            d = TestRef.read_name_values([TestRef.ref() '/spect_' label '.txt']);
            cache(label) = {p, d};
        end
        function out = grid(d)
            dims = TestRef.num(d, 'dims');
            out = struct('nm', dims(1), 'nr', dims(2), 'nf', dims(3), 'mags', TestRef.num(d, 'mags'), 'freqs', TestRef.num(d, 'freqs'));
        end
        function n = maxulp()
            n = double(~smsim.crt_available());
        end
        function run = fortran_run(p, m, s, iaorins, idva, fosc, damp)
            % RunState with the Fortran values of rmod, rrup, am0, stress, fa, fb, am0b_m0 and freq_indep_factor.
            if nargin < 4, iaorins = 1; end
            if nargin < 5, idva = 2; end
            if nargin < 6, fosc = 0; end
            if nargin < 7, damp = 0; end
            run = smsim.setup_run(p, m, s(2));
            run.scale.am0 = s(5); run.scale.fa = s(7); run.scale.fb = s(8); run.scale.am0b_m0 = s(9); run.scale.stress = s(6);
            run.gs = struct('const', s(12), 'freq_indep_factor', s(13), 'gsprd', s(14), 'slope', s(15));
            run.rmod = s(3); run.rrup = s(2);
            run.iaorins = iaorins; run.idva = idva; run.fosc = fosc; run.damp = damp;
        end
    end
    methods (Test)
        function rmod_calc(tc, label)
            [p, d] = TestSpect.load_case(label);
            g = TestSpect.grid(d);
            for im = 1:g.nm
                for ir = 1:g.nr
                    s = TestRef.num(d, sprintf('scal_%d_%d', im, ir));
                    m = g.mags(im);
                    [rmod, f_ff] = smsim.rmod_calc(s(2), m, p);   % r = rrup in the driver
                    TestRef.assertUlp(tc, f_ff, s(4), TestSpect.maxulp(), sprintf('%s f_ff M%g ir%d', label, m, ir));
                    TestRef.assertUlp(tc, rmod, s(3), TestSpect.maxulp(), sprintf('%s rmod M%g ir%d', label, m, ir));
                    TestRef.assertClose(tc, f_ff, s(4), tc.RTOL, 0, [label ' f_ff']);
                    TestRef.assertClose(tc, rmod, s(3), tc.RTOL, 0, [label ' rmod']);
                end
            end
        end
        function spect_scale(tc, label)
            [p, d] = TestSpect.load_case(label);
            g = TestSpect.grid(d);
            for im = 1:g.nm
                m = g.mags(im);
                s = TestRef.num(d, sprintf('scal_%d_%d', im, 1));
                sc = smsim.spect_scale(p, m);
                got = [sc.am0 sc.stress sc.fa sc.fb sc.am0b_m0];
                want = s([5 6 7 8 9]);
                TestRef.assertUlp(tc, got, want, TestSpect.maxulp(), sprintf('%s spect_scale M%g', label, m));
                TestRef.assertClose(tc, got(1:4), want(1:4), tc.RTOL, 0, [label ' spect_scale']);
                tc.verifyLessThanOrEqual(abs(sc.am0b_m0 - s(9)), 1e-12 + tc.RTOL * abs(s(9)));
            end
        end
        function durations(tc, label)
            [p, d] = TestSpect.load_case(label);
            g = TestSpect.grid(d);
            for im = 1:g.nm
                for ir = 1:g.nr
                    m = g.mags(im);
                    s = TestRef.num(d, sprintf('scal_%d_%d', im, ir));
                    sc = smsim.spect_scale(p, m);
                    TestRef.assertUlp(tc, smsim.dursource(p, sc), s(10), TestSpect.maxulp(), sprintf('%s dursource M%g', label, m));
                    TestRef.assertUlp(tc, smsim.durpath(s(3), p), s(11), TestSpect.maxulp(), sprintf('%s durpath rmod %g', label, s(3)));
                    TestRef.assertClose(tc, smsim.dursource(p, sc), s(10), tc.RTOL, 0, [label ' dursource']);
                    TestRef.assertClose(tc, smsim.durpath(s(3), p), s(11), tc.RTOL, 0, [label ' durpath']);
                end
            end
        end
        function const_am0_gsprd(tc, label)
            [p, d] = TestSpect.load_case(label);
            g = TestSpect.grid(d);
            for im = 1:g.nm
                for ir = 1:g.nr
                    m = g.mags(im);
                    s = TestRef.num(d, sprintf('scal_%d_%d', im, ir));
                    gs = smsim.const_am0_gsprd(p, s(5), m, s(3), s(2));   % Fortran am0, rmod, rrup
                    got = [gs.const gs.freq_indep_factor gs.gsprd gs.slope];
                    TestRef.assertUlp(tc, got, s(12:15), TestSpect.maxulp(), sprintf('%s const_am0_gsprd M%g ir%d', label, m, ir));
                    TestRef.assertClose(tc, got(1:3), s(12:14), tc.RTOL, 0, [label ' const_am0_gsprd']);
                    tc.verifyLessThanOrEqual(abs(gs.slope - s(15)), 1e-12 + tc.RTOL * abs(s(15)));
                end
            end
        end
        function spect_shape(tc, label)
            tc.factor_test(label, 'shape', @(p, f, m, s, sc) smsim.spect_shape(f, sc));
        end
        function crustal_amp_factor(tc, label)
            tc.factor_test(label, 'crust', @(p, f, m, s, sc) smsim.crustal_amp_factor(f, p.famp, p.amp, 2));
        end
        function buttrlcf_and_high_cut(tc, label)
            tc.factor_test(label, 'butt', @(p, f, m, s, sc) smsim.buttrlcf(f, p.fcut, p.norder));
            tc.factor_test(label, 'hcut', @(p, f, m, s, sc) smsim.high_cut_filter(f, p));
        end
        function q_kappa_dimin(tc, label)
            tc.factor_test(label, 'q', @(p, f, m, s, sc) smsim.q(f, p, m));
            tc.factor_test(label, 'dimin', @(p, f, m, s, sc) smsim.dimin(f, p, m, s(3), s(2)));
            [p, d] = TestSpect.load_case(label);
            g = TestSpect.grid(d);
            for im = 1:g.nm
                for ir = 1:g.nr
                    kk = TestRef.num(d, sprintf('kappa_%d_%d', im, ir));
                    TestRef.assertClose(tc, smsim.kappa_f(g.mags(im), p), kk(1), tc.RTOL, 0, [label ' kappa_f']);
                end
            end
        end
        function gsprd_freq(tc, label)
            tc.factor_test(label, 'gsf', @(p, f, m, s, sc) gsf_(p, f, s));
        end
        function spect_amp_end_to_end(tc, label)
            [p, d] = TestSpect.load_case(label);
            g = TestSpect.grid(d);
            for im = 1:g.nm
                for ir = 1:g.nr
                    m = g.mags(im);
                    s = TestRef.num(d, sprintf('scal_%d_%d', im, ir));
                    run = smsim.setup_run(p, m, s(2));
                    TestRef.assertClose(tc, run.rmod, s(3), tc.RTOL, 0, [label ' rmod']);
                    got = smsim.spect_amp(g.freqs, run);
                    want = TestRef.num(d, sprintf('amp_%d_%d', im, ir));
                    TestRef.assertClose(tc, got, want, tc.RTOL, 0, sprintf('%s spect_amp M%g ir%d', label, m, ir));
                end
            end
        end
        function spect_amp_instruments(tc, label)
            % iaorins 1 with idva 0 and 1, oscillator (iaorins 2, fosc 1 Hz, damping 0.05), WA and WWSSN-SP, M 6 and Rrup of the 20 km case
            [p, d] = TestSpect.load_case(label);
            f = TestRef.num(d, 'freqs');
            s = TestRef.num(d, 'scal_3_3');
            run = smsim.setup_run(p, 6.0, s(2));
            for idva = 0:1
                run.iaorins = 1; run.idva = idva;
                TestRef.assertClose(tc, smsim.spect_amp(f, run), TestRef.num(d, sprintf('amp_i1_d%d', idva)), tc.RTOL, 0, sprintf('%s iaorins 1 idva %d', label, idva));
            end
            for idva = 0:2
                run.iaorins = 2; run.idva = idva; run.fosc = 1.0; run.damp = 0.05;
                TestRef.assertClose(tc, smsim.spect_amp(f, run), TestRef.num(d, sprintf('amp_i2_d%d', idva)), tc.RTOL, 0, sprintf('%s iaorins 2 idva %d', label, idva));
            end
            run.iaorins = 3; run.idva = 2;
            TestRef.assertClose(tc, smsim.spect_amp(f, run), TestRef.num(d, 'amp_i3'), tc.RTOL, 0, [label ' Wood-Anderson']);
            run.iaorins = 4; run.idva = 2;
            TestRef.assertClose(tc, smsim.spect_amp(f, run), TestRef.num(d, 'amp_i4'), tc.RTOL, 0, [label ' WWSSN-SP']);
        end
        % ---- bit-for-bit single-precision chain (test_f32_exact.py) ---------------------------------------------
        function spect32_factors_and_amp_exact(tc, label)
            [p, d] = TestSpect.load_case(label);
            g = TestSpect.grid(d);
            for im = 1:g.nm
                for ir = 1:g.nr
                    m = g.mags(im);
                    s = TestRef.num(d, sprintf('scal_%d_%d', im, ir));
                    S = smsim.Spect32(TestSpect.fortran_run(p, m, s));
                    nf = numel(g.freqs);
                    got = struct('butt', zeros(nf, 1, 'single'), 'hcut', zeros(nf, 1, 'single'), 'shape', zeros(nf, 1, 'single'), ...
                        'crust', zeros(nf, 1, 'single'), 'dimin', zeros(nf, 1, 'single'), 'q', zeros(nf, 1, 'single'), ...
                        'gsf', zeros(nf, 1, 'single'), 'amp', zeros(nf, 1, 'single'));
                    for k = 1:nf
                        f = g.freqs(k);
                        fc = S.factors(f);
                        got.butt(k) = fc.buttrlcf; got.hcut(k) = fc.high_cut_filter; got.shape(k) = fc.spect_shape;
                        got.crust(k) = fc.crustal_amp_factor; got.dimin(k) = fc.dimin; got.gsf(k) = fc.gsprd_freq;
                        got.q(k) = S.q(single(f)); got.amp(k) = S.eval(f);
                    end
                    for fn = fieldnames(got)'
                        k = fn{1};
                        want = TestRef.num(d, sprintf('%s_%d_%d', k, im, ir));
                        TestRef.assertUlp(tc, got.(k), want, TestSpect.maxulp(), sprintf('%s %s M%g ir%d', label, k, m, ir));
                    end
                end
            end
        end
        function spect32_instrument_options_exact(tc, label)
            % iaorins 1 with idva 0 and 1, the oscillator (fosc 1 Hz, damping 0.05) with idva 0 and 2, Wood-Anderson and WWSSN-SP
            [p, d] = TestSpect.load_case(label);
            s = TestRef.num(d, 'scal_3_3');
            freqs = TestRef.num(d, 'freqs');
            cases = {1, [0 1], 'amp_i1_d%d'; 2, [0 2], 'amp_i2_d%d'};
            for c = 1:2
                for idva = cases{c, 2}
                    S = smsim.Spect32(TestSpect.fortran_run(p, 6.0, s, cases{c, 1}, idva, 1.0, 0.05));
                    got = zeros(numel(freqs), 1, 'single');
                    for k = 1:numel(freqs), got(k) = S.eval(freqs(k)); end
                    key = sprintf(cases{c, 3}, idva);
                    TestRef.assertUlp(tc, got, TestRef.num(d, key), TestSpect.maxulp(), [label ' ' key]);
                end
            end
            for iaorins = 3:4   % complex REAL arithmetic: libgcc __powisc2, Smith division, hypot
                S = smsim.Spect32(TestSpect.fortran_run(p, 6.0, s, iaorins, 2));
                got = zeros(numel(freqs), 1, 'single');
                for k = 1:numel(freqs), got(k) = S.eval(freqs(k)); end
                TestRef.assertUlp(tc, got, TestRef.num(d, sprintf('amp_i%d', iaorins)), TestSpect.maxulp(), sprintf('%s amp_i%d', label, iaorins));
            end
        end
        function spect32_vec_equals_scalar_and_fortran(tc, label)
            [p, d] = TestSpect.load_case(label);
            f = single([10 .^ linspace(-2.5, 2.5, 400), 0, 1e-30, 0.001, 1, 3.162, 1e3, 1e5]);
            g = TestSpect.grid(d);
            sel = [1 1; 2 3; 3 6; 4 4];
            for q = 1:size(sel, 1)
                im = sel(q, 1); ir = sel(q, 2);
                m = g.mags(im);
                s = TestRef.num(d, sprintf('scal_%d_%d', im, ir));
                opts = [1 2; 1 0; 2 0; 3 2; 4 2];
                for o = 1:size(opts, 1)
                    S = smsim.Spect32(TestSpect.fortran_run(p, m, s, opts(o, 1), opts(o, 2), 1.5, 0.05));
                    got = S.vec(f);
                    want = zeros(size(f), 'single');
                    for k = 1:numel(f), want(k) = S.eval(f(k)); end
                    TestRef.assertUlp(tc, got, want, TestSpect.maxulp(), sprintf('%s vec M%g ir%d iaorins%d idva%d', label, m, ir, opts(o, 1), opts(o, 2)));
                end
                S = smsim.Spect32(TestSpect.fortran_run(p, m, s));
                TestRef.assertUlp(tc, S.vec(g.freqs), TestRef.num(d, sprintf('amp_%d_%d', im, ir)), TestSpect.maxulp(), sprintf('%s vec amp_%d_%d against Fortran', label, im, ir));
            end
        end
    end
    methods
        function factor_test(tc, label, key, fn)
            [p, d] = TestSpect.load_case(label);
            g = TestSpect.grid(d);
            for im = 1:g.nm
                for ir = 1:g.nr
                    m = g.mags(im);
                    s = TestRef.num(d, sprintf('scal_%d_%d', im, ir));
                    sc = smsim.spect_scale(p, m);
                    % Fortran's fa, fb, am0b_m0 and distances are the inputs of each factor.
                    sc.am0 = s(5); sc.fa = s(7); sc.fb = s(8); sc.am0b_m0 = s(9);
                    got = fn(p, g.freqs, m, s, sc);
                    TestRef.assertClose(tc, got, TestRef.num(d, sprintf('%s_%d_%d', key, im, ir)), tc.RTOL, 0, sprintf('%s %s M%g ir%d', label, key, m, ir));
                end
            end
        end
    end
end

function out = gsf_(p, f, s)
if p.i_gsprd_option > 0 && p.i_gsprd_option < 6
    out = smsim.gsprd_freq(f, s(3), p.r_ref, p.i_gsprd_option, p.r1_dmb_gsprd, p.pgsprd_r_le_r1_lf, ...
        p.pgsprd_r_le_r1_hf, p.pgsprd_r_gt_r1, p.ft1_dmb_gsprd, p.ft2_dmb_gsprd);
else
    out = ones(size(f));
end
end
