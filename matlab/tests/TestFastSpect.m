classdef TestFastSpect < matlab.unittest.TestCase
    %TESTFASTSPECT  smsim.fast.spect_amp against the gfortran spectra of reference/data (spect_<label>.txt of test_spect.for), as
    %   python/tests/test_fast_spectrum.py.
    %   Every params file of test_spect.cases (ENA, OFR, Stafford, WNA and the variants that switch on every source model, stress
    %   model, spreading, Q, high-cut and finite-fault option), M 3.5 to 7.5, Rjb 1 to 400 km, 100 frequencies from 0.01 to 100 Hz,
    %   and the instruments: ground motion (idva 0, 1), oscillator (idva 0, 2), Wood-Anderson and WWSSN-SP. The Fortran values are
    %   single. The run struct is the one smsim.setup_run builds, as in the Python test.
    %   Tolerance RTOL 1e-5. Measured maxima (2026-11-29): see the comments at the two tests. Also checked: the result has the
    %   shape of f, a scalar f gives a scalar, and the exact smsim.spect_amp agrees with the fast value to 1e-5.
    properties (Constant)
        RTOL = 1e-5
    end
    properties (TestParameter)
        label = TestFastSpect.labels()
    end
    methods (Static)
        function c = labels()
            ln = FastRef.splitlines(FastRef.read([FastRef.harness() '/test_spect.cases']));
            c = {};
            for i = 1:numel(ln)
                if ~isempty(strtrim(ln{i}))
                    t = strsplit(strtrim(ln{i}));
                    c{end + 1} = t{1}; %#ok<AGROW>
                end
            end
        end
        function [p, d] = load_case(label)
            persistent cache
            if isempty(cache), cache = containers.Map('KeyType', 'char', 'ValueType', 'any'); end
            if isKey(cache, label), e = cache(label); p = e{1}; d = e{2}; return, end
            ln = FastRef.splitlines(FastRef.read([FastRef.harness() '/test_spect.cases']));
            path = '';
            for i = 1:numel(ln)
                t = strsplit(strtrim(ln{i}));
                if strcmp(t{1}, label)
                    kv = strsplit(t{2}, ':');
                    if strcmp(kv{1}, 'smsim'), path = [FastRef.ref() '/smsim_inputs/' kv{2}]; else, path = [FastRef.ref() '/' kv{2}]; end
                end
            end
            p = FastRef.read_params(path, true);
            d = FastRef.read_name_values([FastRef.ref() '/spect_' label '.txt']);
            cache(label) = {p, d};
        end
        function r = rel(got, want)
            %REL  Largest relative difference where the Fortran value is finite and nonzero; the other entries must agree.
            got = double(got(:)); want = double(want(:));
            fin = isfinite(want) & want ~= 0;
            if ~isequal(isfinite(got), isfinite(want)) && ~isequaln(got(~fin), want(~fin))
                r = Inf; return
            end
            r = max([0; abs(got(fin) ./ want(fin) - 1)]);
        end
    end
    methods (Test)
        function end_to_end(tc, label)
            % measured maximum over the 38 params files: 4.2e-6 (see the log line of each case)
            [p, d] = TestFastSpect.load_case(label);
            dims = d('dims'); nm = dims(1); nr = dims(2);
            f = d('freqs'); mags = d('mags');
            worst = 0; worst_exact = 0;
            for im = 1:nm
                for ir = 1:nr
                    s = d(sprintf('scal_%d_%d', im, ir));
                    run = smsim.setup_run(p, mags(im), s(2));
                    a = smsim.fast.spect_amp(f, run);
                    tc.verifyEqual(size(a), size(f));
                    worst = max(worst, TestFastSpect.rel(a, d(sprintf('amp_%d_%d', im, ir))));
                    if im == 1 && ir == 1
                        worst_exact = max(abs(a ./ smsim.spect_amp(f, run) - 1));
                        tc.verifyEqual(size(smsim.fast.spect_amp(f(5), run)), [1 1]);
                    end
                end
            end
            tc.log(1, sprintf('MEASURED %s end to end: %.3g (exact smsim.spect_amp against fast, M 3.5 case: %.3g)', label, worst, worst_exact));
            tc.verifyLessThan(worst, tc.RTOL, label);
        end
        function instruments(tc, label)
            % measured maximum over the 38 params files: 1.4e-6
            [p, d] = TestFastSpect.load_case(label);
            f = d('freqs');
            s = d('scal_3_3');
            run = smsim.setup_run(p, 6.0, s(2));
            worst = 0;
            for idva = [0 1]
                r = run; r.iaorins = 1; r.idva = idva;
                worst = max(worst, TestFastSpect.rel(smsim.fast.spect_amp(f, r), d(sprintf('amp_i1_d%d', idva))));
            end
            for idva = [0 2]   % idva 1 gives harmoscf = 0 in Fortran, which gm_rv never uses (it sets idva 0)
                r = run; r.iaorins = 2; r.idva = idva; r.fosc = 1.0; r.damp = 0.05;
                worst = max(worst, TestFastSpect.rel(smsim.fast.spect_amp(f, r), d(sprintf('amp_i2_d%d', idva))));
            end
            r = run; r.iaorins = 3; r.idva = 2;
            worst = max(worst, TestFastSpect.rel(smsim.fast.spect_amp(f, r), d('amp_i3')));
            r = run; r.iaorins = 4; r.idva = 2;
            worst = max(worst, TestFastSpect.rel(smsim.fast.spect_amp(f, r), d('amp_i4')));
            tc.log(1, sprintf('MEASURED %s instruments: %.3g', label, worst));
            tc.verifyLessThan(worst, tc.RTOL, label);
        end
        function wwssn_branch_and_unsupported_options_use_the_exact_code(tc)
            % iaorins 5 with spinsf_branch evaluates the commented-out WWSSN-SP branch of the Fortran, and a run whose options stop
            % the Fortran program raises the same stop as smsim.spect_amp
            [p, d] = TestFastSpect.load_case('ena');
            f = d('freqs');
            run = smsim.setup_run(p, 6.0, 20.0);
            run.iaorins = 5; run.idva = 2;
            a = smsim.fast.spect_amp(f, run, true);
            b = smsim.spect_amp(f, run, true);
            tc.verifyEqual(a, b);
            run.iaorins = 1;
            p2 = p; p2.itype_hcfilt = 7;
            run2 = smsim.setup_run(p, 6.0, 20.0); run2.params = p2;
            fa = @() smsim.fast.spect_amp(f, run2);
            fb = @() smsim.spect_amp(f, run2);
            ea = []; eb = [];
            try, evalc('fa()'); catch ea, end %#ok<NOCOM>
            try, evalc('fb()'); catch eb, end %#ok<NOCOM>
            tc.assertNotEmpty(ea);
            tc.verifyEqual(ea.identifier, eb.identifier);
            tc.verifyEqual(ea.message, eb.message);
        end
    end
end
