classdef TestFastNoise < matlab.unittest.TestCase
    %TESTFASTNOISE  smsim.fast.gm_add_noise_td and examples/fast/gm_add_noise_td.m against the gfortran test driver of
    %   test_gm_add_noise_td.for (reference/data/gm_add_noise_td_<label>.txt), as the fast part of python/tests/test_fast_programs.py.
    %   The 13 cases are those of TestGmAddNoiseTd (ena.params with dt = 0.02 s and nsims = 3 at M 5.5, R 20 km: no noise and no
    %   filter, white noise and spikes, a specified mean, low-cut, high-cut and band filters, causal and acausal, a notch, the
    %   Wood-Anderson and WWSSN-SP responses, with and without the saved Fourier spectrum).
    %   Comparison: the scalars and the response spectra relative to the Fortran value; the saved acceleration, the velocity and
    %   the Fourier spectrum relative to the peak of the Fortran series (the velocity and the displacement of the filtered cases
    %   relative to the peak of the case without filter, because the notch filter and the unfiltered drift carry the difference of the
    %   noise), as in the Python test. Tolerance REL_GAN for all of them. The measured maxima per quantity are logged by each case.
    properties (Constant)
        PARAMS = [FastRef.ref() '/variants/gan_ena.params']
        SPIKES_F = [1.5 4.0 2.5]
        SPIKES_A = [3.0 0.0 1.0]
        REL_GAN = 1e-3   % measured maximum over the cases: see the log lines (MEASURED_GAN)
    end
    properties (TestParameter)
        label = {'base', 'noise_mean1', 'meanm1', 'lc_a', 'hc_a', 'band_a', 'lc_c', 'hc_c', 'band_c', 'notch_a', 'notch_c', 'wa', 'wwssn'}
    end
    methods (Static)
        function o = options(label)
            o = struct('white', 0, 'nspike', 0, 'fas', 'N', 'nacc_save', 2, 'itype_mean', 0, 'flc', 0, 'fhc', 0, ...
                'nslope_lc', 0, 'nslope_hc', 0, 'icaus', 0, 'tb', 0, 'te', 0, 'per', [0.1 0.5 1.0]);
            switch label
                case 'noise_mean1', c = struct('white', 2.0, 'nspike', 3, 'itype_mean', 1, 'fas', 'Y', 'nacc_save', 1);
                case 'meanm1', c = struct('itype_mean', -1, 'nspike', 1);
                case 'lc_a', c = struct('flc', 0.1, 'nslope_lc', 3, 'icaus', 0, 'tb', 0.5, 'te', 0.5, 'fas', 'Y', 'itype_mean', 1);
                case 'hc_a', c = struct('fhc', 10.0, 'nslope_hc', 6, 'icaus', 0, 'tb', 0.2, 'te', 0.2, 'fas', 'Y');
                case 'band_a', c = struct('flc', 0.2, 'fhc', 8.0, 'nslope_lc', 8, 'nslope_hc', 8, 'icaus', 0, 'tb', 0.3, 'te', 0.1, ...
                        'fas', 'Y', 'white', 1.0, 'itype_mean', 1);
                case 'lc_c', c = struct('flc', 0.1, 'nslope_lc', 3, 'icaus', 1, 'fas', 'Y');
                case 'hc_c', c = struct('fhc', 10.0, 'nslope_hc', 5, 'icaus', 1);
                case 'band_c', c = struct('flc', 0.2, 'fhc', 8.0, 'nslope_lc', 4, 'nslope_hc', 6, 'icaus', 1);
                case 'notch_a', c = struct('flc', 2.0, 'fhc', 2.0, 'nslope_lc', 3, 'nslope_hc', 1, 'icaus', 0, 'tb', 0.1, 'te', 0.1, 'fas', 'Y');
                case 'notch_c', c = struct('flc', 2.0, 'fhc', 2.0, 'nslope_lc', 3, 'nslope_hc', 1, 'icaus', 1);
                case 'wa', c = struct('per', -2.0, 'itype_mean', 1, 'fas', 'Y');
                case 'wwssn', c = struct('per', -3.0, 'fas', 'Y');
                otherwise, c = struct();
            end
            f = fieldnames(c);
            for i = 1:numel(f), o.(f{i}) = c.(f{i}); end
        end
        function [res, grid] = fast(label)
            persistent cache
            if isempty(cache), cache = containers.Map(); end
            if isKey(cache, label), x = cache(label); res = x{1}; grid = x{2}; return, end
            o = TestFastNoise.options(label);
            p = FastRef.read_params(TestFastNoise.PARAMS, true);
            run = smsim.setup_run(p, 5.5, 20.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            rng = smsim.Rng(smsim.iseed_from_seed(p.seed));
            n = o.nspike;
            [res, ~] = smsim.fast.gm_add_noise_td(p, run, grid, rng, o.per, 0.05, -31, o.white, TestFastNoise.SPIKES_F(1:n), ...
                TestFastNoise.SPIKES_A(1:n), o.fas, 100, o.nacc_save, o.itype_mean, 1.0, 6.0, 0.3, o.flc, o.nslope_lc, ...
                o.fhc, o.nslope_hc, o.icaus, o.tb, o.te);
            cache(label) = {res, grid};
        end
        function out = read_ref(label)
            out = struct();
            lines = FastRef.splitlines(FastRef.read([FastRef.ref() '/gm_add_noise_td_' label '.txt']));
            for i = 1:numel(lines)
                parts = strsplit(strtrim(lines{i}));
                if strcmp(parts{1}, 'psvcalc'), out.psvcalc = parts{2};
                else, out.(parts{1}) = str2double(parts(2:end)); end
            end
        end
        function e = rel_err(got, want)
            got = double(got(:)).'; want = double(want(:)).';
            e = max(abs(got - want) ./ abs(want));
        end
    end
    methods (Test)
        function against_gfortran(tc, label)
            [res, grid] = TestFastNoise.fast(label);
            f = TestFastNoise.read_ref(label);
            base = TestFastNoise.read_ref('base');
            tc.assertEqual(grid.npw2, f.npw2(1));
            got = [res.pgasim res.pgasim_std res.pgvsim res.pgvsim_std res.pgdsim res.pgdsim_std res.arias res.arias_std ...
                res.pgasimgm res.pgasimgm_std res.pgvsimgm res.pgvsimgm_std res.pgdsimgm res.pgdsimgm_std res.ariasgm ...
                res.ariasgm_std res.dur_75_05 res.dur_75_05gm];
            e = struct('scalars', TestFastNoise.rel_err(got, f.scalars));
            tc.verifyEqual(res.psvcalc, f.psvcalc);
            if res.psvcalc == 'Y'
                n = numel(f.psvsim);
                e.psv = 0;
                for nm = {'psvsim', 'psvsim_std', 'psvsimgm', 'psvsimgm_std'}
                    v = double(res.(nm{1}));
                    e.psv = max(e.psv, TestFastNoise.rel_err(v(1:n), f.(nm{1})));
                end
            end
            e.acc_save = max(abs(double(res.acc_save(:)) - f.acc_save(:))) / max(abs(f.acc_save));
            if ismember(label, {'wa', 'wwssn'}), vel_norm = max(abs(f.vel_save)); else, vel_norm = max(abs(base.vel_save)); end
            e.vel_save = max(abs(double(res.vel_save(:)) - f.vel_save(:))) / vel_norm;
            e.dis_save = max(abs(double(res.dis_save(:)) - f.dis_save(:))) / max(abs(base.dis_save));
            if any(strcmp(label, {'noise_mean1', 'lc_a', 'hc_a', 'band_a', 'lc_c', 'notch_a', 'wa', 'wwssn'}))
                e.fas_sim = max(abs(double(res.fas_sim(:)) - f.fas_sim(:))) / max(abs(f.fas_sim));
                e.freq = TestFastNoise.rel_err(res.freq_fas_sim, f.freq_fas_sim);
            end
            names = fieldnames(e);
            msg = '';
            for k = 1:numel(names), msg = [msg sprintf(' %s %.3g', names{k}, e.(names{k}))]; end %#ok<AGROW>
            tc.log(1, sprintf('MEASURED_GAN %s:%s', label, msg));
            for k = 1:numel(names), tc.verifyLessThanOrEqual(e.(names{k}), tc.REL_GAN, [label ' ' names{k}]); end
        end
        function used_generator_is_passed_to_the_exact_code(tc)
            % an Rng that has drawn numbers is not the start of the Fortran sequence: the exact routine runs and gives its result
            p = FastRef.read_params(tc.PARAMS, true);
            run = smsim.setup_run(p, 5.5, 20.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            r1 = smsim.Rng(smsim.iseed_from_seed(p.seed)); r1.gasdev_array(10);
            r2 = smsim.Rng(smsim.iseed_from_seed(p.seed)); r2.gasdev_array(10);
            args = {0.05, -31, 0.0, [], [], 'N', 10, 1, 0, 1.0, 6.0, 0.0, 0, 0.0, 0, 0, 0.0, 0.0, 'N', 1};
            a = smsim.fast.gm_add_noise_td(p, run, grid, r1, 0.1, args{:});
            b = smsim.gm_add_noise_td(p, run, grid, r2, 0.1, args{:});
            tc.verifyEqual(a, b);
        end
        function invalid_itype_mean_stops_with_the_fortran_message(tc)
            p = FastRef.read_params(tc.PARAMS, true);
            run = smsim.setup_run(p, 5.5, 20.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            f = @() smsim.fast.gm_add_noise_td(p, run, grid, smsim.Rng(smsim.iseed_from_seed(p.seed)), 0.1, 0.05, -31, 0.0, [], [], ...
                'N', 10, 1, 2, 1.0, 6.0, 0.3, 0.0, 0, 0.0, 0, 0, 0.0, 0.0, 'N', 1);
            ME = [];
            try, evalc('f()'); catch ME, end %#ok<NOCOM>
            tc.assertNotEmpty(ME);
            tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Value');
            tc.verifyTrue(contains(ME.message, 'itype_mean =  2'));
        end
        function example_program_reproduces_band_a(tc)
            % examples/fast/gm_add_noise_td.m on the control file of the band_a case: the same results as the exact example
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            ctl = fullfile(tmp, 'c.txt');
            fid = fopen(ctl, 'w');
            fprintf(fid, 'params = %s\nmag = 5.5\ndist = 20\nwhite = 1.0\nitype_mean = 1\nflc = 0.2\nfhc = 8.0\n', tc.PARAMS);
            fprintf(fid, 'nslope_lc = 8\nnslope_hc = 8\nicaus = 0\ntaper_beginning = 0.3\ntaper_end = 0.1\nsave_fas = Y\n');
            fprintf(fid, 'nacc_save = 2\n! comment\n');
            fclose(fid);
            mkdir(fullfile(tmp, 'e')); mkdir(fullfile(tmp, 'f'));
            old = cd([FastRef.root() '/matlab/examples']);
            try
                evalc('[res_e, out_e] = gm_add_noise_td(ctl, fullfile(tmp, ''e''));');
            catch ME
                cd(old); rethrow(ME);
            end
            cd(old);
            evalc('[res_f, out_f] = FastRef.call(''gm_add_noise_td'', ctl, fullfile(tmp, ''f''));');
            tc.verifyTrue(isfile(out_f));
            d = FastRef.diff_files(out_f, out_e, 'gm_add_noise_td.out', 'col');
            tc.log(1, sprintf('MEASURED_GAN example band_a output file, fast against exact: %.3g of the column maximum', d.rel));
            tc.verifyLessThan(d.rel, 1e-3);
            tc.verifyLessThan(abs(double(res_f.pgasim) / double(res_e.pgasim) - 1), 1e-3);
        end
    end
end
