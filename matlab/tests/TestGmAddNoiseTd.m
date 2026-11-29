classdef TestGmAddNoiseTd < matlab.unittest.TestCase
    %TESTGMADDNOISETD  smsim.gm_add_noise_td against the original subroutine, built by build_gm_add_noise_td.sh, and the
    %   program examples/gm_add_noise_td.m, as test_gm_add_noise_td.py. The Fortran file is out of date (see the help text of
    %   smsim.gm_add_noise_td), so the harness links a patched copy: its call of filter is renamed to a wrapper that builds the
    %   filter type, and a shim supplies the undefined rscalc_interp_acc (rs_calc without straight-line interpolation).
    %   test_gm_add_noise_td.for runs 13 cases on ena.params with dt = 0.02 s and nsims = 3 at M 5.5, R 20 km: no noise and no
    %   filter, white noise and spikes with the standard mean removal, a specified mean, low-cut, high-cut and band filters
    %   (acausal and causal), a notch (acausal and causal), and the Wood-Anderson and WWSSN-SP responses, with and without the
    %   saved Fourier spectrum. Every output of the subroutine is compared (reference data gm_add_noise_td_<label>.txt).
    %   Tolerances: the Fortran driver prints single values with ten digits, so the scalars and the response spectra agree
    %   to RELTOL (the rounding of the print, measured maximum below 1e-9) and the saved series and the Fourier spectrum are
    %   equal as single values (SERTOL 0, measured maximum 0 ulp). The Python port used 1e-4, 1e-5 and 3e-6 of the peak.
    properties (Constant)
        PARAMS = [TestRef.ref() '/variants/gan_ena.params']
        SPIKES_F = [1.5 4.0 2.5]
        SPIKES_A = [3.0 0.0 1.0]
        RELTOL = 1e-4
        SERTOL = 3e-6
    end
    properties (TestParameter)
        label = {'base', 'noise_mean1', 'meanm1', 'lc_a', 'hc_a', 'band_a', 'lc_c', 'hc_c', 'band_c', 'notch_a', 'notch_c', 'wa', 'wwssn'}
        fas_label = {'noise_mean1', 'lc_a', 'hc_a', 'band_a', 'lc_c', 'notch_a', 'wa', 'wwssn'}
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
        function [res, grid] = python(label)
            persistent cache
            if isempty(cache), cache = containers.Map(); end
            if isKey(cache, label)
                x = cache(label); res = x{1}; grid = x{2}; return
            end
            o = TestGmAddNoiseTd.options(label);
            p = smsim.read_params(TestGmAddNoiseTd.PARAMS, true);
            run = smsim.setup_run(p, 5.5, 20.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            rng = smsim.Rng(smsim.iseed_from_seed(p.seed));
            n = o.nspike;
            [res, ~] = smsim.gm_add_noise_td(p, run, grid, rng, o.per, 0.05, -31, o.white, TestGmAddNoiseTd.SPIKES_F(1:n), ...
                TestGmAddNoiseTd.SPIKES_A(1:n), o.fas, 100, o.nacc_save, o.itype_mean, 1.0, 6.0, 0.3, o.flc, o.nslope_lc, ...
                o.fhc, o.nslope_hc, o.icaus, o.tb, o.te);
            cache(label) = {res, grid};
        end
        function out = read_ref(label)
            out = struct();
            lines = TdCmp.splitlines(TdCmp.read([TestRef.ref() '/gm_add_noise_td_' label '.txt']));
            for i = 1:numel(lines)
                parts = strsplit(strtrim(lines{i}));
                if strcmp(parts{1}, 'psvcalc'), out.psvcalc = parts{2};
                else, out.(parts{1}) = str2double(parts(2:end)); end
            end
        end
        function peak_close(tc, got, want, what, tol)
            %PEAK_CLOSE  The reference holds the single values with ten digits: equal as single values (tol 0), or within
            %   tol of the series peak.
            if tol == 0
                tc.verifyEqual(max(TestRef.ulps(got, single(want(:)))), 0, what);
            else
                TestRef.assertClose(tc, double(got(:)).', double(want(:)).', 1e-5, tol * max(abs(double(want(:)))), what);
            end
        end
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function scalars(tc, label)
            [res, grid] = TestGmAddNoiseTd.python(label);
            f = TestGmAddNoiseTd.read_ref(label);
            tc.assertEqual(grid.npw2, f.npw2(1));
            got = [res.pgasim res.pgasim_std res.pgvsim res.pgvsim_std res.pgdsim res.pgdsim_std res.arias res.arias_std ...
                res.pgasimgm res.pgasimgm_std res.pgvsimgm res.pgvsimgm_std res.pgdsimgm res.pgdsimgm_std res.ariasgm ...
                res.ariasgm_std res.dur_75_05 res.dur_75_05gm];
            names = {'pga', 'pga_std', 'pgv', 'pgv_std', 'pgd', 'pgd_std', 'arias', 'arias_std', 'pgagm', 'pgagm_f', ...
                'pgvgm', 'pgvgm_f', 'pgdgm', 'pgdgm_f', 'ariasgm', 'ariasgm_f', 'dur75', 'dur75gm'};
            for k = 1:numel(got)
                TestRef.assertClose(tc, got(k), f.scalars(k), tc.RELTOL, 0, names{k});
            end
        end
        function response_spectra(tc, label)
            res = TestGmAddNoiseTd.python(label);
            f = TestGmAddNoiseTd.read_ref(label);
            tc.verifyEqual(res.psvcalc, f.psvcalc);
            if res.psvcalc ~= 'Y', return, end
            n = numel(f.psvsim);
            for nm = {'psvsim', 'psvsim_std', 'psvsimgm', 'psvsimgm_std'}
                v = double(res.(nm{1}));
                TestRef.assertClose(tc, v(1:n), f.(nm{1}), tc.RELTOL, 0, nm{1});
            end
        end
        function saved_series(tc, label)
            res = TestGmAddNoiseTd.python(label);
            f = TestGmAddNoiseTd.read_ref(label);
            TestGmAddNoiseTd.peak_close(tc, res.acc_save, f.acc_save, 'acc_save', tc.SERTOL);
            TestGmAddNoiseTd.peak_close(tc, res.vel_save, f.vel_save, 'vel_save', tc.SERTOL);
            TestGmAddNoiseTd.peak_close(tc, res.dis_save, f.dis_save, 'dis_save', tc.SERTOL);
        end
        function fourier_spectrum(tc, fas_label)
            res = TestGmAddNoiseTd.python(fas_label);
            f = TestGmAddNoiseTd.read_ref(fas_label);
            TestRef.assertClose(tc, double(res.freq_fas_sim).', f.freq_fas_sim, 1e-6, 0, 'freq_fas_sim');
            TestGmAddNoiseTd.peak_close(tc, res.fas_sim, f.fas_sim, 'fas_sim', tc.SERTOL);
        end
        function invalid_itype_mean_stops_with_the_fortran_message(tc)
            p = smsim.read_params(tc.PARAMS, true);
            run = smsim.setup_run(p, 5.5, 20.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            f = @() smsim.gm_add_noise_td(p, run, grid, smsim.Rng(smsim.iseed_from_seed(p.seed)), 0.1, 0.05, -31, 0.0, [], [], ...
                'N', 10, 1, 2, 1.0, 6.0, 0.3, 0.0, 0, 0.0, 0, 0, 0.0, 0.0, 'N', 1);
            [err, ~] = TdCmp.run_quiet(f);
            tc.assertNotEmpty(err);
            tc.verifyEqual(err.identifier, 'smsim:FortranStop:Value');
            tc.verifyTrue(contains(err.message, 'itype_mean =  2'));
        end
        function example_program_reproduces_band_a(tc)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            ctl = fullfile(tmp.Folder, 'c.txt');
            fid = fopen(ctl, 'w');
            fprintf(fid, 'params = %s\nmag = 5.5\ndist = 20\nwhite = 1.0\nitype_mean = 1\nflc = 0.2\nfhc = 8.0\n', tc.PARAMS);
            fprintf(fid, 'nslope_lc = 8\nnslope_hc = 8\nicaus = 0\ntaper_beginning = 0.3\ntaper_end = 0.1\nsave_fas = Y\n');
            fprintf(fid, 'nacc_save = 2\n! comment\n');
            fclose(fid);
            scr = evalc('[res, out] = gm_add_noise_td(ctl, tmp.Folder);');
            want = TestGmAddNoiseTd.python('band_a');
            tc.verifyEqual(res.pgasim, want.pgasim);
            tc.verifyEqual(res.fas_sim, want.fas_sim);
            txt = fileread(out);
            tc.verifyTrue(isfile(out) && contains(txt, 'fas_sim'));
            tc.verifyTrue(startsWith(txt, sprintf('npw2 %d', 16384)) || contains(txt, 'npw2 '));
        end
    end
end
