classdef TestTdStages < matlab.unittest.TestCase
    %TESTTDSTAGES  Stage-by-stage comparison of the time-domain pipeline with an instrumented a_ts_drvr, as
    %   test_td_stages.py (harness/test_ats_stages.for dumps, for a fixed seed and R = 20 km, the Gaussian noise, the
    %   windowed noise, its FFT, the target spectrum, the shaped spectrum and the acceleration of three simulations
    %   (ats_<label>.bin), then the response spectrum of simulation 1 and the gm_td outputs (ats_<label>.txt); six cases:
    %   ENA at M5 and M6 (exponential window) and ENA variants with the box window, uniform noise, a low-cut pad and a
    %   coarser dt).
    %   Tolerance: none for the binary stages. The noise (smsim.Rng with the C-runtime logf), the window and the target
    %   spectrum (single operations with the C-runtime powf, expf, sinf, logf), the FFT, the shaped spectrum, the series
    %   and the velocity and displacement of the saved simulation equal the Fortran float32 arrays bit for bit
    %   (measured maximum 0 ulp in every stage of every case). Scalars the Fortran driver printed (ten digits) are
    %   compared with rtol 1e-9, the rounding of the print (measured maximum 4.4e-10).
    properties (Constant)
        PRINT = 1e-9
        TWOPI = single(6.2831853072)
    end
    properties (TestParameter)
        label = {'ena_5.0', 'ena_6.0', 'box_5.0', 'uniform_5.0', 'lowcut_5.0', 'dt01_5.0'}
        label2 = {'ena_5.0', 'ena_6.0'}
    end
    methods (Static)
        function loc = params_of(label)
            cases = TdCmp.splitlines(TdCmp.read([TestRef.harness() '/test_ats_stages.cases']));
            loc = '';
            for i = 1:numel(cases)
                t = strsplit(strtrim(cases{i}));
                if strcmp(t{1}, label), loc = t{2}; end
            end
            parts = strsplit(loc, ':');
            loc = [TestRef.ref() '/' parts{2}];
        end
        function s = setup(label)
            persistent cache
            if isempty(cache), cache = containers.Map(); end
            if isKey(cache, label), s = cache(label); return, end
            parts = strsplit(label, '_');
            mag = str2double(parts{end});
            p = smsim.read_params(TestTdStages.params_of(label), true);
            run = smsim.setup_run(p, mag, 20.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            s = struct('p', p, 'run', run, 'grid', grid);
            cache(label) = s;
        end
        function [f, t] = fortran(label)
            persistent cache
            if isempty(cache), cache = containers.Map(); end
            if isKey(cache, label), x = cache(label); f = x{1}; t = x{2}; return, end
            s = TestTdStages.setup(label);
            n = s.grid.npw2; nn = s.grid.nstop - s.grid.nstart + 1;
            names = {'noise', 'windowed', 'fft', 'spect', 'scaled', 'acc1', 'acc2', 'acc3', 'acc_save', 'vel_save', 'dis_save'};
            sizes = [nn n n n / 2 n n n n n n n];
            fid = fopen([TestRef.ref() '/ats_' label '.bin'], 'r');
            f = struct();
            for k = 1:numel(names), f.(names{k}) = fread(fid, sizes(k), 'single'); end
            extra = fread(fid, 1, 'single');
            fclose(fid);
            assert(isempty(extra), 'stage file has more data than expected');
            m = TestRef.read_name_values([TestRef.ref() '/ats_' label '.txt']);
            t = struct();
            ks = keys(m);
            for k = 1:numel(ks), t.(ks{k}) = TestRef.num(m, ks{k}); end
            cache(label) = {f, t};
        end
        function r = python(label)
            persistent cache
            if isempty(cache), cache = containers.Map(); end
            if isKey(cache, label), r = cache(label); return, end
            s = TestTdStages.setup(label);
            rng = smsim.Rng(smsim.iseed_from_seed(s.p.seed));
            run = s.run;
            [a1, run, st] = smsim.acc_ts(s.p, run, s.grid, rng);
            [a2, run] = smsim.acc_ts(s.p, run, s.grid, rng);
            a3 = smsim.acc_ts(s.p, run, s.grid, rng);
            r = struct('stages', st, 'acc', {{a1, a2, a3}});
            cache(label) = r;
        end
        function equal_single(tc, got, want, what)
            tc.verifyEqual(numel(got), numel(want), what);
            tc.verifyEqual(max(TestRef.ulps(got, want)), 0, what);
        end
    end
    methods (Test)
        function sample_counts(tc, label)
            s = TestTdStages.setup(label);
            [~, t] = TestTdStages.fortran(label);
            g = s.grid; v = t.scalars;
            tc.verifyEqual([g.nstart g.nstop g.npw2 g.ntaper], [v(1) v(2) v(3) v(5)]);
            TestRef.assertClose(tc, [g.te s.run.rmod s.run.scale.am0 s.run.scale.fa s.run.scale.fb g.dursource g.durpath g.tshift], ...
                v([4 6 7 8 9 10 11 12]), tc.PRINT, 0, 'scalars');   % measured 3.0e-10
        end
        function noise_and_window(tc, label)
            f = TestTdStages.fortran(label);
            r = TestTdStages.python(label);
            TestTdStages.equal_single(tc, r.stages.noise, f.noise, 'noise');
            TestTdStages.equal_single(tc, r.stages.windowed, f.windowed, 'windowed');
        end
        function spectrum_stages(tc, label)
            [f, t] = TestTdStages.fortran(label);
            r = TestTdStages.python(label);
            TestTdStages.equal_single(tc, r.stages.fft, f.fft, 'fft of windowed noise');
            TestRef.assertClose(tc, r.stages.sqrt_avgsqamp, t.avgsq(2), tc.PRINT, 0, 'sqrt(avgsqamp)');   % measured 2.0e-10
            TestTdStages.equal_single(tc, r.stages.spect, f.spect, 'spect_amp at the bins and Nyquist');
            TestTdStages.equal_single(tc, r.stages.scaled, f.scaled, 'shaped spectrum');
        end
        function acceleration_series_and_pga(tc, label)
            [f, t] = TestTdStages.fortran(label);
            r = TestTdStages.python(label);
            pga = zeros(1, 3);
            for k = 1:3
                TestTdStages.equal_single(tc, r.acc{k}, f.(sprintf('acc%d', k)), sprintf('acc sim %d', k));
                pga(k) = max(abs(double(r.acc{k})));
            end
            TestRef.assertClose(tc, pga, t.scalars(13:15), tc.PRINT, 0, 'peak acceleration');   % measured 2.1e-10
        end
        function response_spectrum(tc, label2)
            s = TestTdStages.setup(label2);
            [f, t] = TestTdStages.fortran(label2);
            r = TestTdStages.python(label2);
            per = single(t.per);
            omega = tc.TWOPI ./ per;
            want = [t.rd(:) t.rv(:) t.aa(:)];
            fa = zeros(numel(per), 3); pa = fa;
            for i = 1:numel(per)
                [a, b, c] = smsim.rs_calc(single(f.acc1), omega(i), 0.05, s.p.dt, 0, 0, false);
                fa(i, :) = double([a b c]);
                [a, b, c] = smsim.rs_calc(r.acc{1}, omega(i), 0.05, s.p.dt, 0, 0, false);
                pa(i, :) = double([a b c]);
            end
            TestRef.assertClose(tc, fa, want, tc.PRINT, 0, 'rs_calc on the Fortran series');   % measured 4.0e-10
            TestRef.assertClose(tc, pa, want, tc.PRINT, 0, 'rs_calc on the MATLAB series');
        end
        function gm_td_results(tc, label2)
            s = TestTdStages.setup(label2);
            [f, t] = TestTdStages.fortran(label2);
            per = single(t.per);
            [res, ~] = smsim.gm_td(s.p, s.run, s.grid, smsim.Rng(smsim.iseed_from_seed(s.p.seed)), per, 0.05, true, 2, 3);
            got = [res.pgasim res.pgasim_std res.pgvsim res.pgvsim_std res.pgdsim res.pgdsim_std res.arias res.arias_std ...
                res.pgasimgm res.pgasimgm_fctr res.pgvsimgm res.pgvsimgm_fctr res.pgdsimgm res.pgdsimgm_fctr res.ariasgm ...
                res.ariasgm_fctr res.dur_75_05 res.dur_75_05gm res.dur_95_05 res.dur_95_05gm];
            % measured maxima 4.0e-10 (scalars, with the standard deviations of 3 values), psvsim 3.4e-10, psvsimgm 4.4e-10, psvsim_std 3.2e-10
            TestRef.assertClose(tc, got, t.gm_scalars, tc.PRINT, 0, 'gm_td scalars');
            TestRef.assertClose(tc, res.psvsim, t.gm_psvsim, tc.PRINT, 0, 'psvsim');
            TestRef.assertClose(tc, res.psvsimgm, t.gm_psvsimgm, tc.PRINT, 0, 'psvsimgm');
            TestRef.assertClose(tc, res.psvsim_std, t.gm_psvsim_std, tc.PRINT, 0, 'psvsim_std');
            TestRef.assertClose(tc, res.psvsimgm_fctr, t.gm_psvsimgm_fctr, tc.PRINT, 0, 'psvsimgm_fctr');
            TestTdStages.equal_single(tc, res.acc_save, f.acc_save, 'acc_save');
            TestTdStages.equal_single(tc, res.vel_save, f.vel_save, 'vel_save');
            TestTdStages.equal_single(tc, res.dis_save, f.dis_save, 'dis_save');
            % with the Fortran series as input velocity and displacement are identical to single
            [~, vel, dis] = smsim.acc2vd(single(f.acc_save), s.p.dt);
            TestTdStages.equal_single(tc, vel, f.vel_save, 'vel from the Fortran series');
            TestTdStages.equal_single(tc, dis, f.dis_save, 'dis from the Fortran series');
        end
        function gm_td_sd_sims_file(tc, label2)
            %GM_TD_SD_SIMS_FILE  SD_sims.out, token by token. Every row is divided by the omega of the last period, as the
            %   Fortran statement does. Every token equals the Fortran text (measured maximum difference 0).
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            s = TestTdStages.setup(label2);
            [~, t] = TestTdStages.fortran(label2);
            per = single(t.per);
            out = fullfile(tmp.Folder, 'SD_sims.out');
            smsim.gm_td(s.p, s.run, s.grid, smsim.Rng(smsim.iseed_from_seed(s.p.seed)), per, 0.05, true, 2, 3, out);
            want = TdCmp.read([TestRef.ref() '/ats_' label2 '_SD_sims.out']);
            got = TdCmp.read(out);
            TdCmp.compare_text(tc, got, want, 'SD_sims.out', struct('exact', true, 'skip', {{'zzz'}}));
            ls = TdCmp.splitlines(got);
            first = strsplit(strtrim(ls{1}));
            tc.verifyEqual(first(1:3), {'isim', 'SD__0.050', 'SD__0.066'});
        end
    end
end
