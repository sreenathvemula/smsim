classdef TestFastTd < matlab.unittest.TestCase
    %TESTFASTTD  The fast time-domain code (smsim.fast.TdSim, acc_ts_batch, AccSource, gm_td, fs_td, peak_rd, peak_psv, GaussStream)
    %   against the gfortran stage dumps of reference/data (ats_<label>.bin and .txt), as python/tests/test_fast_td.py.
    %   The Fortran driver ran six cases (ENA M 5 and M 6 with the exponential window, box window, uniform noise, low-cut pad,
    %   coarser dt) with seed 123 at R = 20 km and wrote the noise, windowed noise, FFT, target spectrum, the series of the three
    %   simulations, the response spectrum of simulation 1 and the gm_td outputs. Nothing here uses the single-precision emulation
    %   of the exact port.
    %   Measured maxima (2026-11-29, all six cases, MATLAB R2026b; the tolerances are 1.5 to 3 times these):
    %     series, difference / peak of the series                3.0e-7 (single FFT of the Fortran program against double fft)
    %     PGA of the simulations                                 3.7e-7
    %     target spectrum at the bins                            1.5e-6 (Fortran evaluates it at single frequencies)
    %     peak_psv on the Fortran series 1                       2.1e-7 (against the Fortran psv of rs_calc)
    %     gm_td psvsim 7.3e-7, psvsimgm 7.7e-7, psvsim_std 6.9e-6
    %     velocity / peak 3.4e-7, displacement / peak 3.1e-4 (a double integral of the 3e-7 series difference)
    %     gm_td scalars 4.4e-5 (PGD standard deviation of 3 values cancels digits), see the log line of each case
    properties (TestParameter)
        label = {'ena_5.0', 'ena_6.0', 'box_5.0', 'uniform_5.0', 'lowcut_5.0', 'dt01_5.0'}
        label2 = {'ena_5.0', 'ena_6.0'}
        seed = {-123, -1234567890, -5}
    end
    methods (Static)
        function s = setup(label)
            persistent cache
            if isempty(cache), cache = containers.Map(); end
            if isKey(cache, label), s = cache(label); return, end
            ln = FastRef.splitlines(FastRef.read([FastRef.harness() '/test_ats_stages.cases']));
            loc = '';
            for i = 1:numel(ln)
                t = strsplit(strtrim(ln{i}));
                if strcmp(t{1}, label), loc = t{2}; end
            end
            parts = strsplit(loc, ':');
            pars = strsplit(label, '_');
            p = FastRef.read_params([FastRef.ref() '/' parts{2}], true);
            run = smsim.setup_run(p, str2double(pars{end}), 20.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            s = struct('p', p, 'run', run, 'grid', grid);
            cache(label) = s;
        end
        function [f, t] = fortran(label)
            persistent cache
            if isempty(cache), cache = containers.Map(); end
            if isKey(cache, label), x = cache(label); f = x{1}; t = x{2}; return, end
            s = TestFastTd.setup(label);
            n = s.grid.npw2; nn = s.grid.nstop - s.grid.nstart + 1;
            names = {'noise', 'windowed', 'fft', 'spect', 'scaled', 'acc1', 'acc2', 'acc3', 'acc_save', 'vel_save', 'dis_save'};
            sizes = [nn n n n / 2 n n n n n n n];
            fid = fopen([FastRef.ref() '/ats_' label '.bin'], 'r');
            f = struct();
            for k = 1:numel(names), f.(names{k}) = double(fread(fid, sizes(k), 'single')); end
            fclose(fid);
            m = FastRef.read_name_values([FastRef.ref() '/ats_' label '.txt']);
            t = struct();
            ks = keys(m);
            for k = 1:numel(ks), t.(ks{k}) = m(ks{k}); end
            cache(label) = {f, t};
        end
        function e = frac_of_peak(a, b)
            e = max(abs(a(:) - b(:))) / max(abs(b(:)));
        end
    end
    methods (Test)
        function window(tc, label)
            s = TestFastTd.setup(label); f = TestFastTd.fortran(label);
            sim = smsim.fast.TdSim(s.p, s.run, s.grid, smsim.fast.new_stream(s.p));
            if s.p.iran_type ~= 0, return, end   % the noise is stored only for Gaussian noise, so the window can be isolated
            w = f.windowed(s.grid.nstart:s.grid.nstop);
            mask = abs(f.noise) > 1e-3;
            r = w(mask) ./ f.noise(mask);
            excess = max(abs(r - sim.window(mask)) - (3e-8 + 5e-6 * abs(sim.window(mask))));
            tc.verifyLessThanOrEqual(excess, 0, 'window against the Fortran windowed noise');   % box taper ends: single sin near pi, absolute 1.1e-8
        end
        function noise_equals_fortran_noise(tc, label)
            % GaussStream gives the Fortran noise: equal samples, or one or two single steps (logf in the C runtime against a double
            % logarithm rounded to single) in about 0.1 to 0.5 percent of them
            s = TestFastTd.setup(label); f = TestFastTd.fortran(label);
            if s.p.iran_type ~= 0, return, end
            n = s.grid.nstop - s.grid.nstart + 1;
            g = smsim.fast.new_stream(s.p).gasdev(n);
            u = ulps_(g, single(f.noise));
            tc.log(1, sprintf('MEASURED %s noise: %d of %d samples differ, largest %d ulp', label, nnz(u), n, max(u)));
            tc.verifyLessThanOrEqual(max(u), 2);
            tc.verifyLessThan(nnz(u) / n, 0.01);
        end
        function target_spectrum(tc, label)
            s = TestFastTd.setup(label); f = TestFastTd.fortran(label);
            sim = smsim.fast.TdSim(s.p, s.run, s.grid, smsim.fast.new_stream(s.p));
            [~, amp] = sim.spectrum();
            e = max(abs(amp ./ f.spect - 1));
            tc.log(1, sprintf('MEASURED %s target spectrum: %.3g', label, e));
            tc.verifyLessThan(e, 3e-6);
        end
        function series_and_pga(tc, label)
            s = TestFastTd.setup(label); [f, t] = TestFastTd.fortran(label);
            acc = smsim.fast.acc_ts_batch(s.p, s.run, s.grid, smsim.fast.new_stream(s.p), 3);
            e = zeros(1, 3);
            for k = 1:3
                e(k) = TestFastTd.frac_of_peak(acc(:, k), f.(sprintf('acc%d', k)));
                tc.verifyLessThan(e(k), 5e-7, sprintf('simulation %d', k));
            end
            pga = max(abs(acc), [], 1);
            r = max(abs(pga ./ t.scalars(13:15) - 1));
            tc.log(1, sprintf('MEASURED %s series / peak %.3g, PGA %.3g', label, max(e), r));
            tc.verifyLessThan(r, 4e-7);
        end
        function acc_source_serves_the_batches_one_by_one(tc)
            s = TestFastTd.setup('ena_5.0');
            ref = smsim.fast.acc_ts_batch(s.p, s.run, s.grid, smsim.fast.new_stream(s.p), 5);
            src = smsim.fast.AccSource(s.p, s.run, s.grid, smsim.fast.new_stream(s.p), 5);
            for k = 1:5
                a = src.next();
                tc.verifyClass(a, 'single');
                tc.verifyEqual(a, single(ref(:, k)));
            end
        end
        function batches_of_any_size_give_the_same_series(tc)
            % the stream is sequential, so 5 simulations in batches of 2 are the 5 simulations in one batch
            s = TestFastTd.setup('ena_5.0');
            a = smsim.fast.acc_ts_batch(s.p, s.run, s.grid, smsim.fast.new_stream(s.p), 5, 64 * s.grid.npw2 * 2);
            b = smsim.fast.acc_ts_batch(s.p, s.run, s.grid, smsim.fast.new_stream(s.p), 5);
            tc.verifyLessThan(max(abs(a(:) - b(:))) / max(abs(b(:))), 1e-12);
        end
        function gm_td(tc, label)
            s = TestFastTd.setup(label); [f, t] = TestFastTd.fortran(label);
            per = double(single(t.per(:)));
            [res, ~] = smsim.fast.gm_td(s.p, s.run, s.grid, smsim.fast.new_stream(s.p), per, 0.05, true, 2, 3);
            got = [res.pgasim res.pgasim_std res.pgvsim res.pgvsim_std res.pgdsim res.pgdsim_std res.arias res.arias_std ...
                res.pgasimgm res.pgasimgm_fctr res.pgvsimgm res.pgvsimgm_fctr res.pgdsimgm res.pgdsimgm_fctr res.ariasgm ...
                res.ariasgm_fctr res.dur_75_05 res.dur_75_05gm res.dur_95_05 res.dur_95_05gm];
            g = t.gm_scalars;
            tol = 1e-5 * ones(1, 20);
            tol([1 3 7 9 11 15]) = 1e-6;   % means of PGA, PGV, Arias and their geometric means
            tol([5 6 13 14]) = 1e-3;       % PGD: a double integral, and its standard deviation cancels digits
            tol(17:20) = 1e-6;             % durations are multiples of dt
            r = abs(got ./ g - 1);
            tc.log(1, sprintf('MEASURED %s gm_td scalars: %.3g', label, max(r)));
            tc.verifyTrue(all(r <= tol), sprintf('relative differences %s, tolerances %s', mat2str(r, 3), mat2str(tol)));
            e1 = max(abs(res.psvsim(:) ./ t.gm_psvsim(:) - 1));
            e2 = max(abs(res.psvsimgm(:) ./ t.gm_psvsimgm(:) - 1));
            e3 = max(abs(res.psvsim_std(:) ./ t.gm_psvsim_std(:) - 1));
            e4 = max(abs(res.psvsimgm_fctr(:) ./ t.gm_psvsimgm_fctr(:) - 1));
            tc.log(1, sprintf('MEASURED %s gm_td psv: %.3g %.3g %.3g %.3g', label, e1, e2, e3, e4));
            tc.verifyLessThan(e1, 3e-6); tc.verifyLessThan(e2, 3e-6); tc.verifyLessThan(e3, 3e-5); tc.verifyLessThan(e4, 3e-6);
            ea = TestFastTd.frac_of_peak(res.acc_save, f.acc_save);
            ev = TestFastTd.frac_of_peak(res.vel_save, f.vel_save);
            ed = TestFastTd.frac_of_peak(res.dis_save, f.dis_save);
            tc.log(1, sprintf('MEASURED %s saved series / peak: acc %.3g vel %.3g dis %.3g', label, ea, ev, ed));
            tc.verifyLessThan(ea, 5e-7); tc.verifyLessThan(ev, 1e-6); tc.verifyLessThan(ed, 5e-4);
            tc.verifyEqual(size(res.psv4), [3 numel(per)]);
        end
        function peak_psv_on_fortran_series(tc, label2)
            % the recurrence on the Fortran series 1 gives the psv that rs_calc of Fortran wrote
            s = TestFastTd.setup(label2); [f, t] = TestFastTd.fortran(label2);
            per = double(single(t.per(:)));
            psv = smsim.fast.peak_psv(f.acc1, double(single(s.p.dt)), per, 0.05);
            e = max(abs(psv(:) ./ t.psv(:) - 1));
            tc.log(1, sprintf('MEASURED %s peak_psv: %.3g', label2, e));
            tc.verifyLessThan(e, 3e-7);
        end
        function peak_rd_against_exact_rdrvaa_for_all_periods_and_dampings(tc)
            % the filter form against the sample loop of smsim.rdrvaa (single result): short and long periods, damping 0 to 0.99
            s = TestFastTd.setup('ena_6.0'); f = TestFastTd.fortran('ena_6.0');
            dt = double(single(s.p.dt));
            acc = [f.acc1, f.acc2];
            worst = 0;
            for damp = [0 0.02 0.05 0.3 0.99]
                for per = [0.01 0.05 0.3 2 10 50 100]
                    om = 2 * pi / per;
                    got = smsim.fast.peak_rd(acc, dt, om, damp);
                    for k = 1:2
                        want = double(smsim.rdrvaa(single(acc(:, k)), om, damp, dt));
                        worst = max(worst, abs(got(k) / want - 1));
                    end
                end
            end
            tc.log(1, sprintf('MEASURED peak_rd against rdrvaa: %.3g (the exact value is rounded to single, 6e-8)', worst));
            tc.verifyLessThan(worst, 3e-7);
        end
        function peak_rd_damping_of_one_or_more_follows_the_exact_code(tc)
            % damping of 1 or more makes sqrt(1 - damp^2) of rdrvaa not a number: the fast code runs rdrvaa and gives its value
            a = single(sin(0.3 * (1:3000)'));
            for damp = [1 1.5 3]
                got = smsim.fast.peak_rd(double(a), 0.01, 2 * pi / 0.5, damp);
                want = double(smsim.rdrvaa(a, 2 * pi / 0.5, damp, 0.01));
                tc.verifyEqual(got, want);
                tc.verifyTrue(isreal(got));
            end
        end
        function fs_td_against_exact_fs_td(tc)
            % smsim.fast.fs_td against smsim.fs_td (which equals the Fortran fs_td, TestFasTd) for 3 simulations of ENA M 5
            s = TestFastTd.setup('ena_5.0');
            p = s.p; p.nsims = 3;
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            per = single([0.1 0.5 2.0]);
            fx = 'ena.params';
            [a, ~] = smsim.fs_td(p, s.run, s.grid, per, 0.05, true, 2, 3, fx, [], tmp);
            [b, ~] = smsim.fast.fs_td(p, s.run, s.grid, per, 0.05, true, 2, 3, fx, [], tmp);
            ref_peak = @(x) max(abs(double(x(:))));
            nf = numel(b.fas_td_cabs_avg);   % the exact arrays hold the Nyquist bin as well (zero: not used)
            e_avg = max(abs(double(a.fas_td_cabs_avg(1:nf)) - b.fas_td_cabs_avg)) / ref_peak(a.fas_td_cabs_avg);
            e_sq = max(abs(double(a.fas_td_cabs_sqavg(1:nf)) - b.fas_td_cabs_sqavg)) / ref_peak(a.fas_td_cabs_sqavg);
            e_last = max(abs(double(a.fas_td_cabs) - b.fas_td_cabs)) / ref_peak(a.fas_td_cabs);
            e_psv = max(abs(double(a.psvsim) ./ b.psvsim - 1));
            e_pga = abs(double(a.pgasim) / b.pgasim - 1);
            tc.log(1, sprintf('MEASURED fs_td fast against exact: E(fas) %.3g, sqrt(E(fas^2)) %.3g, last %.3g (of the column peak), psv %.3g, PGA %.3g', ...
                e_avg, e_sq, e_last, e_psv, e_pga));
            tc.verifyLessThan(e_avg, 1e-5); tc.verifyLessThan(e_sq, 1e-5); tc.verifyLessThan(e_last, 1e-5);
            tc.verifyLessThan(e_psv, 3e-6); tc.verifyLessThan(e_pga, 1e-6);
            tc.verifyEqual(a.f_fas_td, b.f_fas_td);
        end
        function gauss_stream_equals_rng(tc, seed)
            % same ran1 integers (uniform: equal), same gasdev sequence (equal, or one or two single steps in about 0.1 percent)
            r = smsim.Rng(seed); g = smsim.fast.GaussStream(seed);
            tc.verifyEqual(g.uniform(500), r.ran1_array(500));
            r = smsim.Rng(seed); g = smsim.fast.GaussStream(seed);
            a = r.gasdev_array(4001);
            b = [g.gasdev(1000); g.gasdev(1); g.gasdev(2000); g.gasdev(1000)];
            u = ulps_(a, b);
            tc.log(1, sprintf('MEASURED GaussStream seed %d: %d of 4001 deviates differ, largest %d ulp', seed, nnz(u), max(u)));
            tc.verifyLessThanOrEqual(max(u), 2);
            tc.verifyLessThan(nnz(u), 20);
            tc.verifyEqual(g.gasdev(1), r.gasdev(), 'the generator is in the state of Rng after the same number of deviates');
        end
        function gauss_stream_swaps_seeds_as_the_noise_code_does(tc)
            % ran1 with a second seed through the same shuffle table (gm_add_noise_td): the stream and Rng agree
            r = smsim.Rng(-77); g = smsim.fast.GaussStream(-77);
            x1 = r.gasdev_array(300); y1 = g.gasdev(300);
            i1 = r.idum; r.idum = -31; v = r.ran1_array(50); i2 = r.idum; r.idum = i1;
            j1 = g.idum; g.idum = -31; w = g.uniform(50); j2 = g.idum; g.idum = j1;
            tc.verifyEqual(w, v);
            tc.verifyEqual(j2, i2);
            x2 = r.gasdev_array(300); y2 = g.gasdev(300);
            tc.verifyLessThanOrEqual(max(ulps_([x1; x2], [y1; y2])), 2);
        end
        function tdsim_state_carries_gsprd_side_effects_like_acc_ts(tc)
            % gsprd option 2 sets r_ref = 1 after the first spectrum: the run the object returns holds that change, and the
            % spectrum of simulation 1 differs from that of simulation 2 when r_ref was not 1
            p = FastRef.read_params([FastRef.ref() '/variants/gsprd2.params'], true);
            run = smsim.setup_run(p, 6.0, 20.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            [acc, run2] = smsim.fast.acc_ts_batch(p, run, grid, smsim.fast.new_stream(p), 3);
            rng = smsim.Rng(smsim.iseed_from_seed(p.seed));
            run1 = run;
            for k = 1:3, [a, run1] = smsim.acc_ts(p, run1, grid, rng); e = TestFastTd.frac_of_peak(acc(:, k), double(a)); tc.verifyLessThan(e, 1e-6); end
            tc.verifyEqual(run2.params.r_ref, run1.params.r_ref);
        end
    end
end

function u = ulps_(got, want)
% distance in single steps between two arrays (0 for equal values)
got = single(got(:)); want = single(want(:));
gi = double(typecast(got, 'int32')); wi = double(typecast(want, 'int32'));
gi(gi < 0) = -2147483648 - gi(gi < 0);
wi(wi < 0) = -2147483648 - wi(wi < 0);
u = abs(gi - wi);
u(got == want) = 0;
end
