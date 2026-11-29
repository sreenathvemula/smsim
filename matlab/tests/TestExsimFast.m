classdef TestExsimFast < matlab.unittest.TestCase
    %TESTEXSIMFAST  The fast double-precision EXSIM (exsim.fast.run_exsim and the functions of matlab/+exsim/+fast) against the
    %   gfortran reference data of reference/data/exsim, with tolerances. The exact single-precision path (exsim.run_exsim) is
    %   tested bit for bit in TestExsimRuns, TestExsimTsUnits, TestExsimGeometry and TestExsimSource.
    %   What the fast path computes in double precision: the window, the source spectrum, the spreading and Q factors, the
    %   FFTs (MATLAB fft, not FORK), the Mavroeidis and Papageorgiou pulse, the summed series, the husid, the response spectrum
    %   and the Fourier amplitudes. What it keeps in single precision, as scalar or subfault-count arrays, because the INTEGER
    %   sample counts and delays must equal the Fortran ones: the params reading, the geometry, the arrival times and durations,
    %   the corner frequencies and moments, the counts ifix(dur/dt) and ifix(freq/df). The random sequence is the exact one
    %   (smsim.Rng).
    %   Tolerances (the maxima measured over the 74 variants are in the property comment and the report):
    %   integer tokens and every non-numeric token equal; acceleration and husid series within SERIES_TOL of the series
    %   peak; every other real token within REL_TOL relative to the Fortran value (the files print 4 to 5 significant digits,
    %   so one unit of the last printed digit is 1e-4 to 1e-3 relative).
    properties (Constant)
        SERIES_TOL = 2.0e-4    % of the series peak (measured largest: acc 8.2e-5, husid 1.0e-5)
        REL_TOL = 5.0e-4       % relative, summary files (measured largest: hypo_info_dur 1.94e-4, distances_psa 8.4e-5, psa_fs 7.0e-5; h_f0, times, parameters 0)
    end
    methods (Static)
        function [msg, st] = compare_files(label, work, refdir, st, names)
            %COMPARE_FILES  Compare the files of a run with the Fortran files; st is a containers.Map of the largest error per kind.
            msg = '';
            for k = 1:numel(names)
                nm = names{k};
                if ~isfile([work '/' nm]), msg = sprintf('%s: %s not written', label, nm); return, end
                want = TestExsimRef.tokens(TestExsimRef.bytes([refdir '/' nm]), {'For site'});
                got = TestExsimRef.tokens(TestExsimRef.bytes([work '/' nm]), {'For site'});
                kind = regexprep(nm, '^.*_(acc|husid|psa_fs|times)_s\d+\.out$', '$1');
                if strcmp(kind, nm), kind = regexprep(nm, '^.*_(h_f0|hypo_info_dur_75_05|distances_psa|parameters)\.out$', '$1'); end
                if numel(got) ~= numel(want), msg = sprintf('%s/%s: %d lines against %d', label, nm, numel(got), numel(want)); return, end
                peak = 0;
                series = any(strcmp(kind, {'acc', 'husid'}));
                if series
                    for n = 1:numel(want)
                        if numel(want{n}) == 2, v = str2double(want{n}{2}); if ~isnan(v) && ~isinf(v), peak = max(peak, abs(v)); end, end
                    end
                end
                worst = 0;
                for n = 1:numel(want)
                    a = got{n}; b = want{n};
                    if numel(a) ~= numel(b), msg = sprintf('%s/%s line %d: token counts differ', label, nm, n); return, end
                    for c = 1:numel(a)
                        if strcmp(a{c}, b{c}), continue, end
                        fa = str2double(a{c}); fb = str2double(b{c});
                        if isnan(fa) || isnan(fb) || isinf(fa) || isinf(fb) || ~isempty(regexp(b{c}, '^[+-]?\d+$', 'once'))
                            msg = sprintf('%s/%s line %d: %s against %s', label, nm, n, a{c}, b{c}); return
                        end
                        if series && numel(a) == 2 && peak > 0, e = abs(fa - fb) / peak; tol = TestExsimFast.SERIES_TOL;
                        else, e = abs(fa - fb) / max(abs(fb), 1e-300); tol = TestExsimFast.REL_TOL; end
                        worst = max(worst, e);
                        if e > tol, msg = sprintf('%s/%s line %d: %s against %s (%.3g > %.3g)', label, nm, n, a{c}, b{c}, e, tol); return, end
                    end
                end
                if isKey(st, kind), st(kind) = max(st(kind), worst); else, st(kind) = worst; end
            end
        end
        function report(st, what)
            ks = sort(keys(st));
            for i = 1:numel(ks), fprintf('%s: largest error of %s = %.3g\n', what, ks{i}, st(ks{i})); end
        end
        function r = rel(a, b)
            r = max(abs(double(a(:)) - double(b(:))) ./ max(abs(double(b(:))), 1e-300));
        end
    end
    methods (Test)
        function variants_within_tolerance(tc)
            % 74 variants: screen text and set of files equal, integer tokens equal, reals within the tolerances above.
            cases = TestExsimRuns.cases([TestExsimRef.harness() '/exsim_dmb_run.cases']);
            st = containers.Map();
            bad = {};
            variants = [TestExsimRef.ref() '/run_variants'];
            for k = 1:numel(cases)
                label = cases{k};
                work = TestExsimRef.new_work(variants);
                [work, screen, err] = TestExsimRef.run_in_folder(work, [label '.params'], true, [], 'exsim.fast.run_exsim');
                refdir = [TestExsimRef.ref() '/run_fortran/' label];
                want = TestExsimRef.screen_lines(TestExsimRef.text([refdir '/screen.txt'])); want = want(2:end);
                got = TestExsimRef.screen_lines(screen);
                if numel(got) ~= numel(want) || ~all(cellfun(@strcmp, got(:), want(:)))
                    bad{end+1} = sprintf('%s: screen text differs', label); continue %#ok<AGROW>
                end
                if strncmp(label, 'stop_', 5) ~= (~isempty(err) && startsWith(err.identifier, 'smsim:FortranStop'))
                    bad{end+1} = sprintf('%s: end of the run differs', label); continue %#ok<AGROW>
                end
                d = dir([refdir '/run_*']);
                d2 = dir([work '/run_*']);
                if ~isequal(sort({d.name}), sort({d2.name})), bad{end+1} = sprintf('%s: files written differ', label); continue, end %#ok<AGROW>
                [m, st] = TestExsimFast.compare_files(label, work, refdir, st, {d.name});
                if ~isempty(m), bad{end+1} = m; end %#ok<AGROW>
                try, rmdir(work, 's'); catch, end %#ok<NOCOMMA>
            end
            TestExsimFast.report(st, 'variants');
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function extreme_cases_same_text_and_end_of_run(tc)
            % Absurd inputs: the answer is meaningless, so only the text is compared: the same screen output, files written, end
            % of the run, and for every file the same numbers of lines and tokens with NaN, Infinity and *** in the same places
            % in the files that do not depend on the random series (h_f0, hypo_info_dur_75_05, times, parameters).
            skips = TestExsimRuns.extreme_skips();
            cases = TestExsimRuns.cases([TestExsimRef.harness() '/extreme/extreme.cases']);
            variants = [TestExsimRef.ref() '/extreme_variants'];
            bad = {}; nran = 0;
            for k = 1:numel(cases)
                label = cases{k};
                if isKey(skips, label), continue, end
                ref = [TestExsimRef.ref() '/extreme_fortran/' label];
                if strcmp(strtrim(TestExsimRef.text([ref '/status.txt'])), 'timeout'), continue, end
                work = TestExsimRef.new_work(variants, @(n) ~endsWith(n, '.params') || strcmp(n, [label '.params']));
                d0 = dir(work); inputs = {d0(~[d0.isdir]).name};
                [work, screen, err] = TestExsimRef.run_in_folder(work, [label '.params'], false, [], 'exsim.fast.run_exsim');
                nran = nran + 1;
                want = TestExsimRef.screen_lines(TestExsimRef.text([ref '/screen.txt']), true); want = want(2:end);
                got = TestExsimRef.screen_lines(screen);
                if numel(got) ~= numel(want) || ~all(cellfun(@strcmp, got(:), want(:)))
                    bad{end+1} = sprintf('%s: screen text differs', label); continue %#ok<AGROW>
                end
                txt = TestExsimRef.text([ref '/screen.txt']);
                rt = ~isempty(regexp(txt, '(^|\n)(At line \d+ of file|Fortran runtime error|Program received signal)', 'once'));
                if rt && isempty(err), bad{end+1} = sprintf('%s: Fortran run-time error, MATLAB ran on', label); continue, end %#ok<AGROW>
                refnames = sort(setdiff(TestExsimRef.ref_names(ref), {'screen.txt', 'status.txt', 'chk.txt'}));
                d2 = dir(work); gotnames = sort(setdiff({d2(~[d2.isdir]).name}, inputs));
                if ~isequal(refnames, gotnames), bad{end+1} = sprintf('%s: files written differ', label); continue, end %#ok<AGROW>
                for q = 1:numel(refnames)
                    w = TestExsimRef.tokens(TestExsimRef.bytes([ref '/' refnames{q}]), {'For site'});
                    g = TestExsimRef.tokens(TestExsimRef.bytes([work '/' refnames{q}]), {'For site'});
                    if numel(w) ~= numel(g) || ~isequal(cellfun(@numel, w), cellfun(@numel, g))
                        bad{end+1} = sprintf('%s/%s: lines or token counts differ', label, refnames{q}); break %#ok<AGROW>
                    end
                    if any(contains(refnames{q}, {'h_f0', 'hypo_info', 'times', 'parameters'})) && ~any(strcmp(label, {'papa_gama_zero', 'rho_huge', 'partition_huge'}))   % double precision does not overflow where single does (NaN in Fortran, a finite number here)
                        for n = 1:numel(w)
                            for c = 1:numel(w{n})
                                x = w{n}{c}; y = g{n}{c};
                                nonfin = @(s) any(strcmp(s, {'NaN', 'Infinity', '-Infinity'})) || contains(s, '*');
                                if nonfin(x) ~= nonfin(y), bad{end+1} = sprintf('%s/%s line %d: %s against %s', label, refnames{q}, n, y, x); break, end %#ok<AGROW>
                            end
                        end
                    end
                end
                try, rmdir(work, 's'); catch, end %#ok<NOCOMMA>
            end
            fprintf('extreme cases run with the fast path: %d, text mismatches: %d\n', nran, numel(bad));
            tc.verifyEmpty(bad, strjoin(bad(1:min(end, 30)), newline));
        end

        function source_spectra_and_pieces_within_tolerance(tc)
            % exsim.fast.source_spectra (and q_func, amplf, buttrlcf) against the 16 source reference files.
            labels = TestExsimSource.labels();
            worst = 0; worstq = 0; bad = {};
            for q = 1:numel(labels)
                label = labels{q};
                p = TestExsimSource.params(label);
                gsprd = exsim.gsprd_f_params(p);
                const = exsim.fast.source_const(p);
                r = TestExsimSource.load(label);
                keys = cellfun(@(x) strjoin(x(1:3), ','), r.SS, 'UniformOutput', false);
                [uk, ~, ic] = unique(keys, 'stable');
                for c = 1:numel(uk)
                    rows = r.SS(ic == c);
                    a = zeros(numel(rows), 8);
                    for k = 1:numel(rows), a(k, :) = double(TestExsimRef.arr(rows{k}(4:11))'); end
                    got = exsim.fast.source_spectra(a(:, 1), a(1, 2), const, a(1, 3), a(1, 4), a(1, 5), p, gsprd, a(1, 6), a(1, 7));
                    ref = a(:, 8);
                    if ~isequal(isnan(got), isnan(ref)) || ~isequal(isinf(got), isinf(ref))
                        bad{end+1} = sprintf('%s %s: NaN or Inf pattern', label, uk{c}); continue %#ok<AGROW>
                    end
                    ok = isfinite(ref) & ref ~= 0;
                    if any(ok), worst = max(worst, TestExsimFast.rel(got(ok), ref(ok))); end
                end
                for k = 1:numel(r.AMPS)
                    t = r.AMPS{k}; ff = double(TestExsimRef.tok(t{1}));
                    e = [abs(exsim.fast.amplf(ff, p.freq_crustal_amps, p.amp_crustal_amps, p.n_crustal_amps) - double(TestExsimRef.tok(t{2}))) / double(TestExsimRef.tok(t{2})), ...
                        abs(exsim.fast.amplf(ff, p.freq_site_amps, p.amp_site_amps, p.n_site_amps) - double(TestExsimRef.tok(t{3}))) / double(TestExsimRef.tok(t{3})), ...
                        TestExsimFast.rel(exsim.fast.q_func_params(ff, p), double(TestExsimRef.tok(t{4})))];
                    bz = double(TestExsimRef.tok(t{5}));
                    if bz ~= 0, e(end+1) = TestExsimFast.rel(exsim.fast.buttrlcf(ff, p.flocut, fix(p.nslope / 2)), bz); end %#ok<AGROW>
                    worstq = max([worstq, e(~isnan(e))]);
                end
            end
            fprintf('fast source_spectra: largest relative difference %.3g; amplf, q_func, buttrlcf: %.3g\n', worst, worstq);
            tc.verifyEmpty(bad, strjoin(bad, newline));
            tc.verifyLessThan(worst, 1e-5);
            tc.verifyLessThan(worstq, 1e-5);
        end

        function windows_pulse_and_series_within_tolerance(tc)
            % exsim.fast.window, wind2, mavropapa, computefaccn, computeresponse, acc2v, computestochasticwave against ts_units.txt.
            V = TestExsimRef.read_values([TestExsimRef.ref() '/ts_units.txt']);
            g = @(nm) double(TestExsimRef.arr(V.(nm){1}));
            maxes = struct();
            % windows
            e = 0;
            for ic = 1:4
                want = g(sprintf('window%d', ic)); n = numel(want);
                ns = {[1 50 5], [1 333 16], [1 1001 100], [3 120 7]}; a = ns{ic};
                e = max(e, max(abs(exsim.fast.window((1:n)' - 2, a(1), a(2), a(3)) - want)));
                tws = {[9.6 0.2 0.2], [1.7 0.3 0.1], [33.3 0.2 0.2]};
                for k = 1:3
                    w = g(sprintf('wind2_%d_%d', ic, k)); t = tws{k};
                    e = max(e, max(abs(exsim.fast.wind2((1:numel(w))' - 2, a(1), a(2), a(3), t(1), t(2), t(3)) - w)));
                end
            end
            maxes.window = e;
            % mavropapa
            e = 0;
            for ic = 1:3
                x = g(sprintf('papa_in%d', ic)); pr = double(TestExsimRef.arr(V.(sprintf('papa_pars%d', ic)){1}));
                want = g(sprintf('papa_out%d', ic));
                out = exsim.fast.mavropapa(x, numel(x), pr(3), pr(4), pr(5), pr(2), pr(6), pr(1));
                e = max(e, max(abs(out - want)) / max(abs(want)));
            end
            maxes.mavropapa_of_peak = e;
            % computefaccn and computeresponse
            e = 0; er = 0;
            for ic = 1:4
                x = g(sprintf('faccn_in%d', ic)); dt = g(sprintf('faccn_dt%d', ic)); fr = g(sprintf('faccn_freq%d', ic)); want = g(sprintf('faccn_fa%d', ic));
                got = exsim.fast.computefaccn(x, numel(x), dt, numel(fr), fr);
                ok = want > 0;
                if ~isequal(got == -9.999, want == single(-9.999)), tc.verifyFail('faccn flag bins differ'); end
                if any(ok), e = max(e, TestExsimFast.rel(got(ok), want(ok))); end
            end
            for ic = 1:3
                x = g(sprintf('resp_in%d', ic)); pr = double(TestExsimRef.arr(V.(sprintf('resp_pars%d', ic)){1}));
                fr = g(sprintf('resp_freq%d', ic));
                [got, xo] = exsim.fast.computeresponse(x, pr(1), pr(2), pr(3), numel(fr), fr);
                tc.verifyEqual(double(single(xo)), g(sprintf('resp_out%d', ic)));
                er = max(er, TestExsimFast.rel(got, g(sprintf('resp_psa%d', ic))));
            end
            maxes.computefaccn = e; maxes.computeresponse = er;
            % acc2v
            x = g('acc_in');
            v = exsim.fast.acc2v(x, 0.01);
            maxes.acc2v_of_peak = max(abs(v - g('acc2v_vel1'))) / max(abs(g('acc2v_vel1')));
            fn = fieldnames(maxes);
            for k = 1:numel(fn), fprintf('fast %s: largest difference %.3g\n', fn{k}, maxes.(fn{k})); end
            tc.verifyLessThan(maxes.window, 1e-5);
            tc.verifyLessThan(maxes.mavropapa_of_peak, 1e-5);
            tc.verifyLessThan(maxes.computefaccn, 1e-4);
            tc.verifyLessThan(maxes.computeresponse, 1e-4);
            tc.verifyLessThan(maxes.acc2v_of_peak, 1e-5);
        end

        function stochastic_wave_within_tolerance(tc)
            % exsim.fast.computestochasticwave against sw_* of ts_units.txt with the same gasdev sequence.
            V = TestExsimRef.read_values([TestExsimRef.ref() '/ts_units.txt']);
            worst = 0;
            for ic = 1:8
                pars = double(TestExsimRef.arr(V.(sprintf('sw_pars%d', ic)){1}));
                ip = cellfun(@str2double, V.(sprintf('sw_ipars%d', ic)){1});
                p = struct('rho', single(pars(1)), 'beta', single(pars(2)), 'prtitn', single(pars(3)), 'rtp', single(pars(4)), 'fs', single(pars(5)), ...
                    'fmax', single(pars(6)), 'akappa', single(pars(7)), 'taper', single(pars(8)), 'dt', single(pars(9)), 'totalMoment', single(pars(10)), ...
                    'pi', single(pars(16)), 'iwind', ip(1), 'nsubs', ip(3));
                amp = double(TestExsimRef.arr(V.(sprintf('sw_amp%d', ic)){1}));
                rng = smsim.Rng(-309 - ic);
                [s, hij] = exsim.fast.computestochasticwave(p, rng, ip(4), pars(11), pars(12), pars(13), pars(14), pars(15), ip(2), ip(6), @(f, d, c, sf, m, f0, c4, fc4) amp);
                want = double(TestExsimRef.arr(V.(sprintf('sw_seism%d', ic)){1}));
                h = double(TestExsimRef.arr(V.(sprintf('sw_hij%d', ic)){1}));
                tc.verifyLessThan(abs(hij - h(1)) / h(1), 1e-5);
                worst = max(worst, max(abs(s - want)) / max(abs(want)));
            end
            fprintf('fast computestochasticwave: largest difference %.3g of the series peak\n', worst);
            tc.verifyLessThan(worst, 1e-5);
        end

        function more_than_999_sites_fast(tc)
            % The fast path writes the same file names and site fields for more than 999 sites.
            n = 1005; sites = cell(n, 1);
            for k = 0:n - 1, sites{k + 1} = sprintf('%d %g', 10 + mod(k, 10), 45 + 0.5 * mod(k, 7)); end
            stem = 'sites_1005';
            work = TestExsimRef.new_work(TestExsimLimits.variants(), @(nm) ~endsWith(nm, '.params'));
            fid = fopen([work '/' stem '.params'], 'w'); fwrite(fid, TestExsimLimits.small_text(stem, sites), 'char'); fclose(fid);
            [work, ~, err] = TestExsimRef.run_in_folder(work, [stem '.params'], true, [], 'exsim.fast.run_exsim');
            tc.assertEmpty(err);
            for kind = {'times', 'acc', 'husid', 'psa_fs'}
                tc.verifyTrue(isfile(sprintf('%s/%s_%s_s1000.out', work, stem, kind{1})));
                tc.verifyTrue(isfile(sprintf('%s/%s_%s_s1005.out', work, stem, kind{1})));
            end
        end
    end
end
