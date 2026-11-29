classdef TestExsimSource < matlab.unittest.TestCase
    %TESTEXSIMSOURCE  exsim.source_spectra, exsim.source_const and the pieces it calls (amplf, q_func, buttrlcf, gsprd) against
    %   exsim_dmb.for. Port of test_exsim_source.py.
    %   Reference: reference/data/exsim/source/<label>_source.txt, written by reference/harness/exsim/test_exsim_source.for
    %   (run_exsim_source.sh) for params variants that switch each diminution, filter, Q, spreading and amplification
    %   branch. The driver reads the params file with the original getInputParameters and getAmps, sets the COMMON values as
    %   the main program does and calls sourceSpectra on a grid of frequencies, distances, corner frequencies and scaling
    %   values. Every value must equal the Fortran value (0 ulp), NaN and Infinity in the same places.
    methods (Static)
        function l = labels()
            d = dir([TestExsimRef.ref() '/source/*_source.txt']);
            l = sort(cellfun(@(s) s(1:end - numel('_source.txt')), {d.name}, 'UniformOutput', false));
        end
        function r = load(label)
            r = struct('CONST', {{}}, 'GA', {{}}, 'SS', {{}}, 'AMPS', {{}});
            ln = TestExsimRef.words([TestExsimRef.ref() '/source/' label '_source.txt']);
            for k = 1:numel(ln)
                t = regexp(strtrim(ln{k}), '\s+', 'split');
                if isempty(t{1}), continue, end
                r.(t{1}){end+1} = t(2:end);
            end
        end
        function p = params(label)
            v = [TestExsimRef.ref() '/variants'];
            p = exsim.read_params([v '/' label '.params'], v);
        end
    end
    methods (Test)
        function all_variants_present(tc)
            labels = TestExsimSource.labels();
            tc.verifyEqual(numel(labels), 16);
            need = {'base', 'kappa_zero_fmax', 'kappa_and_fmax', 'kappa_dkappa', 'no_diminution', 'lowcut_none', 'lowcut_4', ...
                'q_two_corners', 'q_equal_transition', 'amps_site3', 'amps_crustal_one', 'gsprd_one_seg', 'gsprd_mag_dep', ...
                'amps_name_30_chars'};
            tc.verifyTrue(all(ismember(need, labels)));
        end

        function const_and_gsprd(tc)
            bad = {};
            for q = 1:numel(TestExsimSource.labels())
                label = TestExsimSource.labels(); label = label{q};
                p = TestExsimSource.params(label);
                r = TestExsimSource.load(label);
                if exsim.source_const(p) ~= TestExsimRef.tok(r.CONST{1}{1})
                    bad{end+1} = sprintf('%s: source_const', label); %#ok<AGROW>
                end
                g = exsim.gsprd_f_params(p);
                for k = 1:numel(r.GA)
                    if exsim.gsprd(g, TestExsimRef.tok(r.GA{k}{2})) ~= TestExsimRef.tok(r.GA{k}{3})
                        bad{end+1} = sprintf('%s: gsprd at %s', label, r.GA{k}{2}); %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function source_spectra(tc)
            % 4 x 2 x 2 groups of 71 frequencies per variant; scalar and array calls agree.
            bad = {};
            labels = TestExsimSource.labels();
            for q = 1:numel(labels)
                label = labels{q};
                p = TestExsimSource.params(label);
                gsprd = exsim.gsprd_f_params(p);
                const = exsim.source_const(p);
                r = TestExsimSource.load(label);
                ss = r.SS;
                if numel(ss) ~= 4 * 2 * 2 * 71
                    bad{end+1} = sprintf('%s: %d SS rows', label, numel(ss)); %#ok<AGROW>
                    continue
                end
                keys = cellfun(@(x) strjoin(x(1:3), ','), ss, 'UniformOutput', false);
                [uk, ~, ic] = unique(keys, 'stable');
                for c = 1:numel(uk)
                    rows = ss(ic == c);
                    a = zeros(numel(rows), 8, 'single');
                    for k = 1:numel(rows), a(k, :) = TestExsimRef.arr(rows{k}(4:11))'; end
                    fs = a(:, 1); ref = a(:, 8);
                    got = exsim.source_spectra(fs, a(1, 2), const, a(1, 3), a(1, 4), a(1, 5), p, gsprd, a(1, 6), a(1, 7));
                    if ~isa(got, 'single') || ~isequal(size(got), size(ref))
                        bad{end+1} = sprintf('%s %s: class or shape', label, uk{c}); %#ok<AGROW>
                        continue
                    end
                    ok = ~(isnan(got) | isinf(got));
                    if ~isequal(isnan(got), isnan(ref)) || ~isequal(isinf(got), isinf(ref)) || ~isequal(got(ok), ref(ok))
                        bad{end+1} = sprintf('%s %s: values differ', label, uk{c}); %#ok<AGROW>
                        continue
                    end
                    g8 = exsim.source_spectra(fs(8), a(1, 2), const, a(1, 3), a(1, 4), a(1, 5), p, gsprd, a(1, 6), a(1, 7));
                    if ~(g8 == got(8) || isnan(got(8)))
                        bad{end+1} = sprintf('%s %s: scalar call differs', label, uk{c}); %#ok<AGROW>
                    end
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function amplification_q_and_filter_pieces(tc)
            bad = {};
            labels = TestExsimSource.labels();
            for q = 1:numel(labels)
                label = labels{q};
                p = TestExsimSource.params(label);
                r = TestExsimSource.load(label);
                for k = 1:numel(r.AMPS)
                    t = r.AMPS{k};
                    ff = TestExsimRef.tok(t{1});
                    ok = exsim.amplf(ff, p.freq_crustal_amps, p.amp_crustal_amps, p.n_crustal_amps) == TestExsimRef.tok(t{2}) ...
                        && exsim.amplf(ff, p.freq_site_amps, p.amp_site_amps, p.n_site_amps) == TestExsimRef.tok(t{3}) ...
                        && TestRef.ulps(exsim.q_func_params(ff, p), TestExsimRef.tok(t{4})) == 0 ...
                        && exsim.buttrlcf(ff, p.flocut, fix(p.nslope / 2)) == TestExsimRef.tok(t{5});
                    if ~ok, bad{end+1} = sprintf('%s: f = %s', label, t{1}); end %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function defaults_come_from_params(tc)
            % c4taper and fc4taper default to the COMMON values stored in the parameter struct.
            p = TestExsimSource.params('base');
            gsprd = exsim.gsprd_f_params(p);
            const = exsim.source_const(p);
            fs = single([0.0 0.5 2.0 9.0]');
            a = exsim.source_spectra(fs, 30.0, const, 0.37, 1e24, 1.0, p, gsprd, 12.0, 0.15);
            p.c4taper = single(12.0); p.fc4taper = single(0.15);
            b = exsim.source_spectra(fs, 30.0, const, 0.37, 1e24, 1.0, p, gsprd);
            tc.verifyEqual(a, b);
            tc.verifyEqual(a(1), single(0));   % no energy at f = 0
        end
    end
end
