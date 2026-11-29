classdef TestExsimRuns < matlab.unittest.TestCase
    %TESTEXSIMRUNS  The whole EXSIM_DMB program (examples/exsim_dmb.m, exsim.run_exsim) against the original Fortran.
    %   Port of test_exsim_dmb_runs.py, test_exsim_dmb_stages.py, test_exsim_runcheck.py and test_exsim_extreme.py.
    %   reference/harness/exsim/build_exsim_dmb.sh compiled exsim_dmb.for with gfortran and ran it on the 74 variants of
    %   make_exsim_dmb_cases.py (reference/data/exsim/run_fortran/<label>/): site coordinates, hypocentre, slip weight,
    %   rise time, dynamic corner frequency, scale factor, window, analytical pulse, kappa and fmax, averaging, output,
    %   Q, spreading, duration, Wells and Coppersmith, amplification files, low-cut filter, run lengths and the STOP
    %   cases. Each variant is run here on the same params file. The screen text and every output file are compared with
    %   the Fortran ones token by token apart from the elapsed-time lines, with no tolerance: every token must be
    %   equal (the program computes in single precision in the Fortran order and calls the C-runtime functions).
    %   The instrumented Fortran runs (stages.txt) are compared stage by stage, bit for bit. The extreme cases
    %   (extreme_variants and extreme_fortran, 284 absurd or degenerate inputs, 25 of them skipped for undefined
    %   behaviour of the Fortran, with the reason) must give the same text, files and end of the run.
    properties (Constant)
        STAGE_LABELS = {'base', 'papa_on', 'scale_1', 'scale_3', 'wind_box', 'dyn_off', 'rise_1', 'hypo_fixed', ...
            'slip_random', 'lowfreq_avg1', 'lowfreq_avg2', 'sites_flag3_move'}
    end
    methods (Static)
        function c = cases(file)
            t = TestExsimRef.words(file);
            c = t(~cellfun(@(s) isempty(strtrim(s)), t));
            c = cellfun(@strtrim, c, 'UniformOutput', false);
        end
        function msg = compare_dir(label, work, refdir, inputs)
            %COMPARE_DIR  The files written by the run against those of the Fortran run (run_* files or all but the logs).
            msg = '';
            if nargin < 4
                d = dir([refdir '/run_*']);
                refnames = sort({d.name});
                d2 = dir([work '/run_*']);
                gotnames = sort({d2.name});
            else
                refnames = sort(setdiff(TestExsimRef.ref_names(refdir), {'screen.txt', 'status.txt', 'chk.txt'}));
                d2 = dir(work);
                gotnames = sort(setdiff({d2(~[d2.isdir]).name}, inputs));
            end
            if ~isequal(gotnames, refnames)
                msg = sprintf('%s: files written: MATLAB {%s}, Fortran {%s}', label, strjoin(gotnames, ' '), strjoin(refnames, ' '));
                return
            end
            for k = 1:numel(refnames)
                want = TestExsimRef.tokens(TestExsimRef.bytes([refdir '/' refnames{k}]), {'For site'});
                got = TestExsimRef.tokens(TestExsimRef.bytes([work '/' refnames{k}]), {'For site'});
                m = TestExsimRef.compare_tokens(got, want, [label '/' refnames{k}]);
                if ~isempty(m), msg = m; return, end
            end
        end
    end
    methods (Test)
        function variants_match_fortran(tc)
            % 74 variants: screen output, files written and every token of every file, and the stop cases.
            cases = TestExsimRuns.cases([TestExsimRef.harness() '/exsim_dmb_run.cases']);
            tc.assertEqual(numel(cases), 74);
            bad = {};
            variants = [TestExsimRef.ref() '/run_variants'];
            for k = 1:numel(cases)
                label = cases{k};
                work = TestExsimRef.new_work(variants);
                [work, screen, err] = TestExsimRef.run_in_folder(work, [label '.params'], true);
                refdir = [TestExsimRef.ref() '/run_fortran/' label];
                want = TestExsimRef.screen_lines(TestExsimRef.text([refdir '/screen.txt']));
                want = want(2:end);   % the first line is the prompt
                got = TestExsimRef.screen_lines(screen);
                if ~same_lines_(got, want)
                    bad{end+1} = sprintf('%s: screen text differs (%s)', label, first_diff_(got, want)); %#ok<AGROW>
                    continue
                end
                if strncmp(label, 'stop_', 5)
                    if isempty(err) || ~startsWith(err.identifier, 'smsim:FortranStop')
                        bad{end+1} = sprintf('%s: expected a Fortran stop, got %s', label, err_text_(err)); %#ok<AGROW>
                        continue
                    end
                elseif ~isempty(err)
                    bad{end+1} = sprintf('%s: run ended with %s', label, err_text_(err)); %#ok<AGROW>
                    continue
                end
                m = TestExsimRuns.compare_dir(label, work, refdir);
                if ~isempty(m), bad{end+1} = m; end %#ok<AGROW>
                try, rmdir(work, 's'); catch, end %#ok<NOCOMMA>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function stages_match_fortran_bit_for_bit(tc)
            % twelve instrumented Fortran runs: every stage dump equals the MATLAB value (single, NaN equals NaN).
            variants = [TestExsimRef.ref() '/run_variants'];
            bad = {};
            for q = 1:numel(TestExsimRuns.STAGE_LABELS)
                label = TestExsimRuns.STAGE_LABELS{q};
                work = TestExsimRef.new_work(variants);
                st = exsim.Stages();
                [work, ~, err] = TestExsimRef.run_in_folder(work, [label '.params'], true, st);
                if ~isempty(err), bad{end+1} = sprintf('%s: run ended with %s', label, err_text_(err)); continue, end %#ok<AGROW>
                ln = TestExsimRef.words([TestExsimRef.ref() '/run_fortran/' label '/stages.txt']);
                % MATLAB rows by tag
                tags = cellfun(@(r) r{1}, st.rows, 'UniformOutput', false);
                used = containers.Map('KeyType', 'char', 'ValueType', 'double');
                for k = 1:numel(ln)
                    t = regexp(strtrim(ln{k}), '\s+', 'split');
                    if isempty(t{1}), continue, end
                    tag = t{1};
                    idx = find(strcmp(tags, tag));
                    if isKey(used, tag), n = used(tag) + 1; else, n = 1; end
                    used(tag) = n;
                    if n > numel(idx)
                        bad{end+1} = sprintf('%s: stage %s occurs %d times in Fortran, %d in MATLAB', label, tag, n, numel(idx)); %#ok<AGROW>
                        break
                    end
                    row = st.rows{idx(n)};
                    vals = [];
                    for c = 2:numel(row), vals = [vals; double(row{c}(:))]; end %#ok<AGROW>
                    want = zeros(numel(t) - 1, 1);
                    for c = 2:numel(t)
                        if any(t{c} == '.') || any(t{c} == 'E')
                            want(c - 1) = double(TestExsimRef.tok(t{c}));
                        else
                            want(c - 1) = str2double(t{c});
                        end
                    end
                    if numel(vals) ~= numel(want)
                        bad{end+1} = sprintf('%s: stage %s #%d has %d values in MATLAB, %d in Fortran', label, tag, n, numel(vals), numel(want)); %#ok<AGROW>
                        break
                    end
                    a = single(vals); b = single(want);
                    if ~isequaln(a, b)
                        j = find(~((a == b) | (isnan(a) & isnan(b))), 1);
                        bad{end+1} = sprintf('%s: stage %s #%d differs at value %d: MATLAB %.9g, Fortran %.9g', label, tag, n, j, a(j), b(j)); %#ok<AGROW>
                        break
                    end
                end
                try, rmdir(work, 's'); catch, end %#ok<NOCOMMA>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function extreme_cases_match_fortran(tc)
            % 284 absurd or degenerate inputs: the same screen text, files and end of the run as the Fortran.
            skips = TestExsimRuns.extreme_skips();
            cases = TestExsimRuns.cases([TestExsimRef.harness() '/extreme/extreme.cases']);
            variants = [TestExsimRef.ref() '/extreme_variants'];
            bad = {};
            nran = 0; nskip = 0;
            for k = 1:numel(cases)
                label = cases{k};
                ref = [TestExsimRef.ref() '/extreme_fortran/' label];
                if isKey(skips, label)
                    chk = strtrim(TestExsimRef.text([ref '/chk.txt']));
                    if strcmp(chk, 'same')
                        bad{end+1} = sprintf('%s is skipped but its chk run is clean', label); %#ok<AGROW>
                    end
                    nskip = nskip + 1;
                    continue
                end
                if strcmp(strtrim(TestExsimRef.text([ref '/status.txt'])), 'timeout')
                    bad{end+1} = sprintf('%s: the Fortran run timed out', label); %#ok<AGROW>
                    continue
                end
                work = TestExsimRef.new_work(variants, @(n) ~endsWith(n, '.params') || strcmp(n, [label '.params']));
                d = dir(work);
                inputs = {d(~[d.isdir]).name};
                [work, screen, err] = TestExsimRef.run_in_folder(work, [label '.params'], false);
                nran = nran + 1;
                want = TestExsimRef.screen_lines(TestExsimRef.text([ref '/screen.txt']), true);
                want = want(2:end);
                got = TestExsimRef.screen_lines(screen);
                if ~same_lines_(got, want)
                    bad{end+1} = sprintf('%s: screen text differs (%s)', label, first_diff_(got, want)); %#ok<AGROW>
                    continue
                end
                txt = TestExsimRef.text([ref '/screen.txt']);
                rt = ~isempty(regexp(txt, '(^|\n)(At line \d+ of file|Fortran runtime error|Program received signal)', 'once'));
                if rt && isempty(err)
                    bad{end+1} = sprintf('%s: Fortran stopped with a run-time error, MATLAB ran to the end', label); %#ok<AGROW>
                    continue
                end
                m = TestExsimRuns.compare_dir(label, work, ref, inputs);
                if ~isempty(m), bad{end+1} = m; end %#ok<AGROW>
                try, rmdir(work, 's'); catch, end %#ok<NOCOMMA>
            end
            fprintf('extreme cases run: %d, skipped for undefined Fortran behaviour: %d\n', nran, nskip);
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end
    end
    methods (Test)
        function run_check_matches_gfortran_build(tc)
            % Boore's sample run (run_check: 207 subfaults, 65536-sample series, 100 frequencies, 2 sites, 2 hypocentres, 5
            % simulations) against the gfortran build of the original (reference/data/exsim/run_check_gfortran, written by the
            % same build as the variants): whole files token by token with no tolerance.
            work = TestExsimRuns.run_check_work();
            d = dir([TestExsimRef.ref() '/run_check_gfortran/Sites_*']);
            tc.assertNotEmpty(d);
            bad = {};
            for k = 1:numel(d)
                want = TestExsimRef.tokens(TestExsimRef.bytes([d(k).folder '/' d(k).name]), {'For site'});
                got = TestExsimRef.tokens(TestExsimRef.bytes([work '/' d(k).name]), {'For site'});
                m = TestExsimRef.compare_tokens(got, want, d(k).name);
                if ~isempty(m), bad{end+1} = m; end %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function run_check_agrees_with_boore_numerically(tc)
            % Boore's own output files were written by a different compiler, whose single results differ in the last digits
            % and in list-directed spacing, and whose rounding changes some sample shifts, so that averages over simulations
            % differ in the third digit. The comparison is numeric: integer tokens equal, real tokens within a relative 1.3e-2
            % (Python measured 1.24e-2, in a PSA average), series samples within 5e-5 of the series peak (Python measured
            % 4.04e-5). The token counts of every line must be the same.
            work = TestExsimRuns.run_check_work();
            boore = [TestExsimRef.exsim_dir() '/run_check'];
            d = dir([boore '/Sites_*']);
            tc.assertNotEmpty(d);
            bad = {};
            for k = 1:numel(d)
                want = TestExsimRef.tokens(TestExsimRef.bytes([boore '/' d(k).name]), {'For site'});
                got = TestExsimRef.tokens(TestExsimRef.bytes([work '/' d(k).name]), {'For site'});
                if numel(got) ~= numel(want), bad{end+1} = sprintf('%s: %d lines against %d', d(k).name, numel(got), numel(want)); continue, end %#ok<AGROW>
                peak = 0;
                if contains(d(k).name, '_acc_') || contains(d(k).name, '_husid_')
                    for n = 1:numel(want)
                        if numel(want{n}) == 2, v = str2double(want{n}{2}); if ~isnan(v), peak = max(peak, abs(v)); end, end
                    end
                end
                for n = 1:numel(want)
                    a = got{n}; b = want{n};
                    if numel(a) ~= numel(b), bad{end+1} = sprintf('%s line %d: token counts differ', d(k).name, n); break, end %#ok<AGROW>
                    for q = 1:numel(a)
                        if strcmp(a{q}, b{q}), continue, end
                        fx = str2double(a{q}); fy = str2double(b{q});
                        isint = ~isempty(regexp(a{q}, '^[+-]?\d+$', 'once')) && ~isempty(regexp(b{q}, '^[+-]?\d+$', 'once'));
                        if isnan(fx) || isnan(fy) || isint
                            bad{end+1} = sprintf('%s line %d: %s against %s', d(k).name, n, a{q}, b{q}); break %#ok<AGROW>
                        end
                        if peak > 0 && numel(a) == 2, tol = 5e-5 * peak; else, tol = 1.3e-2 * abs(fy); end
                        if abs(fx - fy) > tol
                            bad{end+1} = sprintf('%s line %d: %s against %s (tolerance %g)', d(k).name, n, a{q}, b{q}, tol); break %#ok<AGROW>
                        end
                    end
                end
            end
            tc.verifyEmpty(bad, strjoin(bad(1:min(end, 10)), newline));
        end

        function program_prompts_for_the_params_file(tc)
            % examples/exsim_dmb.m asks for the name as the Fortran program does (the prompt, a line for a name that does not
            % exist, the prompt again), then gives the Fortran screen text and files of the variant.
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
            work = TestExsimRef.new_work([TestExsimRef.ref() '/run_variants']);
            old = cd(work);
            back = onCleanup(@() cd(old));
            screen = evalc('exsim_dmb('''', ''.'', {''nofile.params'', ''base.params''})');
            clear back
            fclose('all');
            got = TestExsimRef.screen_lines(screen);
            tc.verifyEqual(got(1:3), {' Enter name of input parameter file (Enter = exsim_dmb.params):', ...
                ' ******* FILE nofile.params DOES NOT EXIST *******', ' Enter name of input parameter file (Enter = exsim_dmb.params):'});
            ref = [TestExsimRef.ref() '/run_fortran/base'];
            want = TestExsimRef.screen_lines(TestExsimRef.text([ref '/screen.txt']));
            tc.verifyEqual(got(4:end), want(2:end));
            m = TestExsimRuns.compare_dir('base', work, ref);
            tc.verifyEmpty(m, m);
            % a params file named as an argument that does not exist is a read error
            tc.verifyError(@() evalc('exsim_dmb(''nofile_at_all.params'')'), 'smsim:Records:open');
        end
    end
    methods (Static)
        function work = run_check_work()
            %RUN_CHECK_WORK  Run Boore's run_check once (cached for the test session) and return the folder with the files.
            persistent W
            if isempty(W) || ~isfolder(W)
                src = [TestExsimRef.exsim_dir() '/run_check'];
                names = {'exsim_dmb.params', 'crustal_amps_sample.txt', 'site_amps_sample.txt'};
                W = strrep(tempname(), '\', '/');
                mkdir(W);
                for k = 1:numel(names), copyfile([src '/' names{k}], [W '/' names{k}]); end
                [W, ~, err] = TestExsimRef.run_in_folder(W, 'exsim_dmb.params', true);
                if ~isempty(err), error('TestExsimRuns:run_check', '%s', getReport(err)); end
            end
            work = W;
        end
        function s = extreme_skips()
            %EXTREME_SKIPS  Cases whose Fortran result depends on undefined behaviour (an index out of bounds, an
            %   uninitialised variable): label -> reason. The second build of the original with bounds checking and
            %   uninitialised locals set to NaN (chk.txt) differs from the plain build for each of them.
            s = containers.Map('KeyType', 'char', 'ValueType', 'char');
            s('fault_lat_lon_extreme') = 'latitude 89.9 beyond the 71-entry latitude table of site_coords_in_degrees';
            s('fault_lat_lon_flag1_pole') = 'latitude 90 beyond the 71-entry latitude table';
            s('hypo_at_far_edge') = 'hypocentre at x = L gives i0 = nl+1: t_arrive(i0,j0) read outside the array';
            s('hypo_beyond_fault') = 'hypocentre outside the fault gives i0 > nl';
            s('hypo_negative_large') = 'negative hypocentre position gives i0 < 1';
            s('hypo_n_zero') = 'min_pga and max_pga written without ever being set';
            s('stress_negative') = 'every end time is NaN: imax and jmax never set, t_arrive(imax,jmax) read at index 0';
            s('dur_slope_negative') = 'every end time is NaN: imax and jmax never set';
            s('beta_negative') = 'every end time is NaN: imax and jmax never set';
            s('gsprd_nsegs_zero') = 'zero spreading segments: rlow(1) read from an array of size 0';
            s('vrup_zero') = 'infinite arrival times: INT(Infinity) samples, husid indexed at 0, access violation';
            s('dt_5') = 'dt larger than the record: 0 samples, s(1) written to an array of size 0';
            s('dt_100') = 'dt larger than the record: 0 samples';
            s('dt_1e5') = 'dt larger than the record: 0 samples';
            s('dt_negative') = 'negative dt: negative sample counts';
            s('pad_zero') = 'record shorter than the 5 s of computeResponse: a(n+1) written below index 1';
            s('nfreq_zero') = 'no response frequencies: yintrf reads xin(0)';
            s('nfreq_negative') = 'no response frequencies: yintrf reads xin(0)';
            s('crustal_no_points') = 'crustal table with 0 points: amplf reads afreq(0)';
            s('site_no_points') = 'site table with 0 points: amplf reads afreq(0)';
            s('dur_no_hinges') = 'no path-duration hinges: dur_path_cmp reads rpathdur(0)';
            s('stem_long') = 'output stem of 150 characters: file-name variable of 120 characters indexed to 130';
            s('dt_0.1') = 'response frequency above Nyquist: its Fourier amplitude is not set by the program';
            s('dt_0.5') = 'response frequencies above Nyquist: their Fourier amplitudes are not set';
            s('freq_above_nyquist') = 'response frequencies above Nyquist: not set by the program';
            s('freq_all_above_nyquist') = 'response frequencies above Nyquist: not set by the program';
        end
    end
end

function s = err_text_(err)
if isempty(err), s = 'no error'; else, s = [err.identifier ' ' strtok(err.message, newline)]; end
end

function s = first_diff_(got, want)
n = min(numel(got), numel(want));
for k = 1:n
    if ~strcmp(got{k}, want{k})
        s = sprintf('line %d: MATLAB [%s] Fortran [%s]', k, got{k}, want{k});
        return
    end
end
s = sprintf('%d lines in MATLAB, %d in Fortran', numel(got), numel(want));
end

function tf = same_lines_(a, b)
tf = numel(a) == numel(b) && all(cellfun(@strcmp, a(:), b(:)));
end
