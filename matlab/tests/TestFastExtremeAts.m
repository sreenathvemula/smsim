classdef TestFastExtremeAts < matlab.unittest.TestCase
    %TESTFASTEXTREMEATS  The 158 extreme-input cases of a_ts_drvr against the gfortran build of the original a_ts_drvr.for, as
    %   python/tests/test_extreme_a_ts_drvr.py, for the exact program (examples/a_ts_drvr.m, test exact_a_ts_drvr) and for the fast
    %   program (examples/fast/a_ts_drvr.m, test fast_a_ts_drvr).
    %   The cases (reference/harness/extreme/make_extreme_cases.py, run by build_extreme.sh) are magnitudes from -1 to 10.5,
    %   distances from 0 to 1e5 km, one params file per extreme value of stress, kappa, fmax, Q, geometrical spreading, density,
    %   velocity, site amplification, filters, finite-fault factor, source shape, and every timing, window and seed parameter at its
    %   limits. reference/data/extreme/a_ts_drvr/<case>/ holds the screen output, the exit status and the files of gfortran.
    %   The program must end as Fortran ended (returned, STOP with the same message lines, or the same kind of input error) and
    %   write the same files. Exact program: every token of the summary and smc files equals the Fortran text. The comparison of
    %   the screen messages is word by word on the lines that are not prompts, progress or the banner.
    %   Fast program: the same outcome, the same messages and the same files. Text tokens must be equal. A number may differ by
    %   FAST_RTOL (relative) or 1.5 printed units, and the data of the smc files by FAST_SMC of the file peak. Cases in which
    %   the Fortran series carries an extreme value (the series are not defined, npw2 = 0) are compared up to the "npw2, te" line.
    %   Cases that gfortran did not finish (segmentation fault, time limit) are skipped, as in Python.
    %   Results (2026-11-29): see the verdict in the report that accompanies the tests.
    properties (Constant)
        FAST_RTOL = 2e-3
        FAST_SMC = 2e-3
        % p_hcut_f1_eq_f2: the high-cut filter with equal corner frequencies is a step of the spectrum at one frequency. Fortran
        % evaluates it at a single frequency and the fast code at the double one, so the series differ by 2.7e-3 of the peak
        % (measured, the summary and the smc header peak values) instead of 2e-3. Tolerance of that case: 5e-3.
        WIDE_CASES = {'p_hcut_f1_eq_f2'}
        WIDE_TOL = 5e-3
        TIMING = {'Date:', 'Time Start:', 'Time Stop:', 'Elapsed time', 'Total elapsed time'}
        INPUTS = {'x.ctl', 'screen.txt', 'exit.txt'}
        % Cases that depend on undefined behaviour of gfortran or that it does not finish (assertion: gfortran crashed or timed out)
        SKIPS = {'p_td_dt_0', 'p_td_durf0', 'p_td_durf_small', 'p_wsrc_big'}
        % Fortran allocates an empty series (npw2 = 0): compared up to the "npw2, te" line
        PARTIAL = {'p_stress_0', 'p_stress_neg', 'p_beta_0', 'p_src2_stress0', 'p_fff_huge', 'p_td_dt_neg', 'p_td_durf_neg', ...
            'm_nan', 'm_inf', 'r_nan', 'm_huge_1e30'}
    end
    properties (TestParameter)
        case_name = TestFastExtremeAts.case_names()
    end
    methods (Static)
        function rows = manifest()
            persistent R
            if isempty(R)
                ln = FastRef.splitlines(FastRef.read([FastRef.harness() '/extreme/manifest.tsv']));
                R = struct('name', {}, 'params', {});
                for i = 1:numel(ln)
                    t = strsplit(ln{i}, sprintf('\t'));
                    if strcmp(t{1}, 'a_ts_drvr'), R(end + 1) = struct('name', t{2}, 'params', {strsplit(t{3}, ',')}); end %#ok<AGROW>
                end
            end
            rows = R;
        end
        function c = case_names()
            R = TestFastExtremeAts.manifest();
            c = {R.name};
        end
        function out = fortran(name)
            d = [FastRef.ref() '/extreme/a_ts_drvr/' name];
            R = TestFastExtremeAts.manifest();
            params = R(strcmp({R.name}, name)).params;
            out = struct('exit', str2double(strtrim(FastRef.read([d '/exit.txt']))), 'screen', FastRef.read([d '/screen.txt']), 'files', struct());
            nm = TestRef.ref_names(d);   % a file over 20 MB is stored as .gz or .partN.gz
            for i = 1:numel(nm)
                if ismember(nm{i}, TestFastExtremeAts.INPUTS) || ismember(nm{i}, params), continue, end
                out.files.(matlab.lang.makeValidName(nm{i}, 'Prefix', 'f_')) = struct('name', nm{i}, 'text', FastRef.read([d '/' nm{i}]));
            end
        end
        function [kind, ME, shown, tmp] = run_case(fn, name)
            %RUN_CASE  Stage the case in a new folder, run the program and classify how it ended.
            R = TestFastExtremeAts.manifest();
            params = R(strcmp({R.name}, name)).params;
            tmp = tempname(); mkdir(tmp);
            copyfile([FastRef.ref() '/extreme/a_ts_drvr/' name '/x.ctl'], tmp);
            for k = 1:numel(params), copyfile([FastRef.harness() '/extreme/params/' params{k}], tmp); end
            FastRef.stage_pars(tmp);
            ME = []; shown = '';
            ws = warning('off', 'all'); cw = onCleanup(@() warning(ws)); %#ok<NASGU>   % the programs print no MATLAB warnings: their messages are on the screen
            try
                shown = evalc('fn(fullfile(tmp, ''x.ctl''), tmp);');
            catch ME
                % evalc loses the output printed before an error
            end
            if isempty(ME)
                kind = 'returned';
            elseif strncmp(ME.identifier, 'smsim:FortranStop', 17)
                kind = 'stop';
            elseif contains(ME.identifier, 'eof')
                kind = 'eof';
            else
                kind = 'error';
            end
        end
        function lines = message_lines(text)
            ignore = {'^\*+ SMSIM', '^\**\s*SMSIM,', '^Enter name of control file', '^\+ Patience', 'nu_out, Output file name', ...
                '^amag\s+r\s*=', '^[-+*\d.\s]+$', '^Note: The following floating-point', '^Enter ', '^Compute ', '^amag:', '^dist:', ...
                '^Computing', '^\+ Computing', '^\*+ NOTE \*+', '^This program uses the', '^rms-to-peak factor', '^tl, th, tdiv', ...
                '^Rrup:', '^Patience!', '^Use standard', '^Write pga', '^Enter', '^Computing displacement', '^Computing peak', ...
                '^After call get_params'};
            text = regexprep(text, 'Enter name of control file \(cr = a_ts_drvr\.ctl; ctl_brk to quit\):\s*', '');
            raw = regexp(strrep(text, sprintf('\r'), sprintf('\n')), '\n', 'split');
            lines = cell(1, 0);
            for i = 1:numel(raw)
                s = raw{i};
                if ~isempty(s) && s(1) == '+', s = s(3:end); end
                s = strjoin(strsplit(strtrim(s)), ' ');
                if isempty(s), continue, end
                skip = false;
                for k = 1:numel(ignore)
                    if ~isempty(regexp(s, ignore{k}, 'once')), skip = true; break, end
                end
                if ~skip, lines{end + 1} = s; end %#ok<AGROW>
            end
        end
        function nhead = smc_head_lines(text)
            lines = FastRef.splitlines(text);
            ints = zeros(1, 48);
            for i = 0:5
                for k = 0:7, ints(i * 8 + k + 1) = str2double(lines{12 + i}(10 * k + 1:10 * k + 10)); end
            end
            nhead = 27 + ints(16);
        end
        function t = prep_smc(text)
            %PREP_SMC  The smc text without the date line of the comments and with the data fields separated by blanks.
            lines = FastRef.splitlines(text);
            nhead = TestFastExtremeAts.smc_head_lines(text);
            out = {};
            for i = 1:numel(lines)
                ln = lines{i};
                if strncmp(ln, '|   on ', 7), continue, end
                if i > nhead
                    parts = {};
                    for k = 1:10:numel(ln)
                        f = ln(k:min(numel(ln), k + 9));
                        if ~isempty(strtrim(f)), parts{end + 1} = f; end %#ok<AGROW>
                    end
                    ln = strjoin(parts, ' ');
                end
                out{end + 1} = ln; %#ok<AGROW>
            end
            t = strjoin(out, sprintf('\n'));
        end
        function ok = tokens_equal(x, y, rtol)
            ok = strcmp(x, y);
            if ok || isempty(rtol), return, end
            fx = FastRef.num(x); fy = FastRef.num(y);
            if isnan(fx) || isnan(fy) || ~isfinite(fx) || ~isfinite(fy), return, end
            if ~any(upper(y) == '.' | upper(y) == 'E') && ~any(upper(x) == '.' | upper(x) == 'E'), return, end
            if (fx == 0) ~= (fy == 0) && abs(fy) > 1e-30 && abs(fx) > 1e-30, return, end
            tol = max(rtol * abs(fy), 1.5 * FastRef.ulp(y));
            ok = abs(fx - fy) <= tol;
        end
        function msg = compare_text(got, want, rtol, upto)
            %COMPARE_TEXT  '' if the texts agree line by line and token by token (timing lines left out), else the first difference.
            g = FastRef.keep(got); w = FastRef.keep(want);
            if nargin > 3 && ~isempty(upto)
                kg = find(startsWith(strtrim(g), upto), 1); kw = find(startsWith(strtrim(w), upto), 1);
                if isempty(kw), msg = ['marker line not in the Fortran file: ' upto]; return, end
                if isempty(kg), msg = ['marker line not in the MATLAB file: ' upto]; return, end
                g = g(1:kg); w = w(1:kw);
            end
            msg = '';
            if numel(g) ~= numel(w), msg = sprintf('%d lines in MATLAB, %d in Fortran', numel(g), numel(w)); return, end
            for n = 1:numel(g)
                ta = FastRef.tokens(strrep(g{n}, '=', ' = ')); tb = FastRef.tokens(strrep(w{n}, '=', ' = '));   % a number written right after "=" (pk mtn =-4.3E+1) is a number
                if numel(ta) ~= numel(tb)
                    msg = sprintf('line %d: %d tokens in MATLAB, %d in Fortran\n%s\n%s', n, numel(ta), numel(tb), g{n}, w{n}); return
                end
                for k = 1:numel(ta)
                    if ~TestFastExtremeAts.tokens_equal(ta{k}, tb{k}, rtol)
                        msg = sprintf('line %d token %d: MATLAB %s, Fortran %s\n%s\n%s', n, k, ta{k}, tb{k}, g{n}, w{n}); return
                    end
                end
            end
        end
        function check(tc, fn, name, rtol, smc_tol)
            fo = TestFastExtremeAts.fortran(name);
            if ismember(name, TestFastExtremeAts.SKIPS)
                tc.assumeFail(['gfortran did not finish or crashed: exit ' num2str(fo.exit)]);
            end
            tc.assertTrue(fo.exit == 0 || fo.exit == 2, sprintf('%s: gfortran exit %d (crash or time limit), add the case to SKIPS', name, fo.exit));
            [kind, ME, shown, tmp] = TestFastExtremeAts.run_case(fn, name);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            if ismember(name, TestFastExtremeAts.PARTIAL)
                % Fortran allocates an empty series: what follows the "npw2, te" line is undefined, so only the summary file up to
                % that line is compared (Python does the same)
                tc.assertTrue(exist(fullfile(tmp, 'x.sum'), 'file') == 2, 'no summary file');
                got = FastRef.read(fullfile(tmp, 'x.sum'));
                want = fo.files.(matlab.lang.makeValidName('x.sum', 'Prefix', 'f_')).text;
                msg = TestFastExtremeAts.compare_text(got, want, [], 'npw2, te =');
                tc.verifyEmpty(msg, sprintf('%s/x.sum up to the npw2 line: %s', name, msg));
                tc.assumeFail('npw2 = 0 in Fortran: pga comes from an uninitialised value; the summary up to the npw2 line matches');
                return
            end
            tok = regexp(fo.screen, 'Fortran runtime error: ([^\n]*)', 'tokens', 'once');
            if ~isempty(tok)
                err = strtrim(tok{1});
                if startsWith(err, 'End of file') || startsWith(err, 'Read past ENDFILE'), want = {'eof'};
                elseif startsWith(err, 'Bad'), want = {'error', 'eof'};
                else, tc.assertFail(['Fortran runtime error not classified: ' err]); return
                end
                tc.verifyTrue(ismember(kind, want), sprintf('%s: Fortran runtime error "%s"; MATLAB ended as %s: %s', name, err, kind, TestFastExtremeAts.msg(ME)));
            else
                tc.verifyEqual(fo.exit, 0);
                tc.verifyTrue(ismember(kind, {'returned', 'stop'}), sprintf('%s: Fortran ended normally or with STOP; MATLAB ended as %s: %s', name, kind, TestFastExtremeAts.msg(ME)));
            end
            mp = TestFastExtremeAts.message_lines(shown);
            mf = TestFastExtremeAts.message_lines(fo.screen);
            if strcmp(kind, 'stop')
                extra = TestFastExtremeAts.message_lines(ME.message);
                mp = [mp, extra(~ismember(extra, mp))];
            end
            if ~isempty(tok)
                mf = mf(~cellfun(@(s) startsWith(s, {'At line', 'Fortran runtime error', 'Error termination', 'Backtrace', '#', 'at '}), mf));
            end
            tc.verifyEqual(mp, mf, sprintf('%s: messages differ', name));
            d = dir(tmp);
            got_names = sort({d(~[d.isdir]).name});
            R = TestFastExtremeAts.manifest();
            params = R(strcmp({R.name}, name)).params;
            got_names = got_names(~ismember(got_names, [TestFastExtremeAts.INPUTS params FastRef.list_names([FastRef.ref() '/smsim_inputs/run_ena'])]));
            fn_want = {}; f = fieldnames(fo.files);
            for i = 1:numel(f), fn_want{end + 1} = fo.files.(f{i}).name; end %#ok<AGROW>
            fn_want = sort(fn_want);
            tc.verifyEqual(got_names, fn_want, sprintf('%s: files written differ', name));
            for i = 1:numel(fn_want)
                if ~ismember(fn_want{i}, got_names), continue, end
                g = FastRef.read(fullfile(tmp, fn_want{i}));
                w = fo.files.(matlab.lang.makeValidName(fn_want{i}, 'Prefix', 'f_')).text;
                if endsWith(fn_want{i}, '.smc')
                    msg = TestFastExtremeAts.compare_smc(g, w, smc_tol);
                else
                    msg = TestFastExtremeAts.compare_text(g, w, rtol);
                end
                tc.verifyEmpty(msg, sprintf('%s/%s: %s', name, fn_want{i}, msg));
            end
        end
        function t = strip_date(text)
            %STRIP_DATE  The text without carriage returns and without the date line of the comments.
            t = strrep(text, sprintf('\r'), '');
            n = min(numel(t), 6000);   % the date line is among the comment lines near the top
            t = [regexprep(t(1:n), '\n\|   on [^\n]*', ''), t(n + 1:end)];   % the line and the newline before it
        end
        function msg = compare_smc(g, w, smc_tol)
            msg = '';
            if strcmp(TestFastExtremeAts.strip_date(g), TestFastExtremeAts.strip_date(w)), return, end   % equal text: done
            if isempty(smc_tol)   % exact program: every line and token equal, so find the first difference
                msg = TestFastExtremeAts.compare_text(TestFastExtremeAts.prep_smc(g), TestFastExtremeAts.prep_smc(w), []);
                return
            end
            % fast program: the lines before the data equal as text (numbers to 1e-5), the data within smc_tol of the file peak
            g = TestFastExtremeAts.strip_date(g); w = TestFastExtremeAts.strip_date(w);
            nh = TestFastExtremeAts.smc_head_lines(w) - 1;   % the date line is left out
            [hg, a] = TestFastExtremeAts.split_smc(g, nh);
            [hw, b] = TestFastExtremeAts.split_smc(w, nh);
            msg = TestFastExtremeAts.compare_text(hg, hw, max(1e-5, smc_tol));   % the peak values in the header come from the series
            if ~isempty(msg), return, end
            if numel(a) ~= numel(b) || isempty(b)   % fields that are not numbers (asterisks, NaN): token by token, numbers to smc_tol
                msg = TestFastExtremeAts.compare_text(TestFastExtremeAts.prep_smc(g), TestFastExtremeAts.prep_smc(w), smc_tol);
                return
            end
            pk = max(abs(b));
            if pk > 0 && max(abs(a - b)) / pk > smc_tol, msg = sprintf('data differ by %.3g of the file peak', max(abs(a - b)) / pk); end
        end
        function [head, vals] = split_smc(text, nh)
            %SPLIT_SMC  The first nh lines, and the data values (fixed fields of 10 characters) of the rest. vals is [] if a field is not a number.
            nl = find(text == newline);
            head = text(1:nl(nh));
            data = text(nl(nh) + 1:end);
            data(data == newline) = [];
            vals = sscanf(data, '%10f');
            if numel(vals) * 10 < numel(data) - 9 || any(~isfinite(vals)), vals = []; end
        end
        function m = msg(ME)
            m = '';
            if ~isempty(ME), m = [ME.identifier ' ' ME.message]; end
        end
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([FastRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function exact_a_ts_drvr(tc, case_name)
            TestFastExtremeAts.check(tc, @a_ts_drvr, case_name, [], []);
        end
        function fast_a_ts_drvr(tc, case_name)
            rtol = tc.FAST_RTOL; smc_tol = tc.FAST_SMC;
            if ismember(case_name, tc.WIDE_CASES), rtol = tc.WIDE_TOL; smc_tol = tc.WIDE_TOL; end
            TestFastExtremeAts.check(tc, FastRef.handle('a_ts_drvr'), case_name, rtol, smc_tol);
        end
    end
end
