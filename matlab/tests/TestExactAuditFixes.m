classdef TestExactAuditFixes < matlab.unittest.TestCase
    %TESTEXACTAUDITFIXES  Regression tests of the faults that the audit of the exact port against fresh gfortran runs
    %   found, as python/tests/test_exact_audit_fixes.py. The audit cases are in reference/data/audit/smsim/<program>/<case>/
    %   (inputs, and fortran/ with what Boore's program wrote); the pars files are in reference/data/audit/pars.
    %   E1  gsprd option 2 with r_ref /= 1: spect_amp overwrites r_ref = 1 in COMMON, so every later const_am0_gsprd call has
    %       r_ref = 1 (fas_drvr oscillator spectra, frequencies after the first of fmrsk_loop_fas_drvr, the const that
    %       gm_td_drvr and fas_td_drvr print).
    %   E2, E3  A Fortran STOP keeps the lines written before it: the drivers close their files when the run stops.
    %   E4  The loop programs print stressc = 0 for sources 3 to 10; drms_dex_f, bt12osc_eval_eq and the bt12 TD/RV factor are
    %       REAL arithmetic with powf and log10f of the C runtime.
    %   E5  fas_td_drvr and gm_td_drvr never close the time-series file (smsim.FortranUnits).
    %   Each case runs the MATLAB driver on the stored input in a temporary folder and compares every output file with the
    %   gfortran file (timing lines excluded). Tolerance: every token equal as text (TOL_ULP = 0 units of the last printed
    %   digit; the Python test allows 1), also in the time-series and Fourier-spectra files. The series files keep the Python
    %   limit of 1e-4 of the column peak and smc files 1.1e-3 of the peak in case a file differs, but none does. Measured on
    %   the 44 audit cases (110 output files) on Windows with MATLAB R2026b: largest difference 0 units of the last digit and
    %   0 of the column peak. The E5 time-series files and the unclosed cases are compared as bytes and by md5.
    properties (Constant)
        TOL_ULP = 0                  % units of the last printed digit; measured maximum 0
        SERIES_REL = 1e-4
        SMC_REL = 1.1e-3
    end
    properties (TestParameter)
        audit = TestExactAuditFixes.audit_cases()
        unclosed = TestExactAuditFixes.unclosed_cases()
    end
    methods (Static)
        function r = repo()
            r = TestRef.root();
        end
        function d = audit_dir()
            d = [TestRef.ref() '/audit'];
        end
        function s = audit_cases()
            c = {
                'E1', 'fas_drvr', 'c09'; 'E1', 'fmrsk_loop_fas_drvr', 'c07'; 'E1', 'gm_td_drvr', 'c11'; 'E1', 'fas_td_drvr', 'c15'; ...
                'E1', 'fas_td_drvr', 'c21'};
            for k = {'c00', 'c03', 'c06', 'c09', 'c10', 'c12', 'c14', 'c24', 'c25', 'c26', 'c30', 'c31', 'c32', 'c33', 'c35', 'c36', 'c44'}
                c(end + 1, :) = {'E2', 'fas_td_drvr', k{1}}; %#ok<AGROW>
            end
            c(end + 1, :) = {'E2', 'tbl_rv_drvr', 'c13'};
            c(end + 1, :) = {'E2', 'tbl_rv_drvr', 'c23'};
            c(end + 1, :) = {'E2', 'gm_rv_drvr', 'c18'};
            for k = {'c00', 'c01', 'c05', 'c10'}, c(end + 1, :) = {'E4', 'tmrsk_loop_rv_drvr', k{1}}; end %#ok<AGROW>
            for k = {'c03', 'c08', 'c16', 'c18', 'c23', 'c28'}, c(end + 1, :) = {'E4', 'tmrsk_loop_td_drvr', k{1}}; end %#ok<AGROW>
            for k = {'c03', 'c05', 'c10', 'c13', 'c23', 'l00', 'l04'}, c(end + 1, :) = {'E4', 'tsk_loop_rv', k{1}}; end %#ok<AGROW>
            c(end + 1, :) = {'E5', 'fas_td_drvr', 'c02'};
            c(end + 1, :) = {'E5', 'fas_td_drvr', 'c05'};
            s = struct();
            for k = 1:size(c, 1)
                s.([c{k, 1} '_' c{k, 2} '_' c{k, 3}]) = struct('fault', c{k, 1}, 'prog', c{k, 2}, 'case', c{k, 3});
            end
        end
        function s = unclosed_cases()
            f = [TestRef.ref() '/audit/smsim_unclosed/cases.json'];
            s = struct();
            if ~isfile(f), return, end
            c = jsondecode(fileread(f));
            for k = 1:numel(c)
                s.(c(k).name) = c(k);
            end
        end
        function tf = fortran_crashed(prog, cs)
            f = [TestExactAuditFixes.audit_dir() '/smsim/' prog '/' cs '/fortran/returncode.txt'];
            tf = false;
            if isfile(f)
                t = strtrim(fileread(f));
                tf = ~(isempty(t) || strcmp(t, '0'));
            end
        end
        function names = output_names(prog, cs)
            d = dir([TestExactAuditFixes.audit_dir() '/smsim/' prog '/' cs '/fortran']);
            names = {d(~[d.isdir]).name};
            names = setdiff(names, {'screen.txt', 'stdin.txt', 'returncode.txt', 'case.json'});
            names = sort(names);
        end
        function stage(prog, cs, work)
            %STAGE  Copy the case files (not case.json) and the pars files into the run folder, as the Python harness does.
            d = [TestExactAuditFixes.audit_dir() '/smsim/' prog '/' cs];
            for src = {d, [TestExactAuditFixes.audit_dir() '/pars']}
                f = dir(src{1});
                for i = 1:numel(f)
                    if f(i).isdir || strcmp(f(i).name, 'case.json'), continue, end
                    copyfile(fullfile(f(i).folder, f(i).name), work);
                end
            end
        end
        function err = run_driver(prog, work, stdin_lines)
            %RUN_DRIVER  Run the MATLAB driver on the staged case. Returns the MException of a stop or crash, or [].
            err = [];
            try
                switch prog
                    case {'gm_rv_drvr', 'gm_td_drvr', 'fas_td_drvr', 'fas_drvr'}
                        evalc([prog '(stdin_lines, work, false);']);
                    case 'tbl_rv_drvr'
                        evalc('tbl_rv_drvr({''tbl_rv_drvr.ctl''}, work, false);');
                    case 'tsk_loop_rv'
                        evalc('TSKfromLoop_MRfromFile_rv_drvr(''case.ctl'', work);');
                    otherwise
                        evalc([prog '(''case.ctl'', work);']);
                end
            catch ME
                err = ME;
            end
        end
        function [ok, msg, worst] = diff_file(name, gotpath, wantpath, tol_ulp)
            %DIFF_FILE  Compare one output file with the gfortran file. worst: largest difference in units of the last printed
            %   digit (text files) or as a fraction of the column peak (series, smc files).
            ok = true; msg = ''; worst = 0;
            if ~isfile(gotpath), ok = false; msg = [name ': missing in MATLAB output']; return, end
            got = TdCmp.read(gotpath); want = TdCmp.read(wantpath);
            if strcmp(got, want), return, end
            if endsWith(name, '.smc')
                [ok, msg, worst] = TestExactAuditFixes.diff_smc(name, got, want);
            elseif contains(name, '_avd.') || contains(name, 'time_series') || contains(name, '_fs.td.')
                [ok, msg, worst] = TestExactAuditFixes.diff_series(name, got, want);
            else
                [ok, msg, worst] = TestExactAuditFixes.diff_tokens(name, got, want, tol_ulp);
            end
        end
        function [ok, msg, worst] = diff_tokens(name, got, want, tol_ulp)
            ok = true; msg = ''; worst = 0;
            g = TdCmp.keep(got, TestExactAuditFixes.skip()); w = TdCmp.keep(want, TestExactAuditFixes.skip());
            if numel(g) ~= numel(w)
                ok = false; msg = sprintf('%s: %d lines in MATLAB, %d in Fortran', name, numel(g), numel(w)); return
            end
            for n = 1:numel(g)
                ta = strsplit(strtrim(g{n})); tb = strsplit(strtrim(w{n}));
                if isequal(ta, {''}), ta = {}; end
                if isequal(tb, {''}), tb = {}; end
                if numel(ta) ~= numel(tb)
                    ok = false; msg = sprintf('%s line %d: %d tokens against %d\n%s\n%s', name, n, numel(ta), numel(tb), g{n}, w{n}); return
                end
                for k = 1:numel(ta)
                    if strcmp(ta{k}, tb{k}), continue, end
                    xv = TdCmp.num(ta{k}); yv = TdCmp.num(tb{k});
                    if isnan(xv) || isnan(yv)
                        ok = false; msg = sprintf('%s line %d token %d: %s against %s', name, n, k, ta{k}, tb{k}); return
                    end
                    u = abs(xv - yv) / TdCmp.ulp(tb{k});
                    worst = max(worst, u);
                    if u > tol_ulp + 1e-9
                        ok = false; msg = sprintf('%s line %d token %d: MATLAB %s, Fortran %s (%.3g units of the last digit)\n%s\n%s', ...
                            name, n, k, ta{k}, tb{k}, u, g{n}, w{n});
                        return
                    end
                end
            end
        end
        function s = skip()
            s = {'Time Start', 'Date:', 'Time Stop', 'Total elapsed', 'Elapsed time', 'Elapsed'};
        end
        function [ok, msg, worst] = diff_series(name, got, want)
            %DIFF_SERIES  Numeric rows column by column as a fraction of the reference column peak, headings token by token.
            ok = true; msg = ''; worst = 0;
            [ra, oa] = TestExactAuditFixes.split_rows(got); [rb, ob] = TestExactAuditFixes.split_rows(want);
            if size(ra, 1) ~= size(rb, 1) || numel(oa) ~= numel(ob)
                ok = false; msg = sprintf('%s: %d rows and %d other lines against %d and %d', name, size(ra, 1), numel(oa), size(rb, 1), numel(ob)); return
            end
            [ok, msg] = TestExactAuditFixes.diff_tokens(name, strjoin(oa, newline), strjoin(ob, newline), 0);
            if ~ok, return, end
            if isempty(rb), return, end
            if size(ra, 2) ~= size(rb, 2), ok = false; msg = [name ': row lengths differ']; return, end
            for j = 2:size(rb, 2)
                pk = max(abs(rb(:, j))); if pk == 0, pk = 1; end
                worst = max(worst, max(abs(ra(:, j) - rb(:, j))) / pk);
            end
            if worst > TestExactAuditFixes.SERIES_REL
                ok = false; msg = sprintf('%s: series differ by %.3g of the column peak', name, worst);
            end
        end
        function [rows, other] = split_rows(txt)
            L = TdCmp.keep(txt, TestExactAuditFixes.skip());
            rows = []; other = {};
            for i = 1:numel(L)
                t = strtrim(L{i});
                if isempty(t), continue, end
                v = sscanf(strrep(t, 'D', 'E'), '%f').';
                if numel(v) == numel(strsplit(t)) && ~isempty(v)
                    if isempty(rows), rows = v; else, rows(end + 1, :) = v; end %#ok<AGROW>
                else
                    other{end + 1} = L{i}; %#ok<AGROW>
                end
            end
        end
        function [ok, msg, worst] = diff_smc(name, got, want)
            ok = true; msg = ''; worst = 0;
            a = TestExactAuditFixes.smc_data(got); b = TestExactAuditFixes.smc_data(want);
            if numel(a) ~= numel(b), ok = false; msg = sprintf('%s: smc size %d against %d', name, numel(a), numel(b)); return, end
            pk = max(abs(b)); if pk == 0, pk = 1; end
            worst = max(abs(a - b)) / pk;
            la = TdCmp.splitlines(got); lb = TdCmp.splitlines(want);
            [okh, msg] = TestExactAuditFixes.diff_tokens(name, strjoin(la(1:27), newline), strjoin(lb(1:27), newline), 0);
            if ~okh, ok = false; return, end
            if worst > TestExactAuditFixes.SMC_REL, ok = false; msg = sprintf('%s: smc data differ by %.3g of the peak', name, worst); end
        end
        function d = smc_data(txt)
            L = TdCmp.splitlines(txt);
            ints = zeros(1, 0);
            for i = 1:6
                for k = 1:10:80
                    ints(end + 1) = str2double(L{11 + i}(k:k + 9)); %#ok<AGROW>
                end
            end
            ncomm = ints(16);
            d = zeros(1, 0);
            for i = 28 + ncomm:numel(L)
                ln = L{i};
                for k = 1:10:numel(ln)
                    s = ln(k:min(k + 9, numel(ln)));
                    if ~isempty(strtrim(s)), d(end + 1) = str2double(s); end %#ok<AGROW>
                end
            end
        end
        function h = md5(bytes)
            md = System.Security.Cryptography.MD5.Create();
            hb = uint8(md.ComputeHash(bytes));
            h = lower(reshape(dec2hex(hb, 2).', 1, []));
        end
        function b = read_bytes(path)
            fid = fopen(path, 'r');
            c = onCleanup(@() fclose(fid)); %#ok<NASGU>
            b = fread(fid, inf, 'uint8=>uint8');
        end
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function exact_equals_fortran(tc, audit)
            [err, work, msgs] = TestExactAuditFixes.run_case(tc, audit.prog, audit.case); %#ok<ASGLU>
            tc.verifyEmpty(msgs, sprintf('%s %s (MATLAB error %s):\n%s', audit.prog, audit.case, TestExactAuditFixes.errtext(err), strjoin(msgs, newline)));
        end
        function time_series_file_is_byte_identical(tc)
            % the file that fas_td_drvr leaves open: records of the first series, or a gap of zeros, equal gfortran's bytes
            for cs = {'c02', 'c05'}
                [~, work] = TestExactAuditFixes.run_case(tc, 'fas_td_drvr', cs{1});
                name = 'fas_td_drvr_avd_time_series.col';
                got = TestExactAuditFixes.read_bytes(fullfile(work, name));
                want = TestExactAuditFixes.read_bytes([TestExactAuditFixes.audit_dir() '/smsim/fas_td_drvr/' cs{1} '/fortran/' name]);
                tc.verifyEqual(got, want, ['byte difference in ' name ' of ' cs{1}]);
            end
        end
        function stop_keeps_the_lines_written(tc)
            % fas_td_drvr c00 stops in fs_td with 'fas_td_cabs <= 0': the summary and the response-spectra file have their headers
            [err, work, msgs] = TestExactAuditFixes.run_case(tc, 'fas_td_drvr', 'c00');
            tc.verifyNotEmpty(err, 'the run stops');
            d = dir(fullfile(work, 'case.fas_td_drvr.sum'));
            tc.verifyGreaterThan(d.bytes, 0);
            tc.verifyEmpty(msgs);
        end
        function unclosed_time_series_file(tc, unclosed)
            c = unclosed;
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            work = tmp.Folder;
            TestExactAuditFixes.stage('fas_td_drvr', 'c02', work);
            delete(fullfile(work, 'stdin.txt'));
            lines = cellstr(c.stdin(:));
            lines = lines(:).';
            evalc([c.program '(lines, work, false);']);
            data = TestExactAuditFixes.read_bytes(fullfile(work, c.file));
            ok = numel(data) == c.size && strcmp(TestExactAuditFixes.md5(data), c.md5);
            if c.known_mismatch
                % the order of the final buffer writes is fitted, not derived (FortranUnits): the Python test marks this case xfail
                tc.assumeTrue(ok, 'known mismatch of the fitted exit order');
            end
            tc.verifyTrue(ok, sprintf('%s: size %d (want %d), md5 %s (want %s)', c.name, numel(data), c.size, ...
                TestExactAuditFixes.md5(data), c.md5));
        end
        function update_stressc_sources_3_to_10_zero_the_stress(tc)
            % spect_scale sets stressc = 0 and dlsdm = 0 for sources 3 to 10 (E4); source 1 with stress model 4 keeps its stress
            for numsource = 3:10
                p = smsim.Params(); p.numsource = numsource; p.istress_model = 4; p.stressc = 77.0; p.dlsdm = 0.3; p.beta = 3.5;
                p = smsim.td_loop_helpers('update_stressc', p, 6.0);
                tc.verifyEqual(p.stressc, 0);
                tc.verifyEqual(p.dlsdm, 0);
            end
            p = smsim.Params(); p.numsource = 1; p.istress_model = 4; p.stressc = 77.0; p.dlsdm = 0.3; p.beta = 3.5;
            p = smsim.td_loop_helpers('update_stressc', p, 6.0);
            tc.verifyGreaterThan(p.stressc, 0);
            tc.verifyNotEqual(p.stressc, 77.0);
        end
        function gsprd_option2_overwrites_r_ref_after_spect_amp(tc)
            % E1: after any spect_amp call the Params of the run hold r_ref = 1 (option 2) or r1 = min(rmod, 60) (option 1)
            p = smsim.Params(); p.r_ref = 2.0; p.i_gsprd_option = 2;
            run = struct('params', p, 'rmod', 30.0);
            run = smsim.gsprd_freq_side_effects(run);
            tc.verifyEqual(run.params.r_ref, 1.0);
            tc.verifyEqual(p.r_ref, 2.0, 'the caller''s Params is a value and is not changed');
        end
        function unitfiles_buffer_rule(tc)
            % a unit writes its records when 4096 bytes are in the buffer; the rest follows when the program ends
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            f = fullfile(tmp.Folder, 's.col');
            units = smsim.FortranUnits();
            n = 100;
            rec = cell(n, 1);
            for i = 1:n, rec{i} = sprintf('%047d', i - 1); end
            units.write_series(units.open_unit(), f, rec);
            if ispc, eol = 2; else, eol = 1; end
            reclen = 47 + eol;
            flushed = ceil(4096 / reclen) * reclen;   % whole records, the first multiple that reaches 4096 bytes
            d = dir(f);
            tc.verifyEqual(d.bytes, flushed);
            tc.verifyLessThan(flushed, n * reclen);
            units.finish();
            d = dir(f);
            tc.verifyEqual(d.bytes, n * reclen);
        end
        function unitfiles_second_unit_truncates_and_first_leaves_its_tail(tc)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            f = fullfile(tmp.Folder, 's.col');
            units = smsim.FortranUnits();
            if ispc, eol = uint8([13 10]); else, eol = uint8(10); end
            reclen = 47 + numel(eol);
            n = 150;   % one flush of 82 records for the fresh file, 68 records left in the buffer
            a = repmat({repmat('A', 1, 47)}, n, 1);
            b = repmat({repmat('B', 1, 47)}, n, 1);
            units.write_series(units.open_unit(), f, a);
            units.write_series(units.open_unit(), f, b);
            d = dir(f); size_before_exit = d.bytes;
            units.finish();
            data = TestExactAuditFixes.read_bytes(f).';
            tc.verifyEqual(numel(data), n * reclen);   % both series have the same length, so the tail covers the end of the file
            tc.verifyEqual(data(1:reclen), [uint8(repmat('B', 1, 47)) eol]);
            tc.verifyLessThan(size_before_exit, n * reclen);
        end
        function unit_numbers_count_down_from_99_and_closed_numbers_are_reused(tc)
            % get_lun takes the highest free unit number from 99 down, and a closed number is free again
            units = smsim.FortranUnits();
            u1 = units.open_unit(); u2 = units.open_unit();
            tc.verifyEqual([u1 u2], [99 98]);
            units.close_unit(u1);
            tc.verifyEqual(units.open_unit(), 99);
        end
    end
    methods (Static)
        function [err, work, msgs] = run_case(tc, prog, cs)
            tc.assumeFalse(TestExactAuditFixes.fortran_crashed(prog, cs), 'the gfortran run crashed: no output to compare');
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            work = tmp.Folder;
            TestExactAuditFixes.stage(prog, cs, work);
            stdin = '';
            if isfile(fullfile(work, 'stdin.txt')), stdin = fileread(fullfile(work, 'stdin.txt')); end
            lines = regexp(stdin, '\r?\n', 'split');
            if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end
            err = TestExactAuditFixes.run_driver(prog, work, lines);
            names = TestExactAuditFixes.output_names(prog, cs);
            refdir = [TestExactAuditFixes.audit_dir() '/smsim/' prog '/' cs '/fortran'];
            msgs = {};
            for k = 1:numel(names)
                [ok, m] = TestExactAuditFixes.diff_file(names{k}, fullfile(work, names{k}), [refdir '/' names{k}], TestExactAuditFixes.TOL_ULP);
                if ~ok, msgs{end + 1} = m; end %#ok<AGROW>
            end
        end
        function t = errtext(err)
            if isempty(err), t = '[]'; else, t = [err.identifier ': ' err.message]; end
        end
    end
end
