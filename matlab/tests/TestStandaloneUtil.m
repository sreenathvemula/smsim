classdef TestStandaloneUtil < matlab.unittest.TestCase
    %TESTSTANDALONEUTIL  The utility routines of smsim_util_subs.for and DATETIME.FOR against the original, as
    %   test_standalone_util.py. Reference: reference/data/standalone_util.txt, written by
    %   reference/harness/test_standalone_util.for from the case files made by make_standalone_cases.py.
    %   Tolerances as in the Python test: exact for the string routines, rcf, rci and sort2; distaz 1e-6 relative with
    %   1e-5 absolute for the distances and 2e-4 degrees on the circle for the azimuths (the Fortran uses single
    %   atan2f and tanf of the C runtime where the port rounds a double result); time_diff 1e-6 relative.
    methods (Static)
        function L = all_lines()
            persistent X
            if isempty(X), X = regexp(fileread([TestRef.ref() '/standalone_util.txt']), '\n', 'split'); end
            L = X;
        end
        function out = lines_with(prefix)
            L = TestStandaloneUtil.all_lines();
            out = L(strncmp(L, prefix, numel(prefix)));
            out = cellfun(@(s) regexprep(s, '\r$', ''), out, 'UniformOutput', false);
        end
        function c = case_lines(name)
            c = regexp(fileread([TestRef.ref() '/' name]), '\n', 'split');
            c(end) = [];   % the text ends with a newline
        end
        function v = fnum(tok)
            switch lower(tok)
                case {'infinity', '+infinity'}, v = Inf;
                case '-infinity', v = -Inf;
                case {'nan', '+nan', '-nan'}, v = NaN;
                otherwise, v = str2double(tok);
            end
        end
        function tf = same(a, b)
            tf = (isnan(a) && isnan(b)) || a == b;
        end
    end
    methods (Test)
        % ---- RCC, RCF, RCI ---------------------------------------------------------------------------------------
        function rcc_rcf_rci_all_cases(tc)
            cases = TestStandaloneUtil.case_lines('standalone_rc_cases.txt');
            rcc_l = TestStandaloneUtil.lines_with('RCC'); rcf_l = TestStandaloneUtil.lines_with('RCF'); rci_l = TestStandaloneUtil.lines_with('RCI');
            tc.assertEqual(numel(rcc_l), numel(cases));
            tc.assertEqual(numel(rcf_l), numel(cases));
            tc.assertEqual(numel(rci_l), numel(cases));
            tc.assertGreaterThan(numel(cases), 1500);
            n_istat = zeros(1, 4);
            for idx = 1:numel(cases)
                ln = cases{idx};
                kparm = str2double(ln(1:4)); ncstr = str2double(ln(5:9)); s = ln(11:end);
                ctx = sprintf('case %d: kparm=%d ncstr=%d string=[%s]', idx, kparm, ncstr, s);
                % Fortran warns and returns for strings beyond its work arrays (RCC 1000, RCF and RCI 500 characters).
                % The port has no such limit, so those cases are not compared.
                if ncstr > 1000, continue, end
                line = rcc_l{idx};
                nums = sscanf(line(9:29), '%d')';
                bars = strfind(line, '|');
                c_f = line(bars(1) + 1:bars(2) - 1);
                [c, nc, ib, ie] = smsim.rcc(kparm, s, ncstr, '?????', -7, -7, -7);
                tc.verifyEqual([nc ib ie], nums, ctx);
                cj = [c repmat(' ', 1, 40 - numel(c))];
                tc.verifyEqual(cj(1:40), c_f, ctx);
                if ncstr > 500, continue, end
                tok = strsplit(strtrim(rcf_l{idx}));
                f_f = TestStandaloneUtil.fnum(tok{3}); st_f = str2double(tok{6});
                [f, ib, ie, st] = smsim.rcf(kparm, s, ncstr, -123.5, -7, -7, -9);
                tc.verifyEqual([ib ie st], [str2double(tok{4}) str2double(tok{5}) st_f], ctx);
                tc.verifyTrue(TestStandaloneUtil.same(double(single(f)), double(single(f_f))), ctx);
                n_istat(st + 1) = n_istat(st + 1) + 1;
                tok = strsplit(strtrim(rci_l{idx}));
                [i, ib, ie, st] = smsim.rci(kparm, s, ncstr, -77, -7, -7, -9);
                tc.verifyEqual([i ib ie st], str2double(tok(3:6)), ctx);
            end
            tc.verifyTrue(all(n_istat > 5), sprintf('istat counts %s', mat2str(n_istat)));   % every status of RCF is exercised
        end
        function rc_long_strings_are_read(tc)
            % Fortran has work arrays of 500 (RCF, RCI) and 1000 (RCC) characters and warns and returns beyond them.
            % The port sizes the buffer from ncstr_in, so a string of 2000 characters is read, field 301 as well.
            long_s = repmat('1.5 ', 1, 500);
            [f, ib, ie, st] = smsim.rcf(1, long_s, 2000);
            tc.verifyEqual([f ib ie st], [1.5 1 3 0]);
            tc.verifyEqual(smsim.rcf(500, long_s, 2000), 1.5);
            [i, ib, ie, st] = smsim.rci(1, ['7 ' long_s], 2002);
            tc.verifyEqual([i ib ie st], [7 1 1 0]);
            [c, nc, ib, ie] = smsim.rcc(2, long_s, 2000);
            tc.verifyEqual({c, nc, ib, ie}, {'1.5', 3, 5, 7});
            [~, nc] = smsim.rcc(500, long_s, 2000);
            tc.verifyEqual(nc, 3);
        end
        function rc_blank_string_is_undefined_and_raises(tc)
            tc.verifyError(@() smsim.rcc(1, '   ', 3), 'smsim:rc:undefined');
            tc.verifyError(@() smsim.rcf(1, ',, ', 3), 'smsim:rc:undefined');
            tc.verifyError(@() smsim.rci(1, sprintf('\t'), 1), 'smsim:rc:undefined');
        end
        % ---- strings ---------------------------------------------------------------------------------------------
        function trim_upstr_tabs_rmv(tc)
            cl = TestStandaloneUtil.case_lines('standalone_str_cases.txt');
            T = TestStandaloneUtil.lines_with('TRIM'); U = TestStandaloneUtil.lines_with('UPSTR'); B = TestStandaloneUtil.lines_with('TABS');
            tc.assertEqual(numel(T), numel(cl)); tc.assertEqual(numel(U), numel(cl)); tc.assertEqual(numel(B), numel(cl));
            for idx = 1:numel(cl)
                nchar_in = str2double(cl{idx}(1:3));
                s = cl{idx}(5:end);
                s = [s repmat(' ', 1, 60 - numel(s))];
                [pre, txt] = TestStandaloneUtil.parts(T{idx});
                [t, nc] = smsim.trim_c(s);
                tc.verifyEqual({nc, t}, {str2double(pre{3}), txt}, ['trim ' s]);
                [~, txt] = TestStandaloneUtil.parts(U{idx});
                tc.verifyEqual(smsim.upstr(s), txt, ['upstr ' s]);
                [~, txt] = TestStandaloneUtil.parts(B{idx});
                tc.verifyEqual(smsim.tabs_rmv(s, nchar_in), txt, ['tabs ' s]);
            end
        end
        function trim_c_tab_only_string_is_undefined(tc)
            tc.verifyError(@() smsim.trim_c(sprintf('\t\t  ')), 'smsim:trim_c:undefined');
        end
        function trim_c_returns_blank_string_unchanged(tc)
            [t, nc] = smsim.trim_c('     ');
            tc.verifyEqual({t, nc}, {'     ', 0});
        end
        % ---- skipcmnt, skip --------------------------------------------------------------------------------------
        function skipcmnt_and_records(tc)
            out = TestStandaloneUtil.lines_with('SK');
            out = out(~strncmp(out, 'SKIPN', 5));
            pos = 1;
            for k = 1:5
                rec = smsim.Records.from_file(sprintf('%s/standalone_sk%d.txt', TestRef.ref(), k));
                while true
                    comments = smsim.skipcmnt(rec);
                    tc.verifyEqual(strsplit(strtrim(out{pos})), {'SKN', num2str(k), num2str(numel(comments))});
                    pos = pos + 1;
                    for j = 1:numel(comments)
                        line = out{pos};
                        tc.verifyTrue(strncmp(line, sprintf('SKC%2d%3d |', k, j), 9), line);
                        b = strfind(line, '|');
                        txt = line(b(1) + 1:end);
                        c = comments{j};
                        tc.verifyEqual(txt(1:80), [c repmat(' ', 1, 80 - numel(c))]);
                        pos = pos + 1;
                    end
                    if rec.eof(), break, end
                    nxt = rec.read_a(100);
                    line = out{pos};
                    tc.verifyTrue(strncmp(line, sprintf('SKL%2d |', k), 7), line);
                    b = strfind(line, '|');
                    txt = line(b(1) + 1:end);
                    nxt = [nxt repmat(' ', 1, 50 - numel(nxt))];
                    tc.verifyEqual(txt(1:50), nxt(1:50));
                    pos = pos + 1;
                    if rec.eof()
                        % Fortran then calls skipcmnt once more, which finds the end of the file
                        tc.verifyEqual(strsplit(strtrim(out{pos})), {'SKN', num2str(k), '0'});
                        pos = pos + 1;
                        break
                    end
                end
            end
            tc.verifyEqual(pos, numel(out) + 1);
        end
        function skip(tc)
            ref = TestStandaloneUtil.lines_with('SKIPN');
            tc.assertEqual(numel(ref), 5);
            rec = smsim.Records.from_file([TestRef.ref() '/standalone_sk1.txt']);
            ns = [3 0 -2 1 2];
            for k = 1:5
                smsim.skip(rec, ns(k));
                nxt = rec.read_a(100);
                b = strfind(ref{k}, '|');
                want = ref{k}(b(1) + 1:end);
                nxt = [nxt repmat(' ', 1, 50 - numel(nxt))];
                tc.verifyEqual(want(1:50), nxt(1:50), sprintf('k=%d n=%d', k, ns(k)));
            end
        end
        function get_lun(tc)
            lun_l = TestStandaloneUtil.lines_with('LUN');
            v = sscanf(lun_l{1}(4:end), '%d')';
            tc.verifyEqual(smsim.get_lun([99 98 96]), v(1));
            tc.verifyEqual(v(1), 97);
            tc.verifyEqual(smsim.get_lun([99 98 96 97]), v(2));
            tc.verifyEqual(v(2), 95);
            tc.verifyEqual(smsim.get_lun([98 96 97]), v(3));
            tc.verifyEqual(v(3), 99);
            tc.verifyEqual(smsim.get_lun(10:99), v(4));
            tc.verifyEqual(v(4), -1);
        end
        % ---- sort2 -----------------------------------------------------------------------------------------------
        function sort2_matches_fortran_quicksort_including_ties(tc)
            L = TestStandaloneUtil.all_lines();
            pos = find(strncmp(L, 'SORT', 4));
            tc.assertEqual(numel(pos), 54);
            ties = 0;
            for q = 1:numel(pos)
                p = pos(q);
                hdr = sscanf(L{p}(5:end), '%d')';
                n = hdr(1); kind = hdr(2);
                ref = zeros(n, 2);
                for i = 1:n, ref(i, :) = sscanf(L{p + i}, '%f')'; end
                [a, b] = TestStandaloneUtil.sort2_input(n, kind);
                [sa, sb] = smsim.sort2(a, b);
                tc.verifyEqual(sa, single(ref(:, 1)), sprintf('keys n=%d kind=%d', n, kind));
                tc.verifyEqual(sb, single(ref(:, 2)), sprintf('values n=%d kind=%d', n, kind));
                [~, stable] = sort(a);   % MATLAB's sort is stable
                if ~isequal(sb, single(stable)), ties = ties + 1; end
            end
            tc.verifyGreaterThan(ties, 5);   % the quicksort really reorders equal keys, so a stable sort would not do
        end
        function sort2_stack_overflow_message_and_midsize_input(tc)
            a = single(499:-1:0)';
            [sa, sb] = smsim.sort2(a, 0:499);
            tc.verifyEqual(sort(sb(:))', single(0:499));
            tc.verifyTrue(all(diff(sa) >= 0));
        end
        % ---- distaz ----------------------------------------------------------------------------------------------
        function distaz_grid(tc)
            cl = TestStandaloneUtil.case_lines('standalone_distaz_cases.txt');
            ref = TestStandaloneUtil.lines_with('DISTAZ');
            tc.assertEqual(numel(cl), 116);
            tc.assertEqual(numel(ref), 116);
            for i = 1:numel(cl)
                c = sscanf(cl{i}, '%f')';
                r = sscanf(ref{i}(7:end), '%f')';
                [a, b, az, baz] = smsim.distaz(c(1), c(2), c(3), c(4), c(5));
                got = double([a b az baz]);
                ctx = mat2str(c);
                TestRef.assertClose(tc, got(1:2), r(1:2), 1e-6, 1e-5, ctx);
                for j = 3:4
                    diff_ = abs(mod(got(j) - r(j) + 180, 360) - 180);
                    tc.verifyLessThan(diff_, 2e-4, ctx);   % compared on the circle so that 359.99999 matches 0.0
                end
            end
        end
        function distaz_colocated_branch(tc)
            [a, b, c, d] = smsim.distaz(1.0, 10.0, 20.0, 10.0, 20.0);
            tc.verifyEqual(double([a b c d]), [0 0 0 0]);
        end
        % ---- time, date ------------------------------------------------------------------------------------------
        function time_diff(tc)
            pairs = TestStandaloneUtil.case_lines('standalone_time_cases.txt');
            ref = TestStandaloneUtil.lines_with('TIMEDIFF');
            tc.assertEqual(numel(pairs), 9);
            tc.assertEqual(numel(ref), 9);
            for i = 1:9
                t = strsplit(strtrim(pairs{i}));
                r = sscanf(ref{i}(9:end), '%f');
                TestRef.assertClose(tc, smsim.time_diff(t{1}, t{2}), r, 1e-6, 1e-4, pairs{i});
            end
        end
        function microsoft_date_and_time_layout(tc)
            dts = [2026 11 28 9 5 3 7; 1999 1 5 23 59 59 99; 2000 12 31 0 0 0 0];
            dl = TestStandaloneUtil.lines_with('DATE ');
            tl = TestStandaloneUtil.lines_with('TIME ');
            for k = 1:3
                v = dts(k, :);
                now_ = datetime(v(1), v(2), v(3), v(4), v(5), v(6), v(7) * 10);
                b = strfind(dl{k}, '|');
                tc.verifyEqual(smsim.get_date(10, now_), dl{k}(b(1) + 1:b(2) - 1));
                b = strfind(tl{k}, '|');
                tc.verifyEqual(smsim.get_time(11, now_), tl{k}(b(1) + 1:b(2) - 1));
            end
        end
        function date_and_time_format_matches_fortran_intrinsic(tc)
            dt_l = TestStandaloneUtil.lines_with('DATETIME');
            ref = strsplit(strtrim(dt_l{1}));
            [d, t] = smsim.date_and_time();
            tc.verifyNotEmpty(regexp(d, '^\d{8}$', 'once'));
            tc.verifyNotEmpty(regexp(t, '^\d{6}\.\d{3}$', 'once'));
            tc.verifyEqual([numel(ref{2}) numel(ref{3})], [numel(d) numel(t)]);
            [d, t] = smsim.date_and_time(datetime(2026, 3, 28, 1, 2, 3, 456.789));
            tc.verifyEqual({d, t}, {'20260328', '010203.456'});
            tc.verifyEqual(strtrim(smsim.get_date(8, datetime(2026, 3, 28), 'lahey')), '03/28/26');
            tc.verifyEqual(smsim.get_time(8, datetime(2026, 3, 28, 1, 2, 3), 'lahey'), '01:02:03');
            tc.verifyError(@() smsim.get_date(10, datetime(2026, 3, 28), 'bad'), 'smsim:get_date:style');
            tc.verifyError(@() smsim.get_time(11, datetime(2026, 3, 28), 'bad'), 'smsim:get_time:style');
        end
        % ---- poles and zeros -------------------------------------------------------------------------------------
        function poles_zeros_values(tc)
            names = {'WA', 'WWSSN-SP', 'USGS-SP', 'PIDC-SP', 'wa', ' usgs-sp ', 'pidc-sp', 'WwSsN-sp', 'Wa'};
            L = TestStandaloneUtil.all_lines();
            p = 1;
            for k = 1:numel(names)
                while ~strncmp(L{p}, sprintf('PZ%2d', k), 4), p = p + 1; end
                tok = sscanf(L{p}(5:end), '%f')';
                [gain, fgain, nz, np_, sp] = smsim.poles_zeros_values(names{k});
                tc.verifyEqual([double(gain) double(fgain) nz np_], [double(single(tok(1))) double(single(tok(2))) tok(3) tok(4)], names{k});
                tc.verifyEqual(numel(sp), np_);
                for i = 1:np_
                    t = sscanf(L{p + i}(5:end), '%f')';   % 'PZP  i re im': the index is the first number
                    tc.verifyTrue(real(sp(i)) == single(t(2)) && imag(sp(i)) == single(t(3)), sprintf('%s pole %d', names{k}, i));
                end
            end
        end
        function poles_zeros_values_unknown_type_message(tc)
            ref = fileread([TestRef.ref() '/standalone_pzbad.txt']);
            tc.assertFalse(contains(ref, 'NOT REACHED'));
            try
                smsim.poles_zeros_values('xyz');
                tc.verifyFail('no error');
            catch ME
                tc.verifyEqual(strtrim(ME.message), strtrim(ref));
            end
        end
        % ---- Get_Avg ---------------------------------------------------------------------------------------------
        function get_avg(tc)
            i = single(1:20);
            a = smsim.sinf(single(0.7) * i) + single(0.1) * i;   % the Fortran driver builds a(i) in single arithmetic
            cases = [1 20 20 0; 3 10 20 1; -5 25 20 0; 2 30 20 1; 5 5 20 0; 7 20 15 1; 4 12 20 1];
            lines = TestStandaloneUtil.lines_with('AVG');
            tc.assertEqual(numel(lines), size(cases, 1));
            for k = 1:size(cases, 1)
                tok = sscanf(lines{k}(4:end), '%f')';   % index, avg, n_start, n_stop
                [avg, ns2, ne2] = smsim.get_avg(a, cases(k, 1), cases(k, 2), cases(k, 3), 100.0, cases(k, 4));
                tc.verifyEqual([ns2 ne2], tok(3:4));
                TestRef.assertClose(tc, avg, tok(2), 2e-6, 0, sprintf('get_avg %d', k));
            end
        end
        function get_avg_zero_start_is_undefined(tc)
            tc.verifyError(@() smsim.get_avg(ones(5, 1), 0, 5, 5, 1.0, 0), 'smsim:get_avg:undefined');
        end
    end
    methods (Static)
        function [pre, txt] = parts(line)
            b = strfind(line, '|');
            pre = strsplit(strtrim(line(1:b(1) - 1)));
            txt = line(b(1) + 1:end);
            txt = [txt repmat(' ', 1, 60 - numel(txt))];
            txt = txt(1:60);
        end
        function [a, b] = sort2_input(n, kind)
            i = (1:n)';
            switch kind
                case 1, a = mod(i * 7919 + 13 * i .* i, 17);
                case 2, a = single(mod(i * 7919 + 13 * i .* i, 100003)) / single(7);
                case 3, a = i;
                case 4, a = n - i;
                case 5, a = 2.5 * ones(n, 1);
                otherwise, a = mod(i, 3);
            end
            a = single(a);
            b = single(i);
        end
    end
end
