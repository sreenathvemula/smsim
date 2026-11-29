classdef TestSourceCopies < matlab.unittest.TestCase
    %TESTSOURCECOPIES  The copies of a routine in the Fortran source files are identical, so that one port and one test serve
    %   all (test_source_copies.py and test_ff_rv_identity.py). The COVERAGE tables name several source files in one row
    %   on this basis, so the check is part of the coverage claim.
    %   td_subs_from_make_file.for (a_ts_drvr), smsim_subs_for_rv_programs.for (gm_rv_drvr) and rv_td_subs.for (the loop drivers)
    %   each hold their own copy of the spectrum, path, site and parameter routines. With comments, blanks, case and spacing
    %   removed, every routine that appears in two of the files has the same text.
    %   rv_subs.for (gm_rv, get_motion, amom_rv, derivs, get_fup) is byte for byte the first 900 lines of
    %   smsim_subs_for_rv_programs.for. In ff_subprograms.for, km2deg_f, deg2km_f, yintrf, locate_d, gsprd_f, gsprd_q_f and
    %   gsprd_q_avg_f (with their entries) have the same code as reff_included_subprograms.for; q_f and find_h have the same
    %   logic with other text (a tab and the end-of-file character in q_f, declarations in find_h); zbrent and dist_3df differ in
    %   logic and are ported separately (smsim.ff_zbrent, smsim.ff_dist_3df).
    %   Two readers of the source are used, as in Python: START/END (the first test) and the reader of
    %   reference/harness/diff_subprograms.py (the others).
    properties (Constant)
        RV = {'gm_rv', 'get_motion', 'amom_rv', 'derivs', 'get_fup'}
        FF_SAME = {'km2deg_f', 'deg2km_f', 'yintrf', 'locate_d', 'gsprd_f', 'gsprd_q_f', 'gsprd_q_avg_f'}
        FF_DIFFERENT = {'zbrent', 'dist_3df', 'find_h'}
    end
    properties (TestParameter)
        rv_name = {'gm_rv', 'get_motion', 'amom_rv', 'derivs', 'get_fup'}
        ff_same = {'km2deg_f', 'deg2km_f', 'yintrf', 'locate_d', 'gsprd_f', 'gsprd_q_f', 'gsprd_q_avg_f'}
        ff_different = {'zbrent', 'dist_3df', 'find_h'}
    end
    methods (Static)
        function d = src()
            d = [TestRef.smsim() '/source_code/'];
        end
        function lines = file_lines(name)
            % Python read_text(errors="replace").splitlines() for these ASCII files (no form feed or similar characters).
            fid = fopen([TestSourceCopies.src() name], 'r');
            c = onCleanup(@() fclose(fid));
            txt = fread(fid, inf, 'uint8=>char')';
            lines = regexp(txt, '\r\n|\n|\r', 'split');
            if ~isempty(lines) && isempty(lines{end}), lines(end) = []; end
        end
        % ---- reader of test_source_copies.py
        function out = subprograms_a(name)
            START = '^\s*(?:(?:real|integer|double precision|logical|complex|character\S*)\s+)*(subroutine|function|program)\s+(\w+)';
            out = containers.Map();
            L = TestSourceCopies.file_lines(name);
            cur = {}; sname = ''; open_ = false;
            for i = 1:numel(L)
                ln = L{i};
                if isempty(strtrim(ln)) || any(ln(1) == '*cC!'), continue, end
                s = ln(1:find([ln '!'] == '!', 1) - 1);
                s = regexprep(s, '\s+$', '');
                if isempty(strtrim(s)), continue, end
                m = regexp(s, START, 'tokens', 'once', 'ignorecase');
                if ~isempty(m) && ~open_
                    sname = lower(m{2}); cur = {}; open_ = true;
                end
                if open_
                    cur{end+1} = lower(regexprep(s, '\s+', '')); %#ok<AGROW>
                    last = cur{end};
                    isend = ~isempty(regexp(last, '^end(subroutine|function|program)?(\w+)?$', 'once'));
                    if isend && ~any(startsWith(last, {'endif', 'enddo', 'endselect'}))
                        out(sname) = strjoin(cur, '');
                        open_ = false;
                    end
                end
            end
        end
        % ---- reader of diff_subprograms.py
        function norm = strip_lines(lines)
            kinds = {}; texts = {};
            for i = 1:numel(lines)
                ln = lines{i};
                if isempty(strtrim(ln)), continue, end
                if any(ln(1) == 'cC*!'), continue, end
                if ~isempty(regexp(ln, '^\s*!', 'once')), continue, end
                s = regexprep(ln, '[\r\n]+$', '');
                res = ''; q = '';
                for ch = s
                    if ~isempty(q)
                        res(end+1) = ch; %#ok<AGROW>
                        if ch == q, q = ''; end
                    elseif ch == '''' || ch == '"'
                        q = ch; res(end+1) = ch; %#ok<AGROW>
                    elseif ch == '!'
                        break
                    else
                        res(end+1) = ch; %#ok<AGROW>
                    end
                end
                s = res;
                if numel(s) > 5 && ~any(s(6) == ' 0') && isempty(strtrim(s(1:5)))
                    kinds{end+1} = 'CONT'; texts{end+1} = s(7:end); %#ok<AGROW>
                else
                    kinds{end+1} = 'L'; texts{end+1} = s; %#ok<AGROW>
                end
            end
            stmts = {};
            for i = 1:numel(kinds)
                if strcmp(kinds{i}, 'CONT') && ~isempty(stmts)
                    stmts{end} = [stmts{end} texts{i}];
                else
                    stmts{end+1} = texts{i}; %#ok<AGROW>
                end
            end
            norm = cell(1, numel(stmts));
            for i = 1:numel(stmts)
                t = stmts{i};
                res = ''; q = '';
                for ch = t
                    if ~isempty(q)
                        res(end+1) = ch; %#ok<AGROW>
                        if ch == q, q = ''; end
                    elseif ch == '''' || ch == '"'
                        q = ch; res(end+1) = ch; %#ok<AGROW>
                    else
                        res(end+1) = lower(ch); %#ok<AGROW>
                    end
                end
                t = res;
                if isempty(regexp(t, '[''"]', 'once'))
                    t = regexprep(t, '\s+', '');
                else
                    t = strtrim(regexprep(t, '\s+', ' '));
                end
                norm{i} = t;
            end
        end
        function subs = subprograms_b(name)
            HEAD = '^\s*(?:[a-z0-9*()]+\s+)*?(subroutine|function)\s+([a-z0-9_]+)';
            L = TestSourceCopies.file_lines(name);
            subs = containers.Map();
            cur = ''; buf = {};
            for i = 1:numel(L)
                ln = L{i};
                if ~isempty(ln) && any(ln(1) == 'cC*!')
                    if ~isempty(cur), buf{end+1} = ln; subs(cur) = buf; end %#ok<AGROW>
                    continue
                end
                m = [];
                if ~isempty(strtrim(ln)) && isempty(regexp(ln, '^\s*!', 'once'))
                    head = ln(1:find([ln '!'] == '!', 1) - 1);
                    m = regexp(head, HEAD, 'tokens', 'once', 'ignorecase');
                end
                if ~isempty(m) && isempty(regexp(ln, '^\s*end\>', 'once', 'ignorecase'))
                    cur = lower(m{2}); buf = {ln}; subs(cur) = buf;
                    continue
                end
                if ~isempty(cur), buf{end+1} = ln; subs(cur) = buf; end %#ok<AGROW>
            end
            for k = keys(subs)
                subs(k{1}) = TestSourceCopies.strip_lines(subs(k{1}));
            end
        end
    end
    methods (Test)
        function every_shared_routine_is_identical_in_the_three_source_files(tc)
            td = TestSourceCopies.subprograms_a('td_subs_from_make_file.for');
            rv = TestSourceCopies.subprograms_a('smsim_subs_for_rv_programs.for');
            rtd = TestSourceCopies.subprograms_a('rv_td_subs.for');
            shared_td_rv = sort(intersect(keys(td), keys(rv)));
            shared_td_rtd = sort(intersect(keys(td), keys(rtd)));
            tc.verifyGreaterThanOrEqual(numel(shared_td_rv), 40);
            tc.verifyGreaterThanOrEqual(numel(shared_td_rtd), 25);
            for i = 1:numel(shared_td_rv)
                tc.verifyEqual(td(shared_td_rv{i}), rv(shared_td_rv{i}), shared_td_rv{i});
            end
            for i = 1:numel(shared_td_rtd)
                tc.verifyEqual(td(shared_td_rtd{i}), rtd(shared_td_rtd{i}), shared_td_rtd{i});
            end
            tc.verifyEmpty(setdiff(keys(rtd), keys(td)));   % rv_td_subs.for holds no routine of its own
        end
        function rv_subs_is_the_first_900_lines_of_smsim_subs_for_rv_programs(tc)
            fid = fopen([TestSourceCopies.src() 'rv_subs.for'], 'r'); a = fread(fid, inf, 'uint8')'; fclose(fid);
            fid = fopen([TestSourceCopies.src() 'smsim_subs_for_rv_programs.for'], 'r'); b = fread(fid, inf, 'uint8')'; fclose(fid);
            tc.verifyTrue(sum(a == 10) == 899 || numel(TestSourceCopies.file_lines('rv_subs.for')) == 900);
            tc.verifyTrue(numel(b) >= numel(a) && isequal(b(1:numel(a)), a));
        end
        function rv_routines_have_the_same_code_as_the_main_library(tc, rv_name)
            A = TestSourceCopies.subprograms_b('rv_subs.for');
            B = TestSourceCopies.subprograms_b('smsim_subs_for_rv_programs.for');
            tc.verifyEqual(sort(keys(A)), sort(TestSourceCopies.RV));
            tc.verifyEqual(A(rv_name), B(rv_name));
        end
        function ff_routines_with_the_same_code_as_reff_included_subprograms(tc, ff_same)
            A = TestSourceCopies.subprograms_b('ff_subprograms.for');
            B = TestSourceCopies.subprograms_b('reff_included_subprograms.for');
            tc.verifyEqual(A(ff_same), B(ff_same));
        end
        function ff_routines_that_differ_are_the_ones_ported_in_ff_subs(tc, ff_different)
            A = TestSourceCopies.subprograms_b('ff_subprograms.for');
            B = TestSourceCopies.subprograms_b('reff_included_subprograms.for');
            tc.verifyFalse(isequal(A(ff_different), B(ff_different)));
        end
        function q_f_differs_only_in_the_end_of_file_character(tc)
            A = TestSourceCopies.subprograms_b('ff_subprograms.for');
            B = TestSourceCopies.subprograms_b('reff_included_subprograms.for');
            a = A('q_f'); b = B('q_f');
            extra = b(~ismember(b, a));
            tc.verifyFalse(isequal(a, b));
            tc.verifyTrue(all(cellfun(@(s) isempty(strtrim(strrep(s, char(26), ''))), extra)));
            tc.verifyEqual(numel(b) - numel(a), 1);
            tc.verifyEqual(b(~cellfun(@(s) isempty(strtrim(strrep(s, char(26), ''))), b)), a);
        end
        function ff_routines_are_all_accounted_for(tc)
            A = TestSourceCopies.subprograms_b('ff_subprograms.for');
            tc.verifyEqual(sort(keys(A)), sort([TestSourceCopies.FF_SAME, TestSourceCopies.FF_DIFFERENT, {'q_f'}]));
        end
    end
end
