classdef TestExtremeRv < matlab.unittest.TestCase
    %TESTEXTREMERV  Extreme-input parity of the random-vibration programs and routines, as test_extreme_rv_drivers.py and the
    %   random-vibration parts of test_extreme_units.py (gm_rv / get_motion, PF_DK80eq2PDF, DK80eq2PDF, cl68_numrcl_int,
    %   get_fup and the REAL Boore-Thompson table functions).
    %   Drivers. reference/harness/extreme/make_extreme_cases.py writes params files, control files and manifest.tsv, and
    %   build_extreme.sh runs the gfortran build of each original program on every case, leaving the screen output
    %   (screen.txt), the exit status (exit.txt) and the files the program wrote in reference/data/extreme/<program>/<case>/.
    %   The cases cover magnitudes from -1 to 10, distances from 0 to 1e5 km, oscillator periods from 1e-4 s to 1e6 s,
    %   damping from 0 to 5, nper 0 and 1, degenerate period ranges, one params file per extreme value of the physical and
    %   random-vibration parameters (osc_crrctn -1 to 6, eps_int 0 to 1, zup, amp_cutoff, stress, kappa, Q, geometrical
    %   spreading, density, velocity, site amplification, filters), the Rjb to Rrup cases of the loop program with a depth
    %   of 0, and malformed input. The MATLAB driver must give the same numbers (NaN, Infinity, zeros and asterisk fields as
    %   the same text), the same messages and the same files, and the same kind of run-time error.
    %   Routines. extreme_units_rv.for calls the original routines, one case per process (units_cases.tsv, made by
    %   make_units_cases.py and run by build_units.sh; the output is reference/data/extreme/units.json). NaN, Infinity and
    %   -Infinity must be in the same places, a zero must be a zero, and other values agree to 1e-9 (the 10 printed digits).
    %   Tolerance for the drivers: the same text, or two decimal numbers within 1.5 units of the last printed digit (rtol 0), as
    %   in Python; the number of tokens that use the allowance is reported by the test failure message if the allowance is
    %   exceeded. Cases that gfortran does not complete are skipped with the reason: PF_DK80eq2PDF with a NaN or infinite
    %   integral never satisfies its convergence test, doubles na past the 10000 elements of its work arrays and aborts (out
    %   of bounds, undefined behaviour); cl68_numrcl_int with xi = 0 has an integrand that is exactly 0 for every z, so the
    %   loop that lowers zup never ends. The extreme case p_wsrc_big of gm_rv_drvr makes gfortran crash for the same reason
    %   as PF_DK80eq2PDF (a NaN number of zero crossings).
    properties (Constant)
        PRINT = 1e-9
        FLOOR = 3e-45
        TIMING = {'Date:', 'Time Start:', 'Time Stop:', 'Elapsed time', 'Total elapsed time'}
        PRINT_ULPS = 1.5
    end
    properties (TestParameter)
        gm_case = TestExtremeRv.manifest_names('gm_rv_drvr')
        loop_case = TestExtremeRv.manifest_names('tmrsk_loop_rv_drvr')
        gmrv_case = TestExtreme.case_ids('gmrv')
        pf_case = TestExtreme.case_ids('pf')
        pdf_case = TestExtreme.case_ids('pdf')
        cl68_case = TestExtreme.case_ids('cl68')
        fup_case = TestExtreme.case_ids('fup')
        drms_case = TestExtreme.case_ids('drms')
        tdrv_case = TestExtreme.case_ids('tdrv')
    end
    methods (Static)
        % ---------------------------------------------------------------------------------------------- driver helpers
        function R = manifest()
            persistent M
            if isempty(M)
                ln = RvCmp.splitlines(RvCmp.read([TestRef.harness() '/extreme/manifest.tsv']));
                M = struct('prog', {}, 'name', {}, 'params', {});
                for i = 1:numel(ln)
                    t = strsplit(ln{i}, sprintf('\t'));
                    M(end + 1) = struct('prog', t{1}, 'name', t{2}, 'params', {strsplit(t{3}, ',')}); %#ok<AGROW>
                end
            end
            R = M;
        end
        function n = manifest_names(prog)
            M = TestExtremeRv.manifest();
            n = {M(strcmp({M.prog}, prog)).name};
        end
        function fo = fortran(prog, name)
            M = TestExtremeRv.manifest();
            e = M(strcmp({M.prog}, prog) & strcmp({M.name}, name));
            d = [TestRef.ref() '/extreme/' prog '/' name];
            fo.exit = str2double(strtrim(RvCmp.read([d '/exit.txt'])));
            fo.screen = RvCmp.read([d '/screen.txt']);
            names = RvCmp.list_names(d);
            names = names(~ismember(names, [{'x.ctl', 'screen.txt', 'exit.txt'} e.params]));
            fo.files = struct();
            fo.names = sort(names);
            for i = 1:numel(names), fo.files.(matlab.lang.makeValidName(names{i})) = RvCmp.read([d '/' names{i}]); end
            tk = regexp(fo.screen, 'Fortran runtime error: ([^\r\n]*)', 'tokens', 'once');
            if isempty(tk), fo.runtime_error = ''; else, fo.runtime_error = strtrim(tk{1}); end
            fo.crashed = ~any(fo.exit == [0 2]);
        end
        function [ME, screen, tmp] = run_case(fn, prog, name)
            %RUN_CASE  Copy the case inputs into a new folder, run fn(<ctl>, folder) with the screen output kept (diary), return
            %   the exception it threw (or []), the screen text and the folder.
            M = TestExtremeRv.manifest();
            e = M(strcmp({M.prog}, prog) & strcmp({M.name}, name));
            tmp = tempname(); mkdir(tmp);
            copyfile([TestRef.ref() '/extreme/' prog '/' name '/x.ctl'], [tmp '/x.ctl']);
            for i = 1:numel(e.params), copyfile([TestRef.harness() '/extreme/params/' e.params{i}], tmp); end
            TestRef.stage_pars(tmp);   % the params files name the pars files without a folder
            dfile = [tempname() '.txt'];
            ME = [];
            ws = warning('off', 'all'); wc = onCleanup(@() warning(ws)); %#ok<NASGU>   % the core's MATLAB warning repeats a Fortran message
            diary(dfile);
            try
                fn(tmp);
            catch ME
            end
            diary off
            screen = RvCmp.read(dfile);
            delete(dfile);
            % the driver's files are closed by its cleanup when fn returns or fails
        end
        function k = classify(ME)
            if isempty(ME), k = 'returned';
            elseif strncmp(ME.identifier, 'smsim:FortranStop', 17), k = 'stop';
            elseif strcmp(ME.identifier, 'smsim:Records:eof'), k = 'eof';
            elseif any(strcmp(ME.identifier, {'smsim:Records:bad', 'smsim:Records:slash'})), k = 'input_error';
            else, k = 'other';
            end
        end
        function out = message_lines(text)
            ignore = {'^\*+ SMSIM', '^\**\s*SMSIM,', '^Enter name of control file', '^\+ Patience', 'nu_out, Output file name', ...
                '^amag\s+r\s*=', '^[-+*\d.\s]+$', '^Note: The following floating-point', '^Enter ', '^Compute ', '^amag:', ...
                '^dist:', '^Computing', '^\+ Computing', '^\*+ NOTE \*+', '^This program uses the', '^rms-to-peak factor', ...
                '^tl, th, tdiv', '^Rrup:', '^Patience!', '^Use standard', '^Write pga', '^Enter', '^Computing displacement', ...
                '^Computing peak', '^After call get_params'};
            out = {};
            ln = regexp(strrep(text, sprintf('\r'), sprintf('\n')), '\n', 'split');
            for i = 1:numel(ln)
                l = ln{i};
                if ~isempty(l) && l(1) == '+', l = l(2:end); end
                s = strjoin(strsplit(strtrim(l)), ' ');
                if isempty(s), continue, end
                skip = false;
                for k = 1:numel(ignore)
                    if ~isempty(regexp(s, ignore{k}, 'once')), skip = true; break, end
                end
                if ~skip, out{end + 1} = s; end %#ok<AGROW>
            end
        end
        function tf = tokens_equal(x, y, rtol, atol, print_ulps)
            if strcmp(x, y), tf = true; return, end
            fx = RvCmp.num(x); fy = RvCmp.num(y);
            if isnan(fx) || isnan(fy) || ~isfinite(fx) || ~isfinite(fy), tf = false; return, end
            if ~any(upper(y) == '.' | upper(y) == 'E') && ~any(upper(x) == '.' | upper(x) == 'E'), tf = false; return, end
            if (fx == 0) ~= (fy == 0) && abs(fy) > 1e-30 && abs(fx) > 1e-30, tf = false; return, end
            tol = max(rtol * abs(fy) + atol, print_ulps * RvCmp.ulp(y));
            tf = abs(fx - fy) <= tol;
        end
        function tf = same_messages(mp, mf, rtol)
            tf = numel(mp) == numel(mf);
            if ~tf, return, end
            for i = 1:numel(mp)
                ta = strsplit(mp{i}); tb = strsplit(mf{i});
                if numel(ta) ~= numel(tb), tf = false; return, end
                for k = 1:numel(ta)
                    if ~TestExtremeRv.tokens_equal(ta{k}, tb{k}, rtol, 0, 0), tf = false; return, end
                end
            end
        end
        function compare_file(tc, got, want, what)
            g = RvCmp.keep(got, TestExtremeRv.TIMING); w = RvCmp.keep(want, TestExtremeRv.TIMING);
            tc.verifyEqual(numel(g), numel(w), sprintf('%s: %d lines in MATLAB, %d in Fortran', what, numel(g), numel(w)));
            if numel(g) ~= numel(w), return, end
            nbad = 0;
            for n = 1:numel(g)
                ta = strsplit(strtrim(g{n})); tb = strsplit(strtrim(w{n}));
                if isequal(ta, {''}), ta = {}; end
                if isequal(tb, {''}), tb = {}; end
                if numel(ta) ~= numel(tb)
                    tc.verifyFail(sprintf('%s line %d: %d tokens in MATLAB, %d in Fortran\nMATLAB : %s\nFortran: %s', what, n, numel(ta), numel(tb), g{n}, w{n}));
                    nbad = nbad + 1; if nbad > 3, return, end
                    continue
                end
                for k = 1:numel(ta)
                    if ~TestExtremeRv.tokens_equal(ta{k}, tb{k}, 0, 0, TestExtremeRv.PRINT_ULPS)
                        tc.verifyFail(sprintf('%s line %d token %d: MATLAB %s, Fortran %s\nMATLAB : %s\nFortran: %s', what, n, k, ta{k}, tb{k}, g{n}, w{n}));
                        nbad = nbad + 1; if nbad > 3, return, end
                    end
                end
            end
        end
        function check_case(tc, prog, name, fn, skips)
            fo = TestExtremeRv.fortran(prog, name);
            if isfield(skips, name)
                tc.assertEqual(fo.crashed, true, sprintf('%s: the skip reason assumes that gfortran crashed (exit %d)', name, fo.exit));
                tc.assumeFail(skips.(name));
            end
            tc.assertFalse(fo.crashed, sprintf('%s: gfortran exit %d (crash or time limit); add it to the skips with the reason', name, fo.exit));
            [ME, screen, tmp] = TestExtremeRv.run_case(fn, prog, name);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            kind = TestExtremeRv.classify(ME);
            if ~isempty(fo.runtime_error)
                err = fo.runtime_error;
                if strncmp(err, 'End of file', 11) || strncmp(err, 'Read past ENDFILE', 17), want = 'eof'; else, want = 'input_error'; end
                tc.assertEqual(kind, want, sprintf('%s: Fortran runtime error "%s"; MATLAB ended as %s: %s', name, err, kind, TestExtremeRv.msg(ME)));
            else
                tc.assertEqual(fo.exit, 0);
                tc.assertTrue(any(strcmp(kind, {'returned', 'stop'})), sprintf('%s: Fortran ended normally or with STOP; MATLAB ended as %s: %s', name, kind, TestExtremeRv.msg(ME)));
            end
            mp = TestExtremeRv.message_lines(screen);
            mf = TestExtremeRv.message_lines(fo.screen);
            if strcmp(kind, 'stop')
                extra = TestExtremeRv.message_lines(ME.message);
                mp = [mp extra(~ismember(extra, mp))];
            end
            if ~isempty(fo.runtime_error)
                keepf = cellfun(@(l) isempty(regexp(l, '^(At line|Fortran runtime error|Error termination|Backtrace|#|at )', 'once')), mf);
                mf = mf(keepf);
            end
            tc.verifyTrue(TestExtremeRv.same_messages(mp, mf, 1e-5), sprintf('%s: messages differ\nMATLAB : %s\nFortran: %s', ...
                name, strjoin(mp, ' | '), strjoin(mf, ' | ')));
            mine = RvCmp.list_names(tmp);
            mine = sort(mine(~cellfun(@(f) any(strcmp(f, {'x.ctl'})) || endsWith(f, '.params') || endsWith(f, '.pars'), mine)));
            tc.assertEqual(mine, fo.names, sprintf('%s: files written differ', name));
            for i = 1:numel(fo.names)
                if ~ismember(fo.names{i}, mine), continue, end
                TestExtremeRv.compare_file(tc, RvCmp.read(fullfile(tmp, fo.names{i})), fo.files.(matlab.lang.makeValidName(fo.names{i})), [name '/' fo.names{i}]);
            end
        end
        function s = msg(ME)
            if isempty(ME), s = ''; else, s = [ME.identifier ' ' ME.message]; end
        end
        function skips = gm_skips()
            skips = struct('p_wsrc_big', ['gfortran segmentation fault after the fup line, inside gm_rv. Inference: the source duration ' ...
                'weights of 1e6 give an infinite or NaN duration and so a NaN number of zero crossings, PF_DK80eq2PDF never meets its ' ...
                'convergence test and doubles na past the 10000 elements of its work arrays: undefined behaviour']);
        end
        % ---------------------------------------------------------------------------------------------- unit helpers
        function tf = completed(cid)
            %COMPLETED  True if gfortran completed the case (exit status 0), so that there is a reference result.
            tf = TestExtreme.result(cid).exit == 0;
        end
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function gm_rv_drvr_extreme(tc, gm_case)
            fn = @(tmp) evalc_free(@() gm_rv_drvr(RvCmp.splitlines(RvCmp.read([tmp '/x.ctl'])), tmp, false));
            TestExtremeRv.check_case(tc, 'gm_rv_drvr', gm_case, fn, TestExtremeRv.gm_skips());
        end
        function tmrsk_loop_rv_extreme(tc, loop_case)
            fn = @(tmp) tmrsk_loop_rv_drvr('x.ctl', tmp);
            TestExtremeRv.check_case(tc, 'tmrsk_loop_rv_drvr', loop_case, fn, struct());
        end
        function gm_rv_extreme(tc, gmrv_case)
            cid = gmrv_case;
            if ~TestExtremeRv.completed(cid), return, end   % gfortran did not complete: no reference
            a = TestExtreme.case_args(cid);
            label = a{1}; M = str2double(a{2}); R = str2double(a{3});
            ia = round(str2double(a{4})); idva = round(str2double(a{5})); per = str2double(a{6}); damp = str2double(a{7});
            p = TestExtreme.params(label, false);
            fo = TestExtreme.fortran_lines(cid);
            fup = smsim.get_fup(p.fm, p.akappa, p.amp_cutoff);
            run = smsim.setup_run(p, M, R, 'rrup', 0.0, 'iaorins', ia, 'idva', idva, 'damp', damp);
            if ~isfield(fo, 'gmrv')   % Fortran stopped: the message is on the screen and there is no result line
                ME = [];
                try, evalc('smsim.gm_rv(run, fup, per, smsim.RvCommon());'); catch ME, end
                tc.assertNotEmpty(ME, [cid ': Fortran stopped']);
                tc.verifyEqual(ME.identifier(1:min(end, 17)), 'smsim:FortranStop');
                return
            end
            res = [];
            evalc('res = smsim.gm_rv(run, fup, per, smsim.RvCommon());');
            sc = run.scale;
            extra = struct('rmod', run.rmod, 'f_ff', run.f_ff, 'fa', sc.fa, 'fb', sc.fb, 'am0', sc.am0);
            f = fo.gmrv;
            for k = 1:numel(TestRv.NAMES)
                name = TestRv.NAMES{k};
                if strcmp(name, 'fosc'), continue, end
                if isfield(extra, name), got = extra.(name); else, got = res.(name); end
                if any(strcmp(name, {'gmsim', 'amom0'})), atol = 1e-30; else, atol = TestExtremeRv.FLOOR; end
                TestExtreme.same(tc, got, f(k), TestExtremeRv.PRINT, [cid ' ' name], atol);
            end
        end
        function pf_dk80eq2pdf_extreme(tc, pf_case)
            cid = pf_case;
            if ~TestExtremeRv.completed(cid), return, end   % gfortran aborts: see the class help
            a = cellfun(@str2double, TestExtreme.case_args(cid));
            fo = TestExtreme.fortran_lines(cid).pf;
            [na, pf] = smsim.pf_dk80eq2pdf(a(1), a(2), a(3));
            tc.verifyEqual(na, fo(1), sprintf('%s: na', cid));
            TestExtreme.same(tc, pf, fo(2), TestExtremeRv.PRINT, [cid ' pf']);
        end
        function dk80eq2pdf_extreme(tc, pdf_case)
            cid = pdf_case;
            if ~TestExtremeRv.completed(cid), return, end
            a = cellfun(@str2double, TestExtreme.case_args(cid));
            TestExtreme.same(tc, smsim.dk80eq2pdf(a(1), a(2), a(3)), TestExtreme.fortran_lines(cid).pdf, TestExtremeRv.PRINT, [cid ' pdf'], 1e-30);
        end
        function cl68_numrcl_int_extreme(tc, cl68_case)
            cid = cl68_case;
            if ~TestExtremeRv.completed(cid), return, end   % gfortran does not end (xi = 0): see the class help
            a = cellfun(@str2double, TestExtreme.case_args(cid));
            fo = TestExtreme.fortran_lines(cid);
            if ~isfield(fo, 'cl68')
                ME = [];
                try, evalc('smsim.cl68_numrcl_int(a(1), a(2), a(3));'); catch ME, end
                tc.assertNotEmpty(ME, [cid ': Fortran stopped']);
                tc.verifyEqual(ME.identifier(1:min(end, 17)), 'smsim:FortranStop');
                return
            end
            [res, zup] = smsim.cl68_numrcl_int(a(1), a(2), a(3));
            TestExtreme.same(tc, res, fo.cl68(1), TestExtremeRv.PRINT, [cid ' result'], 1e-30);
            TestExtreme.same(tc, zup, fo.cl68(2), TestExtremeRv.PRINT, [cid ' zup']);
        end
        function get_fup_extreme(tc, fup_case)
            cid = fup_case;
            if ~TestExtremeRv.completed(cid), return, end
            a = cellfun(@str2double, TestExtreme.case_args(cid));
            TestExtreme.same(tc, smsim.get_fup(a(1), a(2), a(3)), TestExtreme.fortran_lines(cid).fup, TestExtremeRv.PRINT, [cid ' fup'], 0);
        end
        function rv_drms_dex_f_extreme(tc, drms_case)
            cid = drms_case;
            if ~TestExtremeRv.completed(cid), return, end
            a = TestExtreme.case_args(cid);
            p = TestExtreme.params(a{1}, false);
            v = cellfun(@str2double, a(2:5));
            got = zeros(1, 2);
            evalc('got = [smsim.rv_drms_dex_f(v(1), v(2), v(3), v(4), p.bt12ena, -9.99), smsim.rv_drms_dex_f(v(1), v(2), v(3), v(4), p.bt12wna, -9.99)];');
            TestExtreme.same(tc, got, TestExtreme.fortran_lines(cid).drms, TestExtremeRv.PRINT, [cid ' drms_dex_f'], 1e-30);
        end
        function rv_bt12_td_rv_extreme(tc, tdrv_case)
            cid = tdrv_case;
            if ~TestExtremeRv.completed(cid), return, end
            a = TestExtreme.case_args(cid);
            p = TestExtreme.params(a{1}, false);
            M = str2double(a{2}); R = str2double(a{3});
            ena = p.bt12ena; wna = p.bt12wna;
            got = zeros(1, 4);
            evalc(['got = [smsim.rv_bt12_td_rv(M, R, ena.td_rv_pga, ena, -9.99), smsim.rv_bt12_td_rv(M, R, ena.td_rv_pgv, ena, -9.99), ' ...
                'smsim.rv_bt12_td_rv(M, R, wna.td_rv_pga, wna, -9.99), smsim.rv_bt12_td_rv(M, R, wna.td_rv_pgv, wna, -9.99)];']);
            TestExtreme.same(tc, got, TestExtreme.fortran_lines(cid).tdrv, TestExtremeRv.PRINT, [cid ' bt12_td_rv'], 1e-30);
        end
    end
end

function evalc_free(f)
%EVALC_FREE  Call f; the screen output goes to the diary of the caller (no capture here).
f();
end
