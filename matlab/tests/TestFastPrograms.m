classdef TestFastPrograms < matlab.unittest.TestCase
    %TESTFASTPROGRAMS  The time-domain and spectrum programs of examples/fast (a_ts_drvr, fas_drvr, fas_td_drvr, gm_td_drvr,
    %   fmrsk_loop_fas_drvr, tmrsk_loop_td_drvr) against the gfortran files of reference/data, as
    %   python/tests/test_fast_programs.py. The cases are those of the tests of the exact programs: the same control files, the
    %   same params files and the same Fortran output files. The fast program must write the same files with the same lines and
    %   the same non-numeric tokens, and every number must agree with the Fortran number to the tolerance next to the program.
    %   A number passes if it differs by at most 1.001 units of its last printed digit (the noise of the printing), or by the
    %   relative tolerance, or, for time series and Fourier spectra ("col" files), by the tolerance times the largest value of
    %   its column. Measured maxima (2026-11-29, relative difference of the tokens that differ by more than a printed unit):
    %   see the comment above each constant. Where Fortran stops (a wrong date, a missing file, an invalid option) the fast
    %   program stops with the same message, because the control logic is that of the exact program.
    properties (Constant)
        % fas_drvr: measured 2.6e-6 (log_freq_psv, float32 against double evaluation of the spectrum), tables only
        REL_FAS = 5e-6
        % fas_td_drvr: tables (measured 0, every number within one printed unit), then series and Fourier spectra (of the column
        % maximum): measured 4.4e-5 (the saved series of log_pavd_avd)
        REL_FASTD = 1e-5
        REL_FASTD_COL = 1e-4
        % gm_td_drvr: tables (SD_sims.out: measured 2.1e-6), saved series (of the column maximum: measured 4.4e-5)
        REL_GMTD = 1e-5
        REL_GMTD_COL = 1e-4
        % fmrsk_loop_fas_drvr: measured 2.9e-7 (fas_wna.col)
        REL_FMRSK = 1e-6
        % tmrsk_loop_td_drvr: measured 7.4e-6 (SD_sims.out of td_longper), 2.6e-7 in the column files
        REL_TMRSK_TD = 2e-5
        % a_ts_drvr summary tables (measured: equal text in all 9 cases), and smc series (measured 6.2e-5 of the file peak, ena_m6;
        % a printed unit of the four-digit smc file is 1e-3 of a value)
        REL_ATS = 1e-5
        REL_ATS_SMC = 1.1e-3
    end
    properties (TestParameter)
        fas_case = {'default_params_name', 'ind_freq_psv', 'log_freq_psv', 'nopsv_src11', 'nopsv_src3', 'nper_too_big', 'wna_psv1', 'zero_freq'}
        fastd_case = {'ind_psv_avd', 'log_pavd_avd', 'n1_psv', 'nopsv_src3', 'quit_blank_params', 'src11', 'std91_pavd', 'wna_log'}
        gmtd_case = {'ind_psv_avd', 'log_pavd_avd', 'n1_psv', 'nopsv_src3', 'quit_blank_params', 'src11_wna', 'std91_pavd', 'wna_log'}
        ats_case = {'box_lowcut_m6', 'box_m5', 'dt01_m6_skip', 'ena_m5', 'ena_m6', 'exp_lowcut_m5', 'gsprd1_m6', 'gsprd2_m6', 'uniform_m5'}
        fmrsk_case = {'fas_freq_ind', 'fas_period_ind', 'fas_freq_log', 'fas_period_log', 'fas_zero', 'fas_wna'}
        fmrsk_stop = {'fas_baddate', 'fas_neg_freq', 'fas_zero_period'}
        td_case = {'td_basic', 'td_full', 'td_nper0', 'td_uniform', 'td_sumname_is_params', 'td_wna', 'td_ofr', 'td_stafford', ...
            'td_staffordc', 'td_longper'}
        td_stop = {'td_baddate', 'td_badperlog', 'td_perneg', 'td_nopars'}
    end
    methods (Static)
        function s = check_files(tc, tag, names, got_dir, want_dir, rel_tol, col_tol)
            %CHECK_FILES  Compare the files in names; rel_tol for tables, col_tol (default rel_tol) for series and spectra.
            if nargin < 7, col_tol = rel_tol; end
            s = struct('rel', 0, 'ulps', 0, 'where', '');
            for k = 1:numel(names)
                fname = names{k};
                want = FastRef.read(fullfile(want_dir, fname));
                got = FastRef.read(fullfile(got_dir, fname));
                col = contains(fname, 'avd') || contains(want, 'freq(hz)');
                ignore = zeros(0, 2);
                if contains(want, 'freq(hz)'), ignore = [4 11]; end   % ratio E(fa^2)^1/2 / E(fa) of the f = 0 bin: round-off over round-off
                norm = ''; tol = rel_tol;
                if col, norm = 'col'; tol = col_tol; end
                d = FastRef.diff_stats(got, want, [tag '/' fname], norm, ignore);
                if d.rel > s.rel, s = d; s.where = [fname ' ' d.where]; end
                tc.verifyLessThanOrEqual(d.rel, tol, sprintf('%s/%s: relative difference %.3g above %.3g (%s)', tag, fname, d.rel, tol, d.where));
            end
            tc.log(1, sprintf('MEASURED %s: largest relative difference %.3g (%s), largest in printed units %.3g', tag, s.rel, s.where, s.ulps));
        end
        function ds = driver_case(tc, fn, ctl_dir, name, fortran_dir, rel_tol, col_tol)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            FastRef.stage_params(tmp);
            lines = FastRef.splitlines(FastRef.read([ctl_dir '/' name '.ctl']));
            evalc('FastRef.call(fn, lines, tmp, false);');
            want = FastRef.output_names([fortran_dir '/' name]);
            tc.assertEqual(FastRef.output_names(tmp), want);
            ds = TestFastPrograms.check_files(tc, [fn ' ' name], want, tmp, [fortran_dir '/' name], rel_tol, col_tol);
        end
        function ds = loop_case(tc, fn, group, name, rel_tol)
            hdir = [FastRef.harness() '/loops_ctl'];
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            FastRef.copy_inputs([hdir '/inputs'], tmp);
            copyfile([hdir '/' group '/' name '.ctl'], tmp);
            ME = [];
            try
                evalc('FastRef.call(fn, [name ''.ctl''], tmp)');
            catch ME
            end
            fo = [FastRef.ref() '/loops/' group '/' name];
            if nargout > 1 || contains(name, {'baddate', 'badperlog', 'perneg', 'nopars', 'neg_freq', 'zero_period'})
                FastRef.check_stop(tc, ME, [fo '/screen.txt']);
            else
                tc.assertEmpty(ME, ['the run stopped: ' TestFastPrograms.msg(ME)]);
            end
            inputs = [FastRef.list_names([hdir '/inputs']) {[name '.ctl'], 'screen.txt'}];
            d = dir(fo);
            want = sort({d(~[d.isdir]).name});
            want = want(~ismember(want, inputs));
            d = dir(tmp);
            got = sort({d(~[d.isdir]).name});
            got = got(~ismember(got, inputs));
            tc.verifyEqual(got, want, sprintf('%s/%s: files written', group, name));
            TestFastPrograms.check_files(tc, [fn ' ' name], want(ismember(want, got)), tmp, fo, rel_tol);
        end
        function m = msg(ME)
            m = '';
            if ~isempty(ME), m = ME.message; end
        end
    end
    methods (Test)
        function fas_drvr(tc, fas_case)
            TestFastPrograms.driver_case(tc, 'fas_drvr', [FastRef.harness() '/fas_drvr_ctl'], fas_case, ...
                [FastRef.ref() '/fas_drvr_fortran'], tc.REL_FAS, tc.REL_FAS);
        end
        function fas_td_drvr(tc, fastd_case)
            TestFastPrograms.driver_case(tc, 'fas_td_drvr', [FastRef.harness() '/fas_td_drvr_ctl'], fastd_case, ...
                [FastRef.ref() '/fas_td_drvr_fortran'], tc.REL_FASTD, tc.REL_FASTD_COL);
        end
        function gm_td_drvr(tc, gmtd_case)
            TestFastPrograms.driver_case(tc, 'gm_td_drvr', [FastRef.harness() '/gm_td_drvr_ctl'], gmtd_case, ...
                [FastRef.ref() '/gm_td_drvr_fortran'], tc.REL_GMTD, tc.REL_GMTD_COL);
        end
        function fmrsk_loop_fas_drvr(tc, fmrsk_case)
            TestFastPrograms.loop_case(tc, 'fmrsk_loop_fas_drvr', 'fmrsk_fas', fmrsk_case, tc.REL_FMRSK);
        end
        function fmrsk_loop_fas_drvr_stop(tc, fmrsk_stop)
            TestFastPrograms.loop_case(tc, 'fmrsk_loop_fas_drvr', 'fmrsk_fas', fmrsk_stop, tc.REL_FMRSK);
        end
        function tmrsk_loop_td_drvr(tc, td_case)
            TestFastPrograms.loop_case(tc, 'tmrsk_loop_td_drvr', 'tmrsk_td', td_case, tc.REL_TMRSK_TD);
        end
        function tmrsk_loop_td_drvr_stop(tc, td_stop)
            TestFastPrograms.loop_case(tc, 'tmrsk_loop_td_drvr', 'tmrsk_td', td_stop, tc.REL_TMRSK_TD);
        end
        function a_ts_drvr(tc, ats_case)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            TestFastPrograms.stage_ats(tmp);
            copyfile([FastRef.harness() '/a_ts_drvr_ctl/' ats_case '.ctl'], fullfile(tmp, 'a_ts_drvr.ctl'));
            res = [];
            evalc('res = FastRef.call(''a_ts_drvr'', fullfile(tmp, ''a_ts_drvr.ctl''), tmp);');
            fo = [FastRef.ref() '/ats_fortran/' ats_case];
            d = FastRef.diff_files(res.sum_file, [fo '/a_ts_drvr.sum'], [ats_case '/summary']);
            tc.log(1, sprintf('MEASURED a_ts_drvr %s summary: relative %.3g (%s), printed units %.3g', ats_case, d.rel, d.where, d.ulps));
            tc.verifyLessThanOrEqual(d.rel, tc.REL_ATS, 'summary file');
            want = dir([fo '/*.smc']);
            worst = 0;
            for k = 1:numel(want)
                a = TestFastPrograms.read_smc_data(fullfile(tmp, want(k).name));
                b = TestFastPrograms.read_smc_data([fo '/' want(k).name]);
                tc.assertEqual(numel(a), numel(b), want(k).name);
                e = max(abs(a - b)) / max(abs(b));
                worst = max(worst, e);
                tc.verifyLessThanOrEqual(e, tc.REL_ATS_SMC, want(k).name);
            end
            tc.log(1, sprintf('MEASURED a_ts_drvr %s smc series: %.3g of the file peak', ats_case, worst));
        end
    end
    methods (Static)
        function stage_ats(tmp)
            v = dir([FastRef.ref() '/variants/*']);
            for i = 1:numel(v)
                if ~v(i).isdir, copyfile(fullfile(v(i).folder, v(i).name), tmp); end
            end
            copyfile([FastRef.ref() '/ena_abs_pars.params'], tmp);
            r = dir([FastRef.ref() '/smsim_inputs/run_ena/*']);
            for i = 1:numel(r)
                if ~r(i).isdir, copyfile(fullfile(r(i).folder, r(i).name), tmp); end
            end
        end
        function y = read_smc_data(path)
            lines = FastRef.splitlines(FastRef.read(path));
            ints = zeros(1, 48);
            for i = 0:5
                for k = 0:7, ints(i * 8 + k + 1) = str2double(lines{12 + i}(10 * k + 1:10 * k + 10)); end
            end
            ncomm = ints(16);
            y = [];
            for i = 28 + ncomm:numel(lines)
                ln = lines{i};
                for k = 0:10:numel(ln) - 1
                    f = ln(k + 1:min(numel(ln), k + 10));
                    if ~isempty(strtrim(f)), y(end + 1) = str2double(f); end %#ok<AGROW>
                end
            end
        end
    end
end
