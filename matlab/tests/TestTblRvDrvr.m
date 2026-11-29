classdef TestTblRvDrvr < matlab.unittest.TestCase
    %TESTTBLRVDRVR  examples/tbl_rv_drvr.m against the gfortran-built original tbl_rv_drvr.for, as test_tbl_rv_drvr.py, and
    %   bjfv1v2f, cubic and spinsf against reference/harness/test_tbl_rv_units.for (test_tbl_rv_units.py).
    %   reference/harness/build_tbl_rv_drvr.sh compiles tbl_rv_drvr.for and runs it on each control file of
    %   reference/harness/tbl_rv_drvr_ctl in reference/data/tbl_rv_drvr_fortran/<name>/ (copy of the params files, the control
    %   file as tbl_rv_drvr.ctl, an empty line on standard input = default control file name). The MATLAB driver runs the
    %   same files in a temporary folder and every output file (summary with the write_params echo, one table per period)
    %   is compared token by token, apart from the timing lines. Cases: pga, pgv and PSA in g for three magnitudes; Sd
    %   and pga in cgs with V1 = 0; PSV; PSA in cgs with the two-corner source; an illegal i_type_rs (log10 of zero prints
    %   -Inf); a control file with the wrong date.
    %   Fortran rmod_calc is called with the amag of the previous call (stale), which the port reproduces. Tolerance: none,
    %   every token is the same text as in Fortran. The unit tests use 1e-9 (the 10 printed digits of the reference), as
    %   the functions are REAL operations in the Fortran order.
    properties (TestParameter)
        case_name = TestTblRvDrvr.case_names()
    end
    methods (Static)
        function c = case_names()
            d = dir([TestRef.harness() '/tbl_rv_drvr_ctl/*.ctl']);
            c = sort(cellfun(@(s) s(1:end - 4), {d.name}, 'UniformOutput', false));
        end
        function v = rows(tag)
            txt = RvCmp.splitlines(RvCmp.read([TestRef.ref() '/tbl_rv_units.txt']));
            v = [];
            for i = 1:numel(txt)
                t = strsplit(strtrim(txt{i}));
                if strcmp(t{1}, tag), v(end + 1, :) = str2double(t(2:end)); end %#ok<AGROW>
            end
        end
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function tbl_rv_drvr(tc, case_name)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            fo = [TestRef.ref() '/tbl_rv_drvr_fortran/' case_name];
            pf = RvCmp.list_names([TestRef.ref() '/drv1_params']);
            for i = 1:numel(pf), copyfile([TestRef.ref() '/drv1_params/' pf{i}], tmp); end
            TestRef.stage_pars(tmp);
            copyfile([TestRef.harness() '/tbl_rv_drvr_ctl/' case_name '.ctl'], [tmp '/tbl_rv_drvr.ctl']);
            sf = [TestRef.harness() '/tbl_rv_drvr_ctl/' case_name '.stdin'];
            if isfile(sf), stdin = RvCmp.splitlines(RvCmp.read(sf)); else, stdin = {''}; end
            ME = [];
            try
                evalc('tbl_rv_drvr(stdin, tmp, false)');
            catch ME
            end
            if strcmp(case_name, 'wrong_date')
                tc.assertNotEmpty(ME, 'the run did not stop');
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Value');
                tc.verifyTrue(contains(RvCmp.read([fo '/screen.txt']), strtrim(ME.message)));
            else
                tc.assertEmpty(ME, 'the run stopped');
            end
            inputs = [RvCmp.list_names([TestRef.ref() '/drv1_params']) {'tbl_rv_drvr.ctl', 'stdin.txt', 'screen.txt'} ...
                {'bt15_ena_scr_trms4osc.dk_rms2pk.pars', 'bt15_wna_acr_trms4osc.dk_rms2pk.pars'}];
            want = RvCmp.output_files(fo, inputs, {});
            got = RvCmp.output_files(tmp, inputs, {});
            tc.assertEqual(got, want, 'files written');
            for i = 1:numel(want)
                RvCmp.compare_text(tc, RvCmp.read(fullfile(tmp, want{i})), RvCmp.read([fo '/' want{i}]), [case_name '/' want{i}], 0);
            end
        end
        function cubic(tc)
            rows = TestTblRvDrvr.rows('cubic');
            pers = [-1.0 0.0 0.01 0.05 0.1 0.15 0.5 1.0 1.9 2.0 2.5 5.0 10.0 0.099] + 2.0;
            tc.assertEqual(size(rows, 1), numel(pers));
            got = arrayfun(@(p) smsim.cubic(p), pers);
            TestRef.assertClose(tc, got, rows(:, 1)', 1e-9, 0, 'cubic');
        end
        function bjfv1v2f(tc)
            % The grid: 14 periods and 6 (V1, V2) pairs, each row per, v1, v2, value.
            rows = TestTblRvDrvr.rows('bjf');
            tc.assertEqual(size(rows, 1), 14 * 6);
            got = arrayfun(@(k) smsim.bjfv1v2f(rows(k, 1), rows(k, 2), rows(k, 3)), 1:size(rows, 1));
            TestRef.assertClose(tc, got, rows(:, 4)', 1e-9, 0, 'bjfv1v2f');
            % branches: pga value, per < 0.1 uses cubic(0.1), per > 2 uses cubic(2.0), v = 0 gives 1
            TestRef.assertClose(tc, smsim.bjfv1v2f(0.0, 310.0, 760.0), 10 ^ (log10(760 / 310) * -0.371), 1e-5, 0, 'pga');
            tc.verifyEqual(smsim.bjfv1v2f(0.05, 310.0, 760.0), smsim.bjfv1v2f(0.1, 310.0, 760.0));
            tc.verifyEqual(smsim.bjfv1v2f(5.0, 310.0, 760.0), smsim.bjfv1v2f(2.0, 310.0, 760.0));
            tc.verifyTrue(smsim.bjfv1v2f(1.0, 0.0, 760.0) == 1.0 && smsim.bjfv1v2f(1.0, 310.0, 0.0) == 1.0);
        end
        function spinsf(tc)
            rows = TestTblRvDrvr.rows('spinsf');
            tc.assertEqual(size(rows, 1), 24);
            got = arrayfun(@(k) smsim.spinsf(rows(k, 1), rows(k, 2), rows(k, 3), rows(k, 4), rows(k, 5), rows(k, 6)), 1:24);
            TestRef.assertClose(tc, got, rows(:, 7)', 1e-9, 0, 'spinsf');
        end
    end
end
