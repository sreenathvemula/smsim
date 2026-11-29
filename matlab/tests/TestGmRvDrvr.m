classdef TestGmRvDrvr < matlab.unittest.TestCase
    %TESTGMRVDRVR  End to end: examples/gm_rv_drvr.m against the gfortran-built gm_rv_drvr, as test_gm_rv_drvr.py.
    %   The control files in reference/harness/gm_rv_drvr_ctl hold the answers both programs read from standard input (ENA,
    %   M 5 and 6 at 20 km with individual periods; M 6 at 100 km and M 5 at 5 km with log-spaced periods and the
    %   pga/pgv/pgd file; PGx only). build_gm_rv_drvr.sh compiles gm_rv_drvr.for, runs it on each control file and leaves
    %   the files in reference/data/gmrv_fortran/<name>/. Here the MATLAB driver runs the same control file in a
    %   temporary folder and every token of every output file is compared (date, time and elapsed lines excluded).
    %   Tolerance: none, every token is the same text as in Fortran (the moments, peak factors and BT12 factors are REAL
    %   operations in the Fortran order).
    properties (TestParameter)
        case_name = {'ind', 'logsp', 'nospec', 'dots', 'retry', 'long_names'}
    end
    methods (Static)
        function files = case_files(name)
            switch name
                case 'ind', files = {'ind.sum', 'ind_m5.col', 'ind_m6.col'};
                case 'logsp', files = {'logsp.sum', 'logsp_m6.col', 'logsp_m6_pavd.col', 'logsp_m5.col', 'logsp_m5_pavd.col'};
                case 'nospec', files = {'nospec.sum'};
                case 'dots'   % default file names built from a params file name with several dots, for rmod in every range of
                    % the name format (< 10, < 100, < 1000, < 10000, >= 10000 km; the last is outside the BT tables, so
                    % gm_rv returns ynull and the later columns show stale COMMON values)
                    files = {'ena.v2.test.gmrv.sum', 'ena.v2.test.m5.00r005.4_rs.rv.col', 'ena.v2.test.m5.00r050.0_rs.rv.col', ...
                        'ena.v2.test.m6.00r300.1_rs.rv.col', 'ena.v2.test.m6.00r02000_rs.rv.col', 'ena.v2.test.m5.00r12000_rs.rv.col'};
                case 'long_names'   % params file name of 93 characters: the default column file name has 108 characters
                    stem = ['ena.long_params_file_name.' repmat('n', 1, 60)];
                    files = {[stem '.gmrv.sum'], [stem '.m5.00r005.4_rs.rv.col']};
                case 'retry'   % the params file name is asked again after a missing file; default names including the pga file
                    files = {'retry.sum', 'ena.v2.test.m6.00r020.8_rs.rv.col', 'ena.v2.test.m6.00r020.8_pavd.rv.col'};
            end
        end
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function whole_files(tc, case_name)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            TestRef.stage_ena_rv_params(tmp);   % a file name with several dots, and the pars files it names
            ctl = RvCmp.splitlines(RvCmp.read([TestRef.harness() '/gm_rv_drvr_ctl/' case_name '.ctl']));
            if strcmp(case_name, 'long_names'), TestRef.stage_ena_rv_params(tmp, strtrim(ctl{2})); end
            evalc('gm_rv_drvr(ctl, tmp, false)');
            files = TestGmRvDrvr.case_files(case_name);
            for i = 1:numel(files)
                tc.assertTrue(isfile(fullfile(tmp, files{i})), ['the driver did not write ' files{i}]);
                RvCmp.compare_text(tc, RvCmp.read(fullfile(tmp, files{i})), ...
                    RvCmp.read([TestRef.ref() '/gmrv_fortran/' case_name '/' files{i}]), files{i}, 0);
            end
        end
        function col_header_and_names(tc)
            % Column headings and the stem names agree with Fortran text for text (blank-padded fields included).
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            TestRef.stage_ena_rv_params(tmp);
            ctl = RvCmp.splitlines(RvCmp.read([TestRef.harness() '/gm_rv_drvr_ctl/ind.ctl']));
            evalc('gm_rv_drvr(ctl, tmp, false)');
            py = RvCmp.splitlines(RvCmp.read(fullfile(tmp, 'ind_m5.col')));
            fo = RvCmp.splitlines(RvCmp.read([TestRef.ref() '/gmrv_fortran/ind/ind_m5.col']));
            tc.verifyEqual(strtrim(py{1}), strtrim(fo{1}));
            tc.verifyEqual(py{2}, fo{2});
        end
    end
end
