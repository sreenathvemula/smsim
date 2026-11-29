classdef TestFasDrvr < matlab.unittest.TestCase
    %TESTFASDRVR  End to end: examples/fas_drvr.m against the gfortran-built original FAS_DRVR.FOR, as test_fas_drvr.py.
    %   harness/build_fas_drvr.sh compiles FAS_DRVR.FOR and runs it on each control file of harness/fas_drvr_ctl (the answers the
    %   program reads from standard input) in reference/data/fas_drvr_fortran/<name>/. Here the MATLAB driver runs the same
    %   control file in a temporary folder that holds the same params files, and every output file is compared with the
    %   Fortran one, token by token (summary file with the write_params echo included, column files with their headings),
    %   apart from the timing lines. The cases cover individual and log-spaced frequencies and periods, several M and R in one
    %   run (re-prompt loop), numsource 3 and 11, default file names, a single period, a WNA params file and the two early
    %   exits (frequency zero, nper above 4).
    %   Tolerance: printed numbers may differ by TOL units of the last printed digit (set from the measured maximum, see the
    %   value of TOL below). The Python port computed the spectra in float64 and needed 1.5 units plus a relative 1e-5.
    properties (Constant)
        CTL = [TestRef.harness() '/fas_drvr_ctl']
        FORTRAN = [TestRef.ref() '/fas_drvr_fortran']
        TOL = 0
    end
    properties (TestParameter)
        name = {'default_params_name', 'ind_freq_psv', 'log_freq_psv', 'nopsv_src11', 'nopsv_src3', 'nper_too_big', 'wna_psv1', 'zero_freq'}
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function fas_drvr_outputs(tc, name)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            TdCmp.copy_params([TestRef.ref() '/drv1_params'], tmp.Folder);
            lines = TdCmp.splitlines(TdCmp.read([tc.CTL '/' name '.ctl']));
            scr = evalc('fas_drvr(lines, tmp.Folder, false);');
            want = TdCmp.output_names([tc.FORTRAN '/' name]);
            tc.assertEqual(TdCmp.output_names(tmp.Folder), want);
            for k = 1:numel(want)
                TdCmp.compare_text(tc, TdCmp.read(fullfile(tmp.Folder, want{k})), TdCmp.read([tc.FORTRAN '/' name '/' want{k}]), ...
                    [name '/' want{k}], struct('rtol', 0, 'print_ulps', tc.TOL));
            end
        end
    end
end
