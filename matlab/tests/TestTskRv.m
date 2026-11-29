classdef TestTskRv < matlab.unittest.TestCase
    %TESTTSKRV  TSKfromLoop_MRfromFile_rv_drvr (examples/TSKfromLoop_MRfromFile_rv_drvr.m) against the gfortran build of the
    %   original program, as test_tsk_rv.py.
    %   Control files in reference/harness/loops_ctl/tsk cover the six loop orders (KST, KTS, SKT, STK, TKS, TSK), the
    %   special periods -1, 0, -2, -3, log-spaced periods with and without PGV and PGA, k0 and stress from the params file,
    %   from log-spaced and from listed values, the Rjb-to-Rrup cases 0, 1 and 2, the subset and the full output, and the
    %   STOPs (wrong date, bad loop order) and the run-time error of a missing M and R file. The M and R file is
    %   MandRexampleFile.txt (two pairs). Tolerance: none (the same text as Fortran), as in TestTmrskRv.
    properties (TestParameter)
        case_name = {'tsk_kst', 'tsk_kts', 'tsk_skt', 'tsk_stk', 'tsk_tks', 'tsk_tsk', 'tsk_perosc', 'tsk_log_params', ...
            'tsk_log_stress'}
        stop_name = {'tsk_baddate', 'tsk_badorder'}
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function test_case(tc, case_name)
            [ME, tmp] = RvCmp.run_loop_case(@TSKfromLoop_MRfromFile_rv_drvr, 'tsk', case_name);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            tc.assertEmpty(ME, 'the run stopped');
            RvCmp.compare_loop_case(tc, 'tsk', case_name, tmp, 0);
        end
        function test_stop(tc, stop_name)
            [ME, tmp] = RvCmp.run_loop_case(@TSKfromLoop_MRfromFile_rv_drvr, 'tsk', stop_name);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            RvCmp.check_stop(tc, ME, 'tsk', stop_name);
            RvCmp.compare_loop_case(tc, 'tsk', stop_name, tmp, 0);
        end
        function test_missing_mr_file(tc)
            % gfortran creates the empty file (open status unknown) and fails reading its header line (exit status 2).
            [ME, tmp] = RvCmp.run_loop_case(@TSKfromLoop_MRfromFile_rv_drvr, 'tsk', 'tsk_nomrfile');
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            tc.assertNotEmpty(ME);
            tc.verifyEqual(ME.identifier, 'smsim:Records:eof');
            tc.verifyTrue(contains(RvCmp.read([TestRef.ref() '/loops/tsk/tsk_nomrfile/screen.txt']), 'End of file'));
            RvCmp.compare_loop_case(tc, 'tsk', 'tsk_nomrfile', tmp, 0);
        end
    end
end
