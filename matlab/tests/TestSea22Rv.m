classdef TestSea22Rv < matlab.unittest.TestCase
    %TESTSEA22RV  tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params against the gfortran build, as test_sea22_rv.py.
    %   Control files in reference/harness/loops_ctl/sea22 cover the five loop orders, the subset and the full output,
    %   log-spaced and listed periods, magnitudes, k0 and distances, the special periods -1, 0, -2 and -3 (the lines for
    %   perosc < 0 have no isample column in this program), stress from the params file (Stafford models, stress model 3,
    %   so the stressc that the program prints is the one the previous call stored), the Rjb-to-Rrup cases, and the STOPs
    %   (bad loop order, missing sample file). The sample file Sea_Q0_na_nb_ng_samples.csv has four samples. The Q
    %   parameters of each sample replace those of the params file (fr1 = -1). Tolerance: none, as in TestTmrskRv.
    properties (TestParameter)
        case_name = {'sea_stkmr', 'sea_sktmr_full', 'sea_sktrm', 'sea_skmrt', 'sea_ktmrs', 'sea_logperiods'}
        stop_name = {'sea_badorder', 'sea_nosamples'}
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function test_case(tc, case_name)
            [ME, tmp] = RvCmp.run_loop_case(@tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params, 'sea22', case_name);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            tc.assertEmpty(ME, 'the run stopped');
            RvCmp.compare_loop_case(tc, 'sea22', case_name, tmp, 0);
        end
        function test_stop(tc, stop_name)
            [ME, tmp] = RvCmp.run_loop_case(@tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params, 'sea22', stop_name);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            RvCmp.check_stop(tc, ME, 'sea22', stop_name);
            RvCmp.compare_loop_case(tc, 'sea22', stop_name, tmp, 0);
        end
    end
end
