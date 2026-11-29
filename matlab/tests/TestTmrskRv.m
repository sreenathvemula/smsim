classdef TestTmrskRv < matlab.unittest.TestCase
    %TESTTMRSKRV  tmrsk_loop_rv_drvr (examples/tmrsk_loop_rv_drvr.m) against the gfortran build of the original program,
    %   as test_tmrsk_rv.py.
    %   The control files in reference/harness/loops_ctl/tmrsk_rv exercise every loop order (SKTMR, SKTRM, STKMR, SKMRT,
    %   KTMRS), the subset and the full output, log-spaced and individual periods, magnitudes, k0, distances and stresses,
    %   k0 and stress from the params file, the Rjb-to-Rrup cases 0, 1 and 2 (both CY14 mechanisms), the special periods -1
    %   (PGV), 0 (PGA), -2 and -3, other params files (WNA with and without finite-fault factor, two Stafford models with
    %   stress model 3 and Q with fr1 < 0, ofr, ena with a different k0) and the places where Fortran STOPs (wrong date,
    %   missing params file, bad loop order, bad period). build_tmrsk_rv.sh compiles the original source and writes
    %   reference/data/loops/tmrsk_rv/<case>/. Every output file of a case is compared token by token.
    %   Tolerance: none (the same text as Fortran). Python allowed one unit of the last printed digit and 42 tokens used it.
    properties (TestParameter)
        case_name = {'sktmr_less', 'perosc_all', 'perosc_all_full', 'sktrm_full', 'stkmr_params_stress', 'skmrt_rs', 'ktmrs', ...
            'wna_params', 'wna_xfff', 'stafford_optimal', 'stafford_convenience', 'ena_k006', 'ofr', 'sumname_is_params', ...
            'colname_is_params'}
        stop_name = {'badorder', 'badperosc', 'baddate', 'noparams'}
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function test_case(tc, case_name)
            [ME, tmp] = RvCmp.run_loop_case(@tmrsk_loop_rv_drvr, 'tmrsk_rv', case_name);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            tc.assertEmpty(ME, 'the run stopped');
            RvCmp.compare_loop_case(tc, 'tmrsk_rv', case_name, tmp, 0);
        end
        function test_stop(tc, stop_name)
            % Where Fortran STOPs, the port stops with the same message, and the files hold the same text.
            [ME, tmp] = RvCmp.run_loop_case(@tmrsk_loop_rv_drvr, 'tmrsk_rv', stop_name);
            cl = onCleanup(@() RvCmp.rm(tmp)); %#ok<NASGU>
            RvCmp.check_stop(tc, ME, 'tmrsk_rv', stop_name);
            RvCmp.compare_loop_case(tc, 'tmrsk_rv', stop_name, tmp, 0);
        end
    end
end
