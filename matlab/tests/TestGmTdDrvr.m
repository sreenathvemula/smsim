classdef TestGmTdDrvr < matlab.unittest.TestCase
    %TESTGMTDDRVR  End to end: examples/gm_td_drvr.m against the gfortran-built original gm_td_drvr.for, as
    %   test_gm_td_drvr.py. harness/build_gm_td_drvr.sh compiles gm_td_drvr.for and runs it on each control file of
    %   harness/gm_td_drvr_ctl (the answers the program reads from standard input) in reference/data/gm_td_drvr_fortran/<name>/,
    %   a folder that holds copies of the params files (ENA with dt 0.01 and 3 simulations; variants with one simulation,
    %   numsource 3 and 11; the WNA file). The MATLAB driver runs the same control file in a temporary folder and every output
    %   file is compared with the Fortran one, token by token, apart from the timing lines: the summary (banner, write_params
    %   echo, one block per M and R), the response-spectra columns, the pga/pgv/pgd file, the saved time series and
    %   SD_sims.out. The cases cover individual, standard (91) and log-spaced periods, several M and R per run, default file
    %   names, saved time series, no response spectra (numsource 3), one simulation, numsource 11, WNA parameters and a blank
    %   params name (quits).
    %   Tolerance: printed numbers may differ by TOL units of the last printed digit (see TOL). The Python port needed a
    %   relative 3e-4 plus 1.5 units because its series differed from Fortran by 6e-7 of their peak; the MATLAB series
    %   equal the Fortran series bit for bit.
    properties (Constant)
        CTL = [TestRef.harness() '/gm_td_drvr_ctl']
        FORTRAN = [TestRef.ref() '/gm_td_drvr_fortran']
        TOL = 0
    end
    properties (TestParameter)
        name = {'ind_psv_avd', 'log_pavd_avd', 'n1_psv', 'nopsv_src3', 'quit_blank_params', 'src11_wna', 'std91_pavd', 'wna_log'}
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function gm_td_drvr_outputs(tc, name)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            TdCmp.copy_params([TestRef.ref() '/drv1_params'], tmp.Folder);
            lines = TdCmp.splitlines(TdCmp.read([tc.CTL '/' name '.ctl']));
            scr = evalc('gm_td_drvr(lines, tmp.Folder, false);');
            want = TdCmp.output_names([tc.FORTRAN '/' name]);
            tc.assertEqual(TdCmp.output_names(tmp.Folder), want);
            for k = 1:numel(want)
                TdCmp.compare_text(tc, TdCmp.read(fullfile(tmp.Folder, want{k})), TdCmp.read([tc.FORTRAN '/' name '/' want{k}]), ...
                    [name '/' want{k}], struct('rtol', 0, 'print_ulps', tc.TOL));
            end
        end
        function psv_of_every_simulation_and_sd_sims_file(tc)
            %PSV_OF_EVERY_SIMULATION_AND_SD_SIMS_FILE  gm_td returns psv4 (one row per simulation) and the averages are those of
            %   psv4. SD_sims.out is written only when a path is given (compared with Fortran in TestTdStages and TestTmrskTd).
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            p = smsim.read_params([TestRef.ref() '/drv1_params/ena.params'], true);
            run = smsim.setup_run(p, 5.0, 20.0, 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            per = [0.1 0.5 2.0];
            a = smsim.gm_td(p, run, grid, smsim.Rng(smsim.iseed_from_seed(p.seed)), per, 0.05, true, 2);
            out = fullfile(tmp.Folder, 'SD_sims.out');
            b = smsim.gm_td(p, run, grid, smsim.Rng(smsim.iseed_from_seed(p.seed)), per, 0.05, true, 2, p.nsims, out);
            tc.verifyEqual(size(a.psv4), [p.nsims 3]);
            tc.verifyTrue(isequal(a, b));
            tc.verifyEqual(a.psvsim(:), mean(double(a.psv4), 1).', 'RelTol', 1e-6);
            first = TdCmp.splitlines(TdCmp.read(out));
            tc.verifyTrue(startsWith(first{1}, ' isim    SD__0.100    SD__0.500    SD__2.000'));
        end
    end
end
