classdef TestFasTd < matlab.unittest.TestCase
    %TESTFASTD  fas_td_drvr.m (with smsim.fs_td, the port of fs_td.for) against the gfortran-built original, as
    %   test_fas_td_drvr.py and test_fas_td_fs_td.py.
    %   (1) harness/build_fas_td_drvr.sh compiles fas_td_drvr.for and runs it on each control file of harness/fas_td_drvr_ctl
    %   (the answers the program reads from standard input, including the name of the Fourier-spectra file that fs_td asks
    %   for) in reference/data/fas_td_drvr_fortran/<name>/. The MATLAB driver runs the same control file in a temporary folder
    %   and every output file is compared token by token apart from the timing lines: the summary, the response-spectra
    %   columns, the pga/pgv/pgd file, the saved time series and the Fourier-spectra files (every frequency bin: model, last,
    %   E(fas), sqrt(E(fas^2)), ratio and 10^E(log fas)).
    %   (2) fs_td against the Fortran driver harness/test_fas_td_fs_td.for: three params files, three response periods and
    %   nacc_save = 2 (1 for the one-simulation case); data fas_td_fs_td.txt and fas_td_fs_td_<k>.col.
    %   Tolerances: see TOL (units of the last printed digit) and PRINT (relative, the ten printed digits of the reference).
    %   The Python port needed 3e-4 relative plus 3e-4 of the column maximum for the spectra, because numpy's single abs of a
    %   complex number and its float32 log10 and power differ from the C runtime in the last bit; this port forms the modulus
    %   as the C cabsf does and calls the C-runtime log10f and powf.
    properties (Constant)
        CTL = [TestRef.harness() '/fas_td_drvr_ctl']
        FORTRAN = [TestRef.ref() '/fas_td_drvr_fortran']
        TOL = 0
        PRINT = 1e-9
        AMAGS = [5.0 6.0 5.5]
        RS = [20.0 50.0 8.0]
        FILES = {'ena.params', 'ena_n1.params', 'ena_src11.params'}
    end
    properties (TestParameter)
        name = {'ind_psv_avd', 'log_pavd_avd', 'n1_psv', 'nopsv_src3', 'quit_blank_params', 'src11', 'std91_pavd', 'wna_log'}
        k = {1, 2, 3}
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function fas_td_drvr_outputs(tc, name)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            TdCmp.copy_params([TestRef.ref() '/drv1_params'], tmp.Folder);
            lines = TdCmp.splitlines(TdCmp.read([tc.CTL '/' name '.ctl']));
            scr = evalc('fas_td_drvr(lines, tmp.Folder, false);');
            want = TdCmp.output_names([tc.FORTRAN '/' name]);
            tc.assertEqual(TdCmp.output_names(tmp.Folder), want);
            for i = 1:numel(want)
                TdCmp.compare_text(tc, TdCmp.read(fullfile(tmp.Folder, want{i})), TdCmp.read([tc.FORTRAN '/' name '/' want{i}]), ...
                    [name '/' want{i}], struct('rtol', 0, 'print_ulps', tc.TOL));
            end
        end
        function fs_td_against_fortran_driver(tc, k)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            % the reference file is made of three blocks 'case' ... ; read it block by block
            lines = TdCmp.splitlines(TdCmp.read([TestRef.ref() '/fas_td_fs_td.txt']));
            cases = {}; cur = [];
            for i = 1:numel(lines)
                parts = strsplit(strtrim(lines{i}));
                if strcmp(parts{1}, 'case')
                    if ~isempty(cur), cases{end + 1} = cur; end %#ok<AGROW>
                    cur = struct();
                else
                    cur.(parts{1}) = str2double(parts(2:end));
                end
            end
            cases{end + 1} = cur;
            want = cases{k};
            p = smsim.read_params([TestRef.ref() '/drv1_params/' tc.FILES{k}], true);
            run = smsim.setup_run(p, tc.AMAGS(k), tc.RS(k), 'rrup', 0);
            grid = smsim.get_npts_for_td_calcs(p, run);
            tc.assertEqual(grid.npw2, want.npw2(1));
            if k == 2, nacc = 1; else, nacc = 2; end
            con = smsim.Console({sprintf('fas_td_fs_td_%d.col', k)}, false);
            res = smsim.fs_td(p, run, grid, [0.1 0.5 2.0], 0.05, true, nacc, p.nsims, tc.FILES{k}, con, tmp.Folder);
            got = [res.pgasim res.pgasim_std res.pgvsim res.pgvsim_std res.pgdsim res.pgdsim_std res.arias res.arias_std];
            TestRef.assertClose(tc, got, want.scalars, tc.PRINT, 0, 'scalars');   % the reference holds ten digits: measured maximum 3.2e-10
            TestRef.assertClose(tc, res.psvsim, want.psvsim, tc.PRINT, 0, 'psvsim');
            TestRef.assertClose(tc, res.psvsim_std, want.psvsim_std, tc.PRINT, 0, 'psvsim_std');
            tc.verifyEqual(res.acc_save(1:12).', single(want.acc_save));
            sums = {res.acc_save, res.vel_save, res.dis_save};
            for i = 1:3
                % SUM of a REAL array in Fortran accumulates in single in sequence (measured |difference| / sum|x| below 2e-10)
                c = cumsum(single(sums{i}));
                TestRef.assertClose(tc, double(c(end)), want.sums(i), 0, 2e-10 * sum(abs(double(sums{i}))), sprintf('sum %d', i));
            end
            tc.verifyEqual(res.f_fas_td, sprintf('fas_td_fs_td_%d.col', k));
            ref = TdCmp.read([TestRef.ref() sprintf('/fas_td_fs_td_%d.col', k)]);
            got_text = strrep(TdCmp.read(fullfile(tmp.Folder, res.f_fas_td)), ['Parameter file: ' tc.FILES{k}], ...
                ['Parameter file: ../data/drv1_params/' tc.FILES{k}]);
            TdCmp.compare_text(tc, got_text, ref, sprintf('fs_td_%d.col', k), struct('rtol', 0, 'print_ulps', tc.TOL));
        end
        function fork_fourier_spectrum_of_a_series_has_the_dft_modulus(tc)
            % fs_td takes dt*sqrt(npw2)*|fork(acc, -1)|: the modulus of the discrete Fourier transform times dt
            n = 1024; dt = single(0.01);
            y = single(sin((1:n)' * 0.3) + 0.2 * cos((1:n)' * 1.1));
            z = smsim.fork(complex(y, zeros(n, 1, 'single')), -1.0);
            amp = dt * sqrt(single(n)) * smsim.td_cabs(z(1:n / 2 + 1));
            want = double(dt) * abs(fft(double(y)));
            tc.verifyEqual(double(amp), want(1:n / 2 + 1), 'AbsTol', 1e-4, 'RelTol', 1e-4);
        end
    end
end
