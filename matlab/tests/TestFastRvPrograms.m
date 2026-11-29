classdef TestFastRvPrograms < matlab.unittest.TestCase
    %TESTFASTRVPROGRAMS  The random-vibration programs of examples/fast (gm_rv_drvr, tbl_rv_drvr, tmrsk_loop_rv_drvr,
    %   TSKfromLoop_MRfromFile_rv_drvr, tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params) against the gfortran files of
    %   reference/data, as the RV part of python/tests/test_fast_programs.py. Same cases, control files and Fortran files as the
    %   tests of the exact programs. A number passes if it differs from the Fortran number by at most 1.001 units of its last
    %   printed digit or by the relative tolerance below. The fast moments are converged integrals and Fortran's odeint stops at
    %   eps_int = 1e-5, so the differences are the error of the Fortran integral, amplified in the quantities built on deltay
    %   (see TestRvFast). Measured maxima are logged by every test (run with a verbosity of 3 to see them) and are in the
    %   comment above each constant.
    properties (Constant)
        % gm_rv_drvr, all cases but dots: measured 9.3e-5 (logsp.sum); dots: measured 5.9e-3 (PGD of M 5 at 12000 km, where the
        % moments are converged integrals and Fortran's odeint stops at eps_int = 1e-5)
        REL_GMRV = 2e-4
        REL_GMRV_DOTS = 8e-3
        % tbl_rv_drvr: measured 1.0e-3 (tbl_1p00.tbl of pga_pgv_psa)
        REL_TBL = 2e-3
        % tmrsk_loop_rv_drvr: measured 5.9e-4 (wna_params.col: deltay and the quantities built on it)
        REL_RV = 1.2e-3
        % TSKfromLoop_MRfromFile_rv_drvr: measured 3.5e-4 (tsk_log_params.col)
        REL_TSK = 7e-4
        % Sea22 driver: measured 4.0e-3 (sea_sktmr_full.col, columns dk-delta and avib_lp99, which amplify the moment error)
        REL_SEA = 8e-3
    end
    properties (TestParameter)
        gmrv_case = {'ind', 'logsp', 'nospec', 'dots', 'retry', 'long_names'}
        tbl_case = TestFastRvPrograms.tbl_cases()
        rv_case = {'sktmr_less', 'perosc_all', 'perosc_all_full', 'sktrm_full', 'stkmr_params_stress', 'skmrt_rs', 'ktmrs', ...
            'wna_params', 'wna_xfff', 'stafford_optimal', 'stafford_convenience', 'ena_k006', 'ofr', 'sumname_is_params', ...
            'colname_is_params'}
        rv_stop = {'badorder', 'badperosc', 'baddate', 'noparams'}
        tsk_case = {'tsk_kst', 'tsk_kts', 'tsk_skt', 'tsk_stk', 'tsk_tks', 'tsk_tsk', 'tsk_perosc', 'tsk_log_params', 'tsk_log_stress'}
        tsk_stop = {'tsk_baddate', 'tsk_badorder'}
        sea_case = {'sea_stkmr', 'sea_sktmr_full', 'sea_sktrm', 'sea_skmrt', 'sea_ktmrs', 'sea_logperiods'}
        sea_stop = {'sea_badorder', 'sea_nosamples'}
        prog_block_case = {'tsk_skt_osc', 'tsk_skt_all_full', 'tsk_kst_mixed', 'sea_skmrt_all_less', 'sea_skmrt_all_full', 'sea_skmrt_mixed'}
        tbl_block_case = {'pga_pgv_psa', 'psa_cgs_src11', 'psv_cgs_src3', 'sd_cgs_wna'}
        block_case = {'osc_less', 'pgvpga_less', 'pgvpga_full', 'mixed_full', 'mixed_less', 'wna_full', 'ofr_full', 'ena_k006_full', ...
            'stafford_full', 'stress_params_full'}
    end
    properties (Constant)
        % loop block against point by point: the block integrates on its own grids (smsim.rv_moments_osc) and the points on the
        % shared grid, which differ by 1e-9 of the moments, so a printed digit differs in a few places. Measured maxima are logged.
        REL_BLOCK = 2e-6
    end
    methods (Static)
        function c = tbl_cases()
            d = dir([FastRef.harness() '/tbl_rv_drvr_ctl/*.ctl']);
            c = sort(cellfun(@(s) s(1:end - 4), {d.name}, 'UniformOutput', false));
        end
        function loop_case(tc, fn, group, name, rel_tol, expect_stop)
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
            if expect_stop
                FastRef.check_stop(tc, ME, [fo '/screen.txt']);
            else
                tc.assertEmpty(ME, TestFastRvPrograms.msg(ME));
            end
            inputs = [FastRef.list_names([hdir '/inputs']) {[name '.ctl'], 'screen.txt'}];
            d = dir(fo); want = sort({d(~[d.isdir]).name}); want = want(~ismember(want, inputs));
            d = dir(tmp); got = sort({d(~[d.isdir]).name}); got = got(~ismember(got, inputs));
            tc.verifyEqual(got, want, sprintf('%s/%s: files written', group, name));
            TestFastRvPrograms.check_files(tc, [fn ' ' name], want(ismember(want, got)), tmp, fo, rel_tol);
        end
        function check_files(tc, tag, names, got_dir, want_dir, tol)
            worst = struct('rel', 0, 'ulps', 0, 'where', '');
            for k = 1:numel(names)
                d = FastRef.diff_stats(FastRef.read(fullfile(got_dir, names{k})), FastRef.read(fullfile(want_dir, names{k})), [tag '/' names{k}]);
                if d.rel > worst.rel, worst = d; worst.where = [names{k} ' ' d.where]; end
                tc.verifyLessThanOrEqual(d.rel, tol, sprintf('%s/%s: relative difference %.3g above %.3g (%s)', tag, names{k}, d.rel, tol, d.where));
            end
            tc.log(1, sprintf('MEASURED %s: largest relative difference %.3g (%s), largest in printed units %.3g', tag, worst.rel, worst.where, worst.ulps));
        end
        function folder = run_tbl(tbl_case, no_block)
            %RUN_TBL  Run tbl_rv_drvr on a control file of the tests in a new folder; no_block true sets SMSIM_NO_BLOCK.
            folder = tempname(); mkdir(folder);
            FastRef.stage_params(folder);
            copyfile([FastRef.harness() '/tbl_rv_drvr_ctl/' tbl_case '.ctl'], [folder '/tbl_rv_drvr.ctl']);
            old = getenv('SMSIM_NO_BLOCK');
            if no_block, setenv('SMSIM_NO_BLOCK', '1'); else, setenv('SMSIM_NO_BLOCK', ''); end
            restore = onCleanup(@() setenv('SMSIM_NO_BLOCK', old)); %#ok<NASGU>
            stdin = {blanks(0)}; evalc('FastRef.call(''tbl_rv_drvr'', stdin, folder, false)');
        end
        function folder = run_gmrv(gmrv_case, no_block)
            %RUN_GMRV  Run gm_rv_drvr on the control lines of a case in a new folder; no_block true sets SMSIM_NO_BLOCK, so every
            %   period goes through the scalar loop. Returns the folder.
            folder = tempname(); mkdir(folder);
            FastRef.stage_ena_rv(folder);
            ctl = FastRef.splitlines(FastRef.read([FastRef.harness() '/gm_rv_drvr_ctl/' gmrv_case '.ctl']));
            if strcmp(gmrv_case, 'long_names'), FastRef.stage_ena_rv(folder, strtrim(ctl{2})); end
            old = getenv('SMSIM_NO_BLOCK');
            if no_block, setenv('SMSIM_NO_BLOCK', '1'); else, setenv('SMSIM_NO_BLOCK', ''); end
            restore = onCleanup(@() setenv('SMSIM_NO_BLOCK', old)); %#ok<NASGU>
            evalc('FastRef.call(''gm_rv_drvr'', ctl, folder, false)');
        end
        function folder = run_prog_ctl(prog, ctl_text, no_block)
            %RUN_PROG_CTL  Run a loop program of examples/fast on a control file made from text, in a new folder with the inputs of
            %   the loop tests. no_block true sets SMSIM_NO_BLOCK, so every point goes through RvLoop.point.
            folder = tempname(); mkdir(folder);
            FastRef.copy_inputs([FastRef.harness() '/loops_ctl/inputs'], folder);
            fid = fopen(fullfile(folder, 'blk.ctl'), 'w'); fwrite(fid, ctl_text); fclose(fid);
            old = getenv('SMSIM_NO_BLOCK');
            if no_block, setenv('SMSIM_NO_BLOCK', '1'); else, setenv('SMSIM_NO_BLOCK', ''); end
            restore = onCleanup(@() setenv('SMSIM_NO_BLOCK', old)); %#ok<NASGU>
            evalc('FastRef.call(prog, ''blk.ctl'', folder)');
        end
        function folder = run_loop_ctl(ctl_text, params_name, no_block)
            %RUN_LOOP_CTL  Run tmrsk_loop_rv_drvr on a control file made from text, in a new folder with the inputs of the loop
            %   tests. no_block true sets SMSIM_NO_BLOCK, so every point goes through RvLoop.point. Returns the folder.
            hdir = [FastRef.harness() '/loops_ctl'];
            folder = tempname(); mkdir(folder);
            FastRef.copy_inputs([hdir '/inputs'], folder);
            ctl = strrep(ctl_text, 'ena.params', params_name);
            fid = fopen(fullfile(folder, 'blk.ctl'), 'w'); fwrite(fid, ctl); fclose(fid);
            old = getenv('SMSIM_NO_BLOCK');
            if no_block, setenv('SMSIM_NO_BLOCK', '1'); else, setenv('SMSIM_NO_BLOCK', ''); end
            restore = onCleanup(@() setenv('SMSIM_NO_BLOCK', old)); %#ok<NASGU>
            evalc('FastRef.call(''tmrsk_loop_rv_drvr'', ''blk.ctl'', folder)');
        end
        function m = msg(ME)
            m = 'the run stopped';
            if ~isempty(ME), m = [m ': ' ME.message]; end
        end
    end
    methods (Test)
        function gm_rv_drvr(tc, gmrv_case)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            FastRef.stage_ena_rv(tmp);
            ctl = FastRef.splitlines(FastRef.read([FastRef.harness() '/gm_rv_drvr_ctl/' gmrv_case '.ctl']));
            if strcmp(gmrv_case, 'long_names'), FastRef.stage_ena_rv(tmp, strtrim(ctl{2})); end
            evalc('FastRef.call(''gm_rv_drvr'', ctl, tmp, false)');
            switch gmrv_case
                case 'ind', files = {'ind.sum', 'ind_m5.col', 'ind_m6.col'};
                case 'logsp', files = {'logsp.sum', 'logsp_m6.col', 'logsp_m6_pavd.col', 'logsp_m5.col', 'logsp_m5_pavd.col'};
                case 'nospec', files = {'nospec.sum'};
                case 'dots', files = {'ena.v2.test.gmrv.sum', 'ena.v2.test.m5.00r005.4_rs.rv.col', 'ena.v2.test.m5.00r050.0_rs.rv.col', ...
                        'ena.v2.test.m6.00r300.1_rs.rv.col', 'ena.v2.test.m6.00r02000_rs.rv.col', 'ena.v2.test.m5.00r12000_rs.rv.col'};
                case 'long_names'
                    stem = ['ena.long_params_file_name.' repmat('n', 1, 60)];
                    files = {[stem '.gmrv.sum'], [stem '.m5.00r005.4_rs.rv.col']};
                case 'retry', files = {'retry.sum', 'ena.v2.test.m6.00r020.8_rs.rv.col', 'ena.v2.test.m6.00r020.8_pavd.rv.col'};
            end
            tol = tc.REL_GMRV;
            if strcmp(gmrv_case, 'dots'), tol = tc.REL_GMRV_DOTS; end
            for i = 1:numel(files), tc.assertTrue(isfile(fullfile(tmp, files{i})), ['the driver did not write ' files{i}]); end
            TestFastRvPrograms.check_files(tc, ['gm_rv_drvr ' gmrv_case], files, tmp, [FastRef.ref() '/gmrv_fortran/' gmrv_case], tol);
        end
        function tbl_rv_drvr(tc, tbl_case)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            fo = [FastRef.ref() '/tbl_rv_drvr_fortran/' tbl_case];
            FastRef.stage_params(tmp);
            copyfile([FastRef.harness() '/tbl_rv_drvr_ctl/' tbl_case '.ctl'], [tmp '/tbl_rv_drvr.ctl']);
            sf = [FastRef.harness() '/tbl_rv_drvr_ctl/' tbl_case '.stdin'];
            if isfile(sf), stdin = FastRef.splitlines(FastRef.read(sf)); else, stdin = {''}; end
            ME = [];
            try
                evalc('FastRef.call(''tbl_rv_drvr'', stdin, tmp, false)');
            catch ME
            end
            if strcmp(tbl_case, 'wrong_date')
                tc.assertNotEmpty(ME, 'the run did not stop');
                tc.verifyEqual(ME.identifier, 'smsim:FortranStop:Value');
                tc.verifyTrue(contains(FastRef.read([fo '/screen.txt']), strtrim(ME.message)));
            else
                tc.assertEmpty(ME, TestFastRvPrograms.msg(ME));
            end
            inputs = [FastRef.output_names([FastRef.ref() '/drv1_params']) {'tbl_rv_drvr.ctl', 'stdin.txt', 'screen.txt'} ...
                {'bt15_ena_scr_trms4osc.dk_rms2pk.pars', 'bt15_wna_acr_trms4osc.dk_rms2pk.pars'}];
            d = dir(fo); want = sort({d(~[d.isdir]).name}); want = want(~ismember(want, inputs));
            d = dir(tmp); got = sort({d(~[d.isdir]).name}); got = got(~ismember(got, inputs));
            tc.assertEqual(got, want, 'files written');
            TestFastRvPrograms.check_files(tc, ['tbl_rv_drvr ' tbl_case], want, tmp, fo, tc.REL_TBL);
        end
        function tmrsk_loop_rv_drvr(tc, rv_case)
            TestFastRvPrograms.loop_case(tc, 'tmrsk_loop_rv_drvr', 'tmrsk_rv', rv_case, tc.REL_RV, false);
        end
        function tmrsk_loop_rv_drvr_stop(tc, rv_stop)
            TestFastRvPrograms.loop_case(tc, 'tmrsk_loop_rv_drvr', 'tmrsk_rv', rv_stop, tc.REL_RV, true);
        end
        function tsk_rv_drvr(tc, tsk_case)
            TestFastRvPrograms.loop_case(tc, 'TSKfromLoop_MRfromFile_rv_drvr', 'tsk', tsk_case, tc.REL_TSK, false);
        end
        function tsk_rv_drvr_stop(tc, tsk_stop)
            TestFastRvPrograms.loop_case(tc, 'TSKfromLoop_MRfromFile_rv_drvr', 'tsk', tsk_stop, tc.REL_TSK, true);
        end
        function tsk_rv_drvr_missing_mr_file(tc)
            hdir = [FastRef.harness() '/loops_ctl'];
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            FastRef.copy_inputs([hdir '/inputs'], tmp);
            copyfile([hdir '/tsk/tsk_nomrfile.ctl'], tmp);
            ME = [];
            try
                evalc('FastRef.call(''TSKfromLoop_MRfromFile_rv_drvr'', ''tsk_nomrfile.ctl'', tmp)');
            catch ME
            end
            tc.assertNotEmpty(ME);
            tc.verifyEqual(ME.identifier, 'smsim:Records:eof');
            tc.verifyTrue(contains(FastRef.read([FastRef.ref() '/loops/tsk/tsk_nomrfile/screen.txt']), 'End of file'));
        end
        function gm_rv_batch_equals_scalar(tc, gmrv_case)
            % The oscillators of gm_rv_drvr computed at once against the same run one period at a time: every file written, line
            % for line, numbers within REL_BLOCK.
            smsim.fast.RvLoop.blocks_committed(-1);
            fa = TestFastRvPrograms.run_gmrv(gmrv_case, false);
            nblk = smsim.fast.RvLoop.blocks_committed();
            fb = TestFastRvPrograms.run_gmrv(gmrv_case, true);
            cl = onCleanup(@() cellfun(@FastRef.rm, {fa, fb})); %#ok<NASGU>
            if ~strcmp(gmrv_case, 'nospec'), tc.verifyGreaterThan(nblk, 0, 'the batch code did not run'); end   % nospec computes no oscillators
            na = FastRef.output_names(fa); nb = FastRef.output_names(fb);
            tc.assertEqual(na, nb, 'files written');
            worst = 0;
            for k = 1:numel(na)
                d = FastRef.diff_stats(FastRef.read(fullfile(fa, na{k})), FastRef.read(fullfile(fb, na{k})), [gmrv_case ' ' na{k}]);
                worst = max(worst, d.rel);
                tc.verifyLessThanOrEqual(d.rel, tc.REL_BLOCK, sprintf('%s %s: batch against scalar %.3g (%s)', gmrv_case, na{k}, d.rel, d.where));
            end
            tc.log(1, sprintf('MEASURED gm_rv_drvr %s: batch against scalar, largest relative difference %.3g', gmrv_case, worst));
        end
        function prog_block_equals_points(tc, prog_block_case)
            % The Tsk and Sea22 loop programs with the periods of one point computed as a block (oscillators, PGV, PGA at once;
            % Sea22: one line per sample) against the same run one point at a time: same files, numbers within REL_BLOCK.
            kind = strtok(prog_block_case, '_');
            if strcmp(kind, 'tsk')
                prog = 'TSKfromLoop_MRfromFile_rv_drvr';
                grp = 'tsk'; name = 'tsk_skt'; if contains(prog_block_case, 'kst'), name = 'tsk_kst'; end
            else
                prog = 'tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params'; grp = 'sea22'; name = 'sea_skmrt';
            end
            ctl = strrep(FastRef.read([FastRef.harness() '/loops_ctl/' grp '/' name '.ctl']), sprintf('\r'), '');
            ctl = strrep(ctl, name, 'blk');
            pat = 'individual periods \(1\):\n\d+\n!! compute pgv and pga also if log-spaced\? \(Y/N\):\n[YNyn]\n!! periods:\n[^\n]*';
            [a, b] = regexp(ctl, pat, 'once');
            tc.assertNotEmpty(a, 'period lines');
            mk = @(flag, list) sprintf('individual periods (1):\n%d\n!! compute pgv and pga also if log-spaced? (Y/N):\nY\n!! periods:\n%s', flag, list);
            if contains(prog_block_case, 'mixed'), pl = mk(1, '9 0.2 -1 1.0 0 3.0 -2 0.5 -1 0.07');
            elseif contains(prog_block_case, 'osc'), pl = mk(1, '3 0.2 1.0 4.0');
            else, pl = mk(0, '6 0.05 8.0');
            end
            ctl = [ctl(1:a - 1) pl ctl(b + 1:end)];
            if contains(prog_block_case, 'full')
                old = sprintf('subset of usual output information:\nY');
                tc.assertTrue(contains(ctl, old));
                ctl = strrep(ctl, old, sprintf('subset of usual output information:\nN'));
            end
            smsim.fast.RvLoop.blocks_committed(-1);
            fa = TestFastRvPrograms.run_prog_ctl(prog, ctl, false);
            nblk = smsim.fast.RvLoop.blocks_committed();
            fb = TestFastRvPrograms.run_prog_ctl(prog, ctl, true);
            cl = onCleanup(@() cellfun(@FastRef.rm, {fa, fb})); %#ok<NASGU>
            tc.verifyGreaterThan(nblk, 0, 'the block code did not run');
            worst = 0;
            for nm = {'blk.sum', 'blk.col'}
                d = FastRef.diff_stats(FastRef.read(fullfile(fa, nm{1})), FastRef.read(fullfile(fb, nm{1})), [prog_block_case ' ' nm{1}]);
                worst = max(worst, d.rel);
                tc.verifyLessThanOrEqual(d.rel, tc.REL_BLOCK, sprintf('%s %s: block against points %.3g (%s)', prog_block_case, nm{1}, d.rel, d.where));
            end
            tc.log(1, sprintf('MEASURED %s: %d blocks, largest relative difference %.3g', prog_block_case, nblk, worst));
        end
        function tbl_block_equals_points(tc, tbl_block_case)
            % tbl_rv_drvr with the cells of every table computed at once against the same run one cell at a time (SMSIM_NO_BLOCK):
            % every file written, line for line, numbers within REL_BLOCK.
            runit = @(no_block) TestFastRvPrograms.run_tbl(tbl_block_case, no_block);
            smsim.fast.RvLoop.blocks_committed(-1);
            fa = runit(false);
            nblk = smsim.fast.RvLoop.blocks_committed();
            fb = runit(true);
            cl = onCleanup(@() cellfun(@FastRef.rm, {fa, fb})); %#ok<NASGU>
            tc.verifyGreaterThan(nblk, 0, 'the batch code did not run');
            na = FastRef.output_names(fa); nb = FastRef.output_names(fb);
            tc.assertEqual(na, nb, 'files written');
            worst = 0;
            for k = 1:numel(na)
                if strcmp(na{k}, 'stdin.txt') || strcmp(na{k}, 'tbl_rv_drvr.ctl'), continue, end
                d = FastRef.diff_stats(FastRef.read(fullfile(fa, na{k})), FastRef.read(fullfile(fb, na{k})), [tbl_block_case ' ' na{k}]);
                worst = max(worst, d.rel);
                tc.verifyLessThanOrEqual(d.rel, tc.REL_BLOCK, sprintf('%s %s: batch against points %.3g (%s)', tbl_block_case, na{k}, d.rel, d.where));
            end
            tc.log(1, sprintf('MEASURED tbl_rv_drvr %s: %d batches, largest relative difference %.3g', tbl_block_case, nblk, worst));
        end
        function loop_block_equals_points(tc, block_case)
            % SKMRT loop with the periods computed as a block (oscillators, PGV, PGA at once) against the same loop run one point at
            % a time: the same files line for line, numbers within REL_BLOCK. Mixed lists have a period (-2) that always goes
            % through point(), so the block code starts and stops inside a list.
            tpl = FastRef.read([FastRef.harness() '/loops_ctl/tmrsk_rv/skmrt_rs.ctl']);
            tpl = strrep(tpl, 'skmrt_rs', 'blk');
            tpl = strrep(tpl, sprintf('\r'), '');
            less_old = sprintf('subset of usual output information:\nY');
            tc.assertTrue(contains(tpl, less_old));
            full = strrep(tpl, less_old, sprintf('subset of usual output information:\nN'));
            per_old = sprintf('individual periods (1):\n1\n!! compute pgv and pga also if log-spaced? (Y/N):\nY\n!! periods:\n2 0.2 1.0');
            tc.assertTrue(contains(tpl, per_old));
            per_new = @(flag, list) sprintf('individual periods (1):\n%d\n!! compute pgv and pga also if log-spaced? (Y/N):\nY\n!! periods:\n%s', flag, list);
            logsp = @(t) strrep(t, per_old, per_new(0, '6 0.05 8.0'));
            mixed = @(t) strrep(t, per_old, per_new(1, '9 0.2 -1 1.0 0 3.0 -2 0.5 -1 0.07'));
            params = 'ena.params';
            switch block_case
                case 'osc_less', ctl = tpl;
                case 'pgvpga_less', ctl = logsp(tpl);
                case 'pgvpga_full', ctl = logsp(full);
                case 'mixed_full', ctl = mixed(full);
                case 'mixed_less', ctl = mixed(tpl);
                case 'wna_full'
                    ctl = logsp(full);
                    params = 'wna.scf.bt15acr_fff.rea99_atten.bt14_dp.bj97gr760_amps.k0.035.bt15w_drms.params';
                case 'ofr_full', ctl = logsp(full); params = 'ofr.params';
                case 'ena_k006_full'
                    ctl = logsp(full);
                    params = 'ena.scf.bt15scr_fff.bs11_atten.bt15_dp.dmb_3kps_amps_aoi_00.k0.006.bt15e_drms.params';
                case 'stafford_full', ctl = logsp(full); params = 'stafford.optimal_model.params';
                case 'stress_params_full'
                    st_old = sprintf('stress from params (-1), log (0), individual (1):\n1\n!! stress line:\n2 80.0 150.0');
                    tc.assertTrue(contains(full, st_old));
                    ctl = strrep(logsp(full), st_old, sprintf('stress from params (-1), log (0), individual (1):\n-1\n!! stress line:\n0.0'));
            end
            smsim.fast.RvLoop.blocks_committed(-1);
            fa = TestFastRvPrograms.run_loop_ctl(ctl, params, false);
            nblk = smsim.fast.RvLoop.blocks_committed();
            fb = TestFastRvPrograms.run_loop_ctl(ctl, params, true);
            cl = onCleanup(@() cellfun(@FastRef.rm, {fa, fb})); %#ok<NASGU>
            tc.verifyGreaterThan(nblk, 0, 'the block code did not run');
            names = {'blk.sum', 'blk.col'};
            worst = 0;
            for k = 1:numel(names)
                d = FastRef.diff_stats(FastRef.read(fullfile(fa, names{k})), FastRef.read(fullfile(fb, names{k})), [block_case ' ' names{k}]);
                worst = max(worst, d.rel);
                tc.verifyLessThanOrEqual(d.rel, tc.REL_BLOCK, sprintf('%s %s: block against points %.3g (%s)', block_case, names{k}, d.rel, d.where));
            end
            tc.log(1, sprintf('MEASURED loop block %s: %d blocks, largest relative difference %.3g', block_case, nblk, worst));
        end
        function sea22_rv_drvr(tc, sea_case)
            TestFastRvPrograms.loop_case(tc, 'tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params', 'sea22', sea_case, tc.REL_SEA, false);
        end
        function sea22_rv_drvr_stop(tc, sea_stop)
            TestFastRvPrograms.loop_case(tc, 'tmrsk_loop_rv_drvr_for_random_samples_of_Sea22_Q_params', 'sea22', sea_stop, tc.REL_SEA, true);
        end
    end
end
