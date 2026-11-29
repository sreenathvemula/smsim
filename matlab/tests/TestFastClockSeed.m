classdef TestFastClockSeed < matlab.unittest.TestCase
    %TESTFASTCLOCKSEED  seed = -999: the random seed comes from the clock, so runs differ and are compared statistically, as
    %   python/tests/test_clock_seed.py.
    %   A fixed seed gives identical series in Fortran and MATLAB (TestTdStages, TestAtsDrvr). With seed = -999 each run starts
    %   from a clock-derived seed, so single records cannot be compared. Instead the gfortran a_ts_drvr and the MATLAB programs
    %   (exact examples/a_ts_drvr.m and fast examples/fast/a_ts_drvr.m) each simulate N = 100 records for the ENA params at
    %   M 6, R = 20 km, and the distributions of log10 PGA are compared:
    %   * the means must agree within 4 standard errors of their difference, sqrt(s1^2/N + s2^2/N)
    %   * the ratio of the standard deviations must lie in [0.7, 1.43], which for N = 100 normal samples per program fails by
    %     chance with probability below 0.1 percent
    %   Two runs of each MATLAB program with seed = -999 must also give different records, which checks that the seed is taken
    %   from the clock and not from a fixed value. The test needs the gfortran executable of the original a_ts_drvr
    %   (SMSIM_FORTRAN_DIR/build_gfortran/a_ts_drvr_gf.exe) and gfortran for its runtime DLLs (GFORTRAN); without them the
    %   Fortran comparison is skipped and the rest runs. Measured (2026-11-29): see the log line of the comparison.
    properties (Constant)
        N = 100
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([FastRef.root() '/matlab/examples']));
        end
    end
    methods (Static)
        function make_inputs(folder, n)
            %MAKE_INPUTS  ENA params with seed -999 and a control file for n simulations, none saved.
            lines = FastRef.splitlines(FastRef.read([FastRef.ref() '/smsim_inputs/run_ena/ena.params']));
            i = find(startsWith(upper(lines), '!TIMING STUFF'), 1);
            j = i + find(~startsWith(strtrim(lines(i + 1:end)), '!'), 1);
            v = strsplit(strtrim(lines{j}));
            v{4} = '-999.0';   % dur_fctr, dt, tshift, seed, nsims, iran_type
            lines{j} = [' ' strjoin(v, ' ')];
            fid = fopen(fullfile(folder, 'ena.params'), 'w'); fprintf(fid, '%s\n', lines{:}); fclose(fid);
            ctl = sprintf(['!Control file for program a_ts_drvr\n!Comment:\n clock seed test\n!Name of Summary File:\n a_ts_drvr.sum\n' ...
                '!Name of File with Input Parameters:\n ena.params\n!Stem name for smc files.\n clk_\n! M, R:\n 6.0 20.0\n' ...
                '!Total number of simulations, number of first simulation to save, number to save:\n %d 1 0\n'], n);
            fid = fopen(fullfile(folder, 'a_ts_drvr.ctl'), 'w'); fprintf(fid, '%s', ctl); fclose(fid);
            FastRef.stage_pars(folder);
        end
        function pga = pga_from_sum(path)
            txt = FastRef.read(path);
            k1 = strfind(txt, 'index'); k2 = strfind(txt, 'arithmetic');
            block = txt(k1(1) + 5:k2(1) - 1);
            rows = regexp(block, '^\s*\d+\s+([-+\d.Ee]+)\s*$', 'tokens', 'lineanchors');
            pga = cellfun(@(c) str2double(c{1}), rows).';
        end
        function pga = run_matlab(fn, n)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            TestFastClockSeed.make_inputs(tmp, n);
            evalc('FastRef.call(fn, fullfile(tmp, ''a_ts_drvr.ctl''), tmp);');
            pga = TestFastClockSeed.pga_from_sum(fullfile(tmp, 'a_ts_drvr.sum'));
        end
        function pga = run_exact(n)
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            TestFastClockSeed.make_inputs(tmp, n);
            evalc('a_ts_drvr(fullfile(tmp, ''a_ts_drvr.ctl''), tmp);');
            pga = TestFastClockSeed.pga_from_sum(fullfile(tmp, 'a_ts_drvr.sum'));
        end
        function pga = run_fortran(n)
            exe = [FastRef.fortran_dir() '/build_gfortran/a_ts_drvr_gf.exe'];
            tmp = tempname(); mkdir(tmp);
            cl = onCleanup(@() FastRef.rm(tmp)); %#ok<NASGU>
            TestFastClockSeed.make_inputs(tmp, n);
            fid = fopen(fullfile(tmp, 'in.txt'), 'w'); fprintf(fid, '\n'); fclose(fid);
            cmd = sprintf('cd /d "%s" && set "PATH=%s;%%PATH%%" && "%s" < in.txt', tmp, strrep(FastRef.gfortran_bin(), '/', '\'), strrep(exe, '/', '\'));
            [st, out] = system(cmd);
            assert(st == 0, 'a_ts_drvr_gf.exe failed: %s', out);
            pga = TestFastClockSeed.pga_from_sum(fullfile(tmp, 'a_ts_drvr.sum'));
        end
        function compare(tc, x, y, what)
            n = tc.N;
            se = sqrt(var(x) / n + var(y) / n);
            ratio = std(y) / std(x);
            tc.log(1, sprintf('MEASURED clock seed, %s: mean of log10 PGA differs by %.2f standard errors, ratio of standard deviations %.3f', ...
                what, abs(mean(x) - mean(y)) / se, ratio));
            tc.verifyLessThan(abs(mean(x) - mean(y)), 4 * se, [what ': means']);
            tc.verifyGreaterThan(ratio, 0.7, [what ': spread']);
            tc.verifyLessThan(ratio, 1.43, [what ': spread']);
        end
    end
    methods (Test)
        function exact_and_fast_distributions_agree_with_fortran(tc)
            exe = [FastRef.fortran_dir() '/build_gfortran/a_ts_drvr_gf.exe'];
            tc.assumeTrue(isfile(exe), ['the gfortran executable is missing: ' exe ' (set SMSIM_FORTRAN_DIR)']);
            tc.assumeTrue(~isempty(FastRef.gfortran_bin()), 'gfortran not found (set GFORTRAN)');
            n = tc.N;
            f = TestFastClockSeed.run_fortran(n);
            e = TestFastClockSeed.run_exact(n);
            q = TestFastClockSeed.run_matlab('a_ts_drvr', n);
            tc.verifyEqual([numel(f), numel(e), numel(q)], [n n n]);
            TestFastClockSeed.compare(tc, log10(f), log10(e), 'exact MATLAB against gfortran');
            TestFastClockSeed.compare(tc, log10(f), log10(q), 'fast MATLAB against gfortran');
            TestFastClockSeed.compare(tc, log10(e), log10(q), 'fast against exact MATLAB');
        end
        function two_runs_use_different_seeds(tc)
            n = 10;
            a1 = TestFastClockSeed.run_exact(n); pause(0.01);
            a2 = TestFastClockSeed.run_exact(n);
            tc.verifyFalse(isequal(sort(a1), sort(a2)), 'exact program: two runs with seed -999 gave the same records');
            b1 = TestFastClockSeed.run_matlab('a_ts_drvr', n); pause(0.01);
            b2 = TestFastClockSeed.run_matlab('a_ts_drvr', n);
            tc.verifyFalse(isequal(sort(b1), sort(b2)), 'fast program: two runs with seed -999 gave the same records');
        end
        function fast_stream_from_a_clock_seed_equals_rng(tc)
            % the seed of a -999 run is iseed_from_seed(-999): a large negative integer. The fast stream and Rng, started from it,
            % give the same ran1 values and the same gasdev values to 2 ulp
            for k = 1:3
                s = smsim.iseed_from_seed(-999);
                tc.verifyEqual(smsim.fast.GaussStream(s).uniform(200), smsim.Rng(s).ran1_array(200));
                a = smsim.Rng(s).gasdev_array(200); b = smsim.fast.GaussStream(s).gasdev(200);
                tc.verifyLessThan(max(abs(double(a) - double(b)) ./ abs(double(a))), 3e-7);
                pause(0.002);
            end
        end
    end
end
