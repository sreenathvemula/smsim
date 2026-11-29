classdef TestTdLoops < matlab.unittest.TestCase
    %TESTTDLOOPS  tmrsk_loop_td_drvr and fmrsk_loop_fas_drvr (examples/) against the gfortran builds of the original programs,
    %   as test_tmrsk_td.py and test_fmrsk_fas.py.
    %   Control files in reference/harness/loops_ctl/tmrsk_td cover the subset and full output, log-spaced and listed periods
    %   and distances, linear and listed magnitudes, k0 and stress from the params file, log-spaced and listed, the Rjb-to-Rrup
    %   cases 0, 1 and 2, other params files (WNA, ofr, the two Stafford models), periods above 10 and 100 s (the SD_sims.out
    %   headings), nper = 0 (PGA and PGV only), uniform noise (iran_type 1), a column tag that the Fortran read cuts after its
    %   first character, output names that equal the params name (".sum" and ".col" are appended) and the STOPs (wrong date,
    %   missing params file, non-positive periods). The params files ena_td5 and ena_td_unif are ena.params with 5 and 3
    %   simulations (the original has 800). Every point re-seeds the generator from the params file, so all points use the
    %   same noise. The fmrsk_fas control files (reference/harness/loops_ctl/fmrsk_fas) cover frequencies and periods, listed
    %   and log-spaced (listed periods are reversed, as in Fortran), M, k0, R and stress listed, log-spaced and from the params
    %   file, the Rjb-to-Rrup cases, a frequency of zero, other params files and the STOPs (wrong date, negative frequency,
    %   zero period). Output files are those in reference/data/loops/<group>/<name>/ (not the inputs and not screen.txt).
    %   Tolerance: none. Every token of every output file equals the Fortran text, or differs by less than PRINT_ULPS units of
    %   the last printed digit (0 here, measured maximum 0). The Python port needed 1.001 units (and 5e-5 relative in
    %   SD_sims.out for the 150 s oscillator).
    properties (Constant)
        PRINT_ULPS = 0
        CTLDIR = [TestRef.harness() '/loops_ctl']
        DATA = [TestRef.ref() '/loops']
    end
    properties (TestParameter)
        td_case = {'td_basic', 'td_full', 'td_nper0', 'td_uniform', 'td_sumname_is_params', 'td_wna', 'td_ofr', 'td_stafford', ...
            'td_staffordc', 'td_longper'}
        td_stop = {'td_baddate', 'td_badperlog', 'td_perneg', 'td_nopars'}
        fas_case = {'fas_freq_ind', 'fas_period_ind', 'fas_freq_log', 'fas_period_log', 'fas_zero', 'fas_wna'}
        fas_stop = {'fas_baddate', 'fas_neg_freq', 'fas_zero_period'}
    end
    methods (Static)
        function [err, scr, tmp] = run_case(tc, group, name, driver)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            inp = dir([TestTdLoops.CTLDIR '/inputs']);
            for i = 1:numel(inp)
                if ~inp(i).isdir, copyfile(fullfile(inp(i).folder, inp(i).name), tmp.Folder); end
            end
            copyfile([TestTdLoops.CTLDIR '/' group '/' name '.ctl'], tmp.Folder);
            err = [];
            scr = '';
            try
                scr = evalc('driver([name ''.ctl''], tmp.Folder);');
            catch ME
                err = ME;
            end
        end
        function names = output_files(group, name)
            d = [TestTdLoops.DATA '/' group '/' name];
            inp = dir([TestTdLoops.CTLDIR '/inputs']);
            skip = [{inp.name}, {[name '.ctl'], 'screen.txt'}];
            f = dir(d);
            names = {};
            for i = 1:numel(f)
                if f(i).isdir || any(strcmp(f(i).name, skip)), continue, end
                names{end + 1} = f(i).name; %#ok<AGROW>
            end
            names = sort(names);
        end
        function compare_case(tc, group, name, tmp, rtol_file)
            names = TestTdLoops.output_files(group, name);
            inp = dir([TestTdLoops.CTLDIR '/inputs']);
            skip = [{inp.name}, {[name '.ctl']}];
            f = dir(tmp.Folder);
            mine = {};
            for i = 1:numel(f)
                if f(i).isdir || any(strcmp(f(i).name, skip)), continue, end
                mine{end + 1} = f(i).name; %#ok<AGROW>
            end
            tc.assertEqual(sort(mine), names, 'files written');
            for i = 1:numel(names)
                rt = 0;
                if nargin > 4 && ~isempty(rtol_file), rt = rtol_file(names{i}); end
                TdCmp.compare_text(tc, TdCmp.read(fullfile(tmp.Folder, names{i})), TdCmp.read([TestTdLoops.DATA '/' group '/' name '/' names{i}]), ...
                    [name '/' names{i}], struct('rtol', rt, 'print_ulps', TestTdLoops.PRINT_ULPS, ...
                    'skip', {{'Time Start', 'Date:', 'Total elapsed', 'Elapsed time'}}));
            end
        end
        function same_message(tc, err, group, name)
            screen = TdCmp.read([TestTdLoops.DATA '/' group '/' name '/screen.txt']);
            norm = @(t) strjoin(strsplit(strtrim(t)), ' ');
            sc = norm(screen);
            lines = TdCmp.splitlines(err.message);
            for i = 1:numel(lines)
                if isempty(strtrim(lines{i})), continue, end
                tc.verifyTrue(contains(sc, norm(lines{i})), sprintf('%s not in the Fortran screen output', lines{i}));
            end
        end
    end
    methods (TestClassSetup)
        function add_examples_to_path(tc)
            tc.applyFixture(matlab.unittest.fixtures.PathFixture([TestRef.root() '/matlab/examples']));
        end
    end
    methods (Test)
        function tmrsk_td_case(tc, td_case)
            [err, ~, tmp] = TestTdLoops.run_case(tc, 'tmrsk_td', td_case, @tmrsk_loop_td_drvr);
            tc.assertEmpty(err, 'the run must end normally');
            TestTdLoops.compare_case(tc, 'tmrsk_td', td_case, tmp);
        end
        function tmrsk_td_stop(tc, td_stop)
            [err, ~, tmp] = TestTdLoops.run_case(tc, 'tmrsk_td', td_stop, @tmrsk_loop_td_drvr);
            tc.assertNotEmpty(err);
            tc.verifyEqual(err.identifier, 'smsim:FortranStop:Value');
            TestTdLoops.same_message(tc, err, 'tmrsk_td', td_stop);
            TestTdLoops.compare_case(tc, 'tmrsk_td', td_stop, tmp);
        end
        function fmrsk_fas_case(tc, fas_case)
            [err, ~, tmp] = TestTdLoops.run_case(tc, 'fmrsk_fas', fas_case, @fmrsk_loop_fas_drvr);
            tc.assertEmpty(err, 'the run must end normally');
            TestTdLoops.compare_case(tc, 'fmrsk_fas', fas_case, tmp);
        end
        function fmrsk_fas_stop(tc, fas_stop)
            [err, ~, tmp] = TestTdLoops.run_case(tc, 'fmrsk_fas', fas_stop, @fmrsk_loop_fas_drvr);
            tc.assertNotEmpty(err);
            tc.verifyEqual(err.identifier, 'smsim:FortranStop:Value');
            TestTdLoops.same_message(tc, err, 'fmrsk_fas', fas_stop);
            TestTdLoops.compare_case(tc, 'fmrsk_fas', fas_stop, tmp);
        end
    end
end
