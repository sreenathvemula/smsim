classdef TestParamsio < matlab.unittest.TestCase
    %TESTPARAMSIO  smsim.write_params and smsim.banner against the original Fortran routines (driver
    %   harness/test_write_params.for), as test_paramsio.py. reference/data/write_params/<label>_td.txt and _rv.txt
    %   hold the output of banner + write_params for each stock params file and for every variant in
    %   reference/data/variants (all option branches of write_params: nlines_f_ff 0, 1, 2, 3, 999, 1000; gsprd options
    %   0 to 7; Q with fr1 < 0 and >= 0; osc_crrctn 0 to 5; tdflag true and false). The output is compared line by
    %   line, token by token and by spacing (trailing blanks ignored), exactly: no tolerance.
    properties (TestParameter)
        label = TestParamsio.labels()
        tdflag = {true, false}
    end
    methods (Static)
        function c = labels()
            f = dir([TestRef.ref() '/write_params/*_td.txt']);
            c = cell(1, numel(f));
            for i = 1:numel(f), c{i} = f(i).name(1:end - numel('_td.txt')); end
        end
        function [path, wd] = source(label)
            % copies of Boore's example folders (reference/data/smsim_inputs); the rv_* variants run in reference/harness
            S = [TestRef.ref() '/smsim_inputs'];
            if strcmp(label, 'ena')
                path = [S '/run_ena/ena.params']; wd = [S '/run_ena'];
            elseif strncmp(label, 'v_rv_', 5)
                path = [TestRef.ref() '/variants/' label(3:end) '.params']; wd = TestRef.harness();
            elseif strncmp(label, 'v_', 2)
                path = [TestRef.ref() '/variants/' label(3:end) '.params']; wd = [S '/run_ena'];
            else
                f = dir([S '/params_and_pars_files/*.params']);
                path = '';
                for i = 1:numel(f)
                    [~, stem] = fileparts(f(i).name);
                    if strcmp(stem(1:min(30, numel(stem))), label)
                        path = [S '/params_and_pars_files/' f(i).name];
                        wd = [S '/params_and_pars_files'];
                    end
                end
                if isempty(path), error('no params file for %s', label); end
            end
        end
    end
    methods (Test)
        function write_params(tc, label, tdflag)
            if tdflag, suf = 'td'; else, suf = 'rv'; end
            ref = [TestRef.ref() '/write_params/' label '_' suf '.txt'];
            [f, wd] = TestParamsio.source(label);
            tc.applyFixture(matlab.unittest.fixtures.CurrentFolderFixture(wd));
            if ~isfile(ref)
                % Fortran get_params stops for this file in rv mode because the Trms4osc pars file is not found
                try
                    evalc('smsim.read_params(f, tdflag)');
                    tc.verifyFail('read_params did not stop');
                catch ME
                    tc.verifyEqual(ME.identifier, 'smsim:FortranStop:ParsFileMissing');
                end
                return
            end
            p = smsim.read_params(f, tdflag);
            out = [tempname() '.txt'];
            fid = fopen(out, 'w');
            smsim.banner(fid);
            smsim.write_params(fid, p, tdflag);
            fclose(fid);
            cl = onCleanup(@() delete(out));
            got = regexp(fileread(out), '\r?\n', 'split');
            want = regexp(fileread(ref), '\r?\n', 'split');
            if isempty(got{end}), got(end) = []; end
            if isempty(want{end}), want(end) = []; end
            tc.verifyEqual(numel(got), numel(want), [label ' number of lines']);
            for n = 1:min(numel(got), numel(want))
                a = got{n}; b = want{n};
                tc.verifyEqual(strsplit(strtrim(a)), strsplit(strtrim(b)), sprintf('%s line %d tokens', label, n));
                tc.verifyEqual(deblank(a), deblank(b), sprintf('%s line %d spacing', label, n));
            end
            clear cl
        end
        function every_option_branch_is_in_the_reference_set(tc)
            seen = struct('nlines', [], 'gsprd', [], 'fr1neg', [], 'osc', []);
            labels = TestParamsio.labels();
            old = pwd; cl = onCleanup(@() cd(old));
            for i = 1:numel(labels)
                [f, wd] = TestParamsio.source(labels{i});
                cd(wd);
                p = smsim.read_params(f, true);
                seen.nlines(end+1) = p.nlines_f_ff; seen.gsprd(end+1) = p.i_gsprd_option;
                seen.fr1neg(end+1) = p.fr1 < 0; seen.osc(end+1) = p.osc_crrctn;
            end
            tc.verifyTrue(all(ismember([0 1 2 3 999 1000], seen.nlines)));
            tc.verifyTrue(all(ismember(0:7, seen.gsprd)));
            tc.verifyTrue(all(ismember([0 1], seen.fr1neg)));
            tc.verifyTrue(all(ismember(0:5, seen.osc)));
            clear cl
        end
    end
end
