classdef TestExsimParams < matlab.unittest.TestCase
    %TESTEXSIMPARAMS  exsim.read_params, exsim.get_amps and exsim.write_params against getInputParameters, getAmps and
    %   writePar of exsim_dmb.for. Port of test_exsim_params.py.
    %   Reference: reference/data/exsim/params/<label>_values.txt, _parameters.out, _stdout.txt and _status.txt, written by
    %   reference/harness/exsim/test_exsim_params.for for the 101 params files of make_exsim_params_cases.py. The variants
    %   change one option at a time, so that every branch of the reader runs. Every value is compared exactly.
    properties (Constant)
        REAL = strsplit(['rho beta prtitn rtp fs r_ref fr1 qr1 s1q ft1 ft2 fr2 qr2 s2q c_q qt1 stq durslope fmax akappa_0 ' ...
            'dkappadmag amagkref akappa flocut taper eps_w eta_w f_tb2te f_te_xtnd tpadl tpadt dt amag stress FaultLat ' ...
            'FaultLon FaultStrike FaultDip h FaultLength FaultWidth dl dw stress_ref vrup_beta hyp_loc_fl hyp_loc_fw ' ...
            'pulsingPercent PapaGama PapaNu PapaT0 PapaPeak damp freq1 freq2'])
        INT = strsplit(['nsprd_segs ndur_hinges nslope iwind iseed nsims nl nw nsubs n_hypocenters i0_in j0_in i_rise_time ' ...
            'iDynamicFlag iflagscalefactor islipweight iPapaFlag iflagfas_avg iflagpsa_avg_over_sims ' ...
            'iflagpsa_avg_over_hypos nfreq nfout isitecoordflag numberOfSites n_crustal_amps n_site_amps'])
        BOOL = strsplit('specify_length specify_width RandomHypocenters write_site_files move_site isitecoordflag_reset')
        STR = strsplit('fault_type f_crustal_amps f_site_amps f_stem')
        ARR = strsplit(['rlow a_s b_s m_s rpathdur pathdur freq_out freq_crustal_amps amp_crustal_amps freq_site_amps ' ...
            'amp_site_amps'])
        LONG = {'title_long', 'title'; 'stem_over_120', 'f_stem'; 'amps_name_over_30', 'f_crustal_amps'; ...
            'amps_name_leading_blank_30', 'f_crustal_amps'}
    end
    methods (Static)
        function d = variants()
            d = [TestExsimRef.ref() '/variants'];
        end
        function l = labels()
            l = strsplit(strtrim(TestExsimRef.text([TestExsimRef.harness() '/test_exsim_params.cases'])));
        end
        function tf = has_values(label)
            tf = isfile([TestExsimRef.ref() '/params/' label '_values.txt']);
        end
        function s = status(label)
            s = str2double(TestExsimRef.text([TestExsimRef.ref() '/params/' label '_status.txt']));
        end
        function [p, out, err] = read(label, varargin)
            %READ  exsim.read_params on a variant with its screen text and the exception, if any.
            p = []; err = [];
            v = TestExsimParams.variants();
            f = [v '/' label '.params'];
            out = evalc('try, p = exsim.read_params(f, v, varargin{:}); catch ME_, err = ME_; end');
        end
        function msg = check_values(p, label)
            %CHECK_VALUES  '' if every field equals the Fortran value, else the first difference.
            msg = '';
            ref = TestExsimRef.read_values([TestExsimRef.ref() '/params/' label '_values.txt']);
            for k = TestExsimParams.REAL
                kk = k{1};
                if ~isa(p.(kk), 'single') || p.(kk) ~= TestExsimRef.tok(ftok_(ref, kk)) && ~(isnan(p.(kk)) && isnan(TestExsimRef.tok(ftok_(ref, kk))))
                    msg = sprintf('%s: %s = %.9g, Fortran %s', label, kk, p.(kk), ftok_(ref, kk)); return
                end
            end
            for k = TestExsimParams.INT
                kk = k{1};
                if p.(kk) ~= str2double(ftok_(ref, kk))
                    msg = sprintf('%s: %s = %d, Fortran %s', label, kk, p.(kk), ftok_(ref, kk)); return
                end
            end
            for k = TestExsimParams.BOOL
                kk = k{1};
                if p.(kk) ~= strcmp(ftok_(ref, kk), 'T')
                    msg = sprintf('%s: %s = %d, Fortran %s', label, kk, p.(kk), ftok_(ref, kk)); return
                end
            end
            for k = TestExsimParams.STR
                kk = k{1};
                ln = ref.(kk){1};
                want = ''; if ~isempty(ln), want = ln{1}; end
                if ~strcmp(p.(kk), want) && ~(isempty(p.(kk)) && isempty(want))
                    msg = sprintf('%s: %s = [%s], Fortran [%s]', label, kk, p.(kk), want); return
                end
            end
            for k = TestExsimParams.ARR
                kk = k{1};
                want = TestExsimRef.arr(ref.(kk){1});
                if ~isa(p.(kk), 'single') || ~isequal(p.(kk)(:), want)
                    msg = sprintf('%s: array %s differs', label, kk); return
                end
            end
            sw = zeros(numel(ref.slipWeights), numel(ref.slipWeights{1}) - 1, 'single');
            for i = 1:numel(ref.slipWeights)
                sw(i, :) = TestExsimRef.arr(ref.slipWeights{i}(2:end))';
            end
            if ~isequal(size(p.slipWeights), [p.nl p.nw]) || ~isequal(p.slipWeights, sw)
                msg = sprintf('%s: slipWeights differ', label); return
            end
            sites = zeros(0, 2, 'single');
            if isfield(ref, 'siteLocation')
                for i = 1:numel(ref.siteLocation)
                    sites(i, :) = TestExsimRef.arr(ref.siteLocation{i}(2:3))';
                end
            end
            if ~isequal(size(p.siteLocation), [p.numberOfSites 2]) || ~isequal(p.siteLocation, sites)
                msg = sprintf('%s: siteLocation differs', label); return
            end
        end
    end
    methods (Test)
        function read_params_matches_fortran(tc)
            % Every value the Fortran reader returns, the screen output, and the stop or run-time error.
            labels = TestExsimParams.labels();
            tc.assertEqual(numel(labels), 101);
            bad = {};
            for k = 1:numel(labels)
                label = labels{k};
                fstdout = TestExsimRef.text([TestExsimRef.ref() '/params/' label '_stdout.txt']);
                [p, out, err] = TestExsimParams.read(label);
                if TestExsimParams.status(label) ~= 0   % Fortran run-time error (bad integer or real, end of file)
                    if isempty(err) || ~any(strcmp(err.identifier, {'smsim:Records:eof', 'smsim:Records:bad'}))
                        bad{end+1} = sprintf('%s: expected a run-time error, got %s', label, errid_(err)); %#ok<AGROW>
                    end
                    continue
                end
                if strcmp(label, 'nfreq_501')   % Fortran stops (array dimension 500); the port has no such limit
                    q = TestExsimParams.read('nfreq_500');
                    if ~isempty(err) || ~isempty(out) || p.nfreq ~= 501 || p.freq2 ~= single(100) || q.nfreq ~= 500 || ~isequal(size(q.slipWeights), size(p.slipWeights))
                        bad{end+1} = 'nfreq_501: the port must read 501 frequencies without a stop'; %#ok<AGROW>
                    end
                    continue
                end
                li = find(strcmp(TestExsimParams.LONG(:, 1), label));
                if ~isempty(li)
                    % Fortran cuts the string to the length of its character variable (title 60, f_stem 120, amplification
                    % file names 30): it truncates the name or stops when the cut name is not a file. The port keeps it whole.
                    what = TestExsimParams.LONG{li, 2};
                    want = longstr_(label);
                    if ~isempty(err) || ~isempty(out) || ~strcmp(p.(what), want) || p.n_crustal_amps ~= 5
                        bad{end+1} = sprintf('%s: long string not kept whole or full-name file not read', label); %#ok<AGROW>
                    end
                    continue
                end
                if ~TestExsimParams.has_values(label)   % Fortran STOP
                    if isempty(err) || ~strcmp(err.identifier, 'smsim:FortranStop:Value')
                        bad{end+1} = sprintf('%s: expected a Fortran stop, got %s', label, errid_(err)); %#ok<AGROW>
                    elseif ~strcmp(out, fstdout)
                        bad{end+1} = sprintf('%s: stop text differs: [%s] vs [%s]', label, out, fstdout); %#ok<AGROW>
                    end
                    continue
                end
                if ~isempty(err)
                    bad{end+1} = sprintf('%s: unexpected %s', label, errid_(err)); %#ok<AGROW>
                    continue
                end
                if ~strcmp(out, fstdout)
                    bad{end+1} = sprintf('%s: screen text differs: [%s] vs [%s]', label, out, fstdout); %#ok<AGROW>
                    continue
                end
                m = TestExsimParams.check_values(p, label);
                if ~isempty(m), bad{end+1} = m; end %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function write_params_matches_fortran(tc)
            % writePar output, line by line and character by character.
            labels = TestExsimParams.labels();
            bad = {}; n = 0;
            for k = 1:numel(labels)
                label = labels{k};
                if ~TestExsimParams.has_values(label) || any(strcmp(TestExsimParams.LONG(:, 1), label)) || strcmp(label, 'nfreq_501')
                    continue
                end
                [p, ~, err] = TestExsimParams.read(label);
                if ~isempty(err), bad{end+1} = sprintf('%s: %s', label, errid_(err)); continue, end %#ok<AGROW>
                got = write_text_(p);
                want = TestExsimRef.text([TestExsimRef.ref() '/params/' label '_parameters.out']);
                if ~strcmp(got, want), bad{end+1} = sprintf('%s: echo differs: %s', label, first_char_diff_(got, want)); end %#ok<AGROW>
                n = n + 1;
            end
            tc.verifyGreaterThan(n, 80);
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function every_branch_has_a_variant(tc)
            % The variants reach each branch of getInputParameters (checked on the Fortran values).
            seen = struct('ftype', {{}}, 'spec', {{}}, 'nlnw1', [], 'hyp', {{}}, 'slip', {{}}, 'papa', {{}}, 'move', {{}}, ...
                'reset', {{}}, 'kappa', [], 'stq', []);
            labels = TestExsimParams.labels();
            nstop = 0;
            for k = 1:numel(labels)
                lb = labels{k};
                if ~TestExsimParams.has_values(lb), nstop = nstop + 1; continue, end
                v = TestExsimRef.read_values([TestExsimRef.ref() '/params/' lb '_values.txt']);
                ft = v.fault_type{1};
                if isempty(ft), seen.ftype{end+1} = ' '; else, seen.ftype{end+1} = ft{1}(1); end
                seen.spec{end+1} = [v.specify_length{1}{1} v.specify_width{1}{1}];
                seen.nlnw1(end+1) = strcmp(v.nl{1}{1}, '1') && strcmp(v.nw{1}{1}, '1');
                seen.hyp{end+1} = [v.RandomHypocenters{1}{1} sprintf('%d', str2double(v.n_hypocenters{1}{1}) > 1)];
                seen.slip{end+1} = strtrim(v.islipweight{1}{1});
                seen.papa{end+1} = v.iPapaFlag{1}{1};
                seen.move{end+1} = [v.move_site{1}{1} v.isitecoordflag{1}{1}];
                seen.reset{end+1} = v.isitecoordflag_reset{1}{1};
                seen.kappa(end+1) = str2double(strrep(v.akappa_0{1}{1}, 'E', 'e')) == 0;
                seen.stq(end+1) = str2double(strrep(v.ft1{1}{1}, 'E', 'e')) == str2double(strrep(v.ft2{1}{1}, 'E', 'e'));
            end
            tc.verifyTrue(all(ismember({'S', 'R', 'N', 'U', 'X', ' '}, seen.ftype)));
            tc.verifyTrue(all(ismember({'TT', 'FF', 'FT', 'TF'}, seen.spec)));
            tc.verifyTrue(any(seen.nlnw1) && any(~seen.nlnw1));
            tc.verifyTrue(any(strcmp(seen.hyp, 'T1')) && any(strcmp(seen.hyp, 'F0')) && any(strcmp(seen.hyp, 'T0')));
            tc.verifyEqual(sort(unique(seen.slip)), {'-1', '0', '1'});
            tc.verifyTrue(all(ismember({'0', '1', '2'}, seen.papa)));
            tc.verifyTrue(all(ismember({'T1', 'T3', 'F2', 'F1', 'F3'}, seen.move)));
            tc.verifyEqual(sort(unique(seen.reset)), {'F', 'T'});
            tc.verifyTrue(any(seen.kappa) && any(~seen.kappa));
            tc.verifyTrue(any(seen.stq) && any(~seen.stq));
            tc.verifyGreaterThanOrEqual(nstop, 7);   % stops and run-time errors
        end

        function working_folder_is_the_default(tc)
            % Files named in the params file are opened relative to the working folder when base_dir is empty.
            old = cd(TestExsimParams.variants());
            back = onCleanup(@() cd(old));
            p = exsim.read_params('slip_file.params');
            tc.verifyEqual(p.n_crustal_amps, 5);
            tc.verifyEqual(size(p.slipWeights), [12 6]);
            clear back
        end

        function read_amps_false_and_get_amps(tc)
            v = TestExsimParams.variants();
            p = exsim.read_params([v '/amps_site3.params'], v, false);
            tc.verifyEqual(p.n_crustal_amps, 0);
            tc.verifyTrue(isempty(p.freq_crustal_amps) && ~p.amps_read);
            p = exsim.get_amps(p, v);
            tc.verifyEqual(p.n_site_amps, 3);
            tc.verifyEqual(p.freq_site_amps, single([0.5; 2.0; 20.0]));
            tc.verifyEqual(p.amp_site_amps, single([1.0; 1.5; 0.8]));
        end

        function title_is_kept_at_full_length(tc)
            % Fortran keeps 60 characters of the line (58 T after two leading blanks); the port keeps all 90.
            p = TestExsimParams.read('title_long');
            tc.verifyEqual(p.title, repmat('T', 1, 90));
            p = TestExsimParams.read('base');
            tc.verifyEqual(p.title, 'Runs for comparing EXSIM and SMSIM');
        end

        function rng_state_follows_the_random_weights(tc)
            % p.rng continues the sequence after the weights, and p.iseed is its integer state (the echo of writePar).
            p = TestExsimParams.read('slip_random_seed7');
            tc.verifyEqual(p.iseed_read, -7);
            tc.verifyTrue(p.rng.idum == p.iseed && p.iseed ~= p.iseed_read);
            q = TestExsimParams.read('slip_unity');
            tc.verifyTrue(q.rng.idum == q.iseed && q.iseed == q.iseed_read && q.iseed == -309);
        end

        function write_params_iseed_argument(tc)
            p = TestExsimParams.read('base');
            tc.verifySubstring(write_text_(p, -12345), 'iseed, nsims =       -12345    5');
        end

        function sample_run_check_files_agree_up_to_list_directed_spacing(tc)
            % Boore's own parameters file of run_check gives the same echo as our build, up to the list-directed lines.
            % Boore's exe was built with a compiler that writes list-directed REAL values with one blank between them (and
            % 0.00000000E+00 for zero), gfortran 16 uses wider fields, and its empty WRITE(unit,*) is a line with one blank.
            % Tokens are compared after removing that.
            rc = [TestExsimRef.exsim_dir() '/run_check'];
            p = exsim.read_params([rc '/exsim_dmb.params'], rc);
            ours = regexp(write_text_(p), '\n', 'split');
            boore = regexp(TestExsimRef.text([rc '/Sites_on_radial_line_from_midpoint_parameters.out']), '\n', 'split');
            boore = boore(cellfun(@(s) isempty(strfind(s, 'elapsed time')), boore)); %#ok<STREMP>
            n = 0;
            for i = 1:min(numel(ours), numel(boore))
                a = ours{i}; b = boore{i};
                if ~strcmp(a, b)
                    ta = strsplit(strtrim(a)); tb = strsplit(strtrim(b));
                    if isempty(strtrim(a)), ta = {}; end
                    if isempty(strtrim(b)), tb = {}; end
                    tc.assertEqual(numel(ta), numel(tb), sprintf('[%s] / [%s]', a, b));
                    for q = 1:numel(ta)
                        if ~strcmp(ta{q}, tb{q}), tc.verifyEqual(str2double(ta{q}), str2double(tb{q}), sprintf('[%s] / [%s]', a, b)); end
                    end
                    n = n + 1;
                end
            end
            tc.verifyEqual(n, 6);   % fr1 ... stq line, three gspread lines, two empty records (one blank in Boore's file)
            tc.verifyEqual(nnz(~cellfun(@(s) isempty(strtrim(s)), ours)), nnz(~cellfun(@(s) isempty(strtrim(s)), boore)));
        end
    end
end

function t = write_text_(p, iseed)
f = [tempname() '.out'];
fid = fopen(f, 'w');
if nargin < 2, exsim.write_params(fid, p); else, exsim.write_params(fid, p, iseed); end
fclose(fid);
t = TestExsimRef.text(f);
delete(f);
end

function s = errid_(err)
if isempty(err), s = 'no error'; else, s = [err.identifier ' (' strtok(err.message, newline) ')']; end
end

function s = longstr_(label)
switch label
    case 'title_long', s = repmat('T', 1, 90);
    case 'stem_over_120', s = repmat('t', 1, 130);
    case 'amps_name_over_30', s = 'crustal_amps_name_longer_than_30_chars.txt';
    case 'amps_name_leading_blank_30', s = 'crustal_amps_name_30_chars.txt';
end
end

function s = first_char_diff_(a, b)
n = min(numel(a), numel(b));
k = find(a(1:n) ~= b(1:n), 1);
if isempty(k), k = n + 1; end
s = sprintf('at character %d (%d against %d characters): [%s] vs [%s]', k, numel(a), numel(b), ...
    a(max(1, k - 20):min(numel(a), k + 20)), b(max(1, k - 20):min(numel(b), k + 20)));
end

function s = ftok_(ref, kk)
c = ref.(kk){1};
s = c{1};
end
