classdef TestRv < matlab.unittest.TestCase
    %TESTRV  gm_rv (get_motion, amom_rv, odeint, durations, oscillator corrections, peak factors) against the original
    %   Fortran, as test_rv.py. reference/harness/test_rv.for reproduces gm_rv_drvr for M = 4, 5, 6, 7.5 at 5, 20, 100 km
    %   (rrup = 0 as in the driver): PGD, PGV, PGA (iaorins 1) and oscillator response (iaorins 2, damping 0.05 and 0.02,
    %   nine periods), for ena.params with osc_crrctn 0 to 5 and for the Stafford, WNA and OFR example files, plus two
    %   points outside the BT tables. Each run writes the spectral moments, durations, number of extrema and zero
    %   crossings, rms, every peak factor and gmsim.
    %   Three tests per label: setup_values (rmod, f_ff, source scale, durations), motion_from_moments (the code after the
    %   moments, fed the Fortran moments) and gm_rv (the whole chain from the spectrum). Python subsets the cases for
    %   speed (a run costs 0.4 s); here the subsets are the same.
    %   Tolerance: the reference file holds 10 significant digits, so PRINT = 1e-9 for every quantity. Python needed up to
    %   1e-6 for the peak factors (float64 qromb, pf_dk80eq2pdf and BT12 tables); all of them are REAL here.
    properties (Constant)
        NAMES = strsplit(['gmsim amom0 amom1 amom2 amom4 ane anz eps_rv xi deltay deltay_prime anz_prime freq20 durex ' ...
            'dursource_calc durpath_calc trms rms_from_get_motion zup_used pk_rms_cl_1 pk_rms_cl_2 ' ...
            'pk_rms_cl_eq68 pk_cl_eq68 pk_rms_dk_2 pk_dk_2 pk_rms_dk80_eq2 pk_dk80_eq2 na_dk80_eq2 arias_rv ' ...
            'avib avib_bj84 avib_lp99 fosc rmod f_ff fa fb am0'])
        MAGS = [4.0 5.0 6.0 7.5]
        DISTS = [5.0 20.0 100.0]
        PERS = [0.02 0.05 0.1 0.2 0.5 1.0 2.0 5.0 10.0]
        DAMPS = [0.05 0.02]
        YNULL = double(single(-9.99))
        SETUP = {'rmod', 'f_ff', 'fa', 'fb', 'am0', 'durex', 'dursource_calc', 'durpath_calc'}
        CHECKED = {'deltay', 'eps_rv', 'xi', 'freq20', 'trms', 'rms_from_get_motion', 'ane', 'anz', 'avib', ...
            'avib_bj84', 'avib_lp99', 'zup_used', 'pk_rms_cl_1', 'pk_rms_cl_2', 'pk_rms_cl_eq68', 'pk_cl_eq68', ...
            'deltay_prime', 'anz_prime', 'pk_rms_dk_2', 'pk_dk_2', 'pk_rms_dk80_eq2', 'pk_dk80_eq2', ...
            'arias_rv', 'gmsim', 'amom0', 'amom1', 'amom2', 'amom4'}
        PRINT = 1e-9
    end
    properties (TestParameter)
        label = TestRv.labels()
    end
    methods (Static)
        function c = labels()
            txt = fileread([TestRef.harness() '/test_rv.cases']);
            ln = regexp(txt, '\r?\n', 'split');
            c = {};
            for i = 1:numel(ln)
                if ~isempty(strtrim(ln{i})), t = strsplit(strtrim(ln{i})); c{end+1} = t{1}; end %#ok<AGROW>
            end
        end
        function [p, d, fup] = load_case(label)
            p = TestRef.read_params_h([TestRef.ref() '/variants/rv_' label '.params'], false);
            d = TestRef.read_name_values([TestRef.ref() '/rv_' label '.txt']);
            fup = smsim.get_fup(p.fm, p.akappa, p.amp_cutoff);
        end
        function s = runs(label)
            %RUNS  Struct array (key, mag, dist, kind, id, ip) of the tested subset, as test_rv.runs.
            full = strcmp(label, 'ena_osc4');
            base_mr = [1 1; 2 1];
            if full
                [im, ir] = ndgrid(0:3, 0:2); mr = [im(:) ir(:)];
            else
                mr = base_mr;
            end
            s = struct('key', {}, 'mag', {}, 'dist', {}, 'kind', {}, 'id', {}, 'ip', {});
            for k = 1:size(mr, 1)
                for idv = 0:2
                    s(end+1) = struct('key', sprintf('gm_%d_%d_%d', mr(k, 1) + 1, mr(k, 2) + 1, idv), 'mag', TestRv.MAGS(mr(k, 1) + 1), ...
                        'dist', TestRv.DISTS(mr(k, 2) + 1), 'kind', 'gm', 'id', idv, 'ip', 0); %#ok<AGROW>
                end
            end
            for k = 1:size(mr, 1)
                im = mr(k, 1); ir = mr(k, 2);
                if full
                    if any(all(base_mr == [im ir], 2)), sel = [zeros(9, 1) (0:8)']; else, sel = [0 0; 0 3; 0 6; 1 4]; end
                elseif strncmp(label, 'ena_osc', 7)
                    sel = [zeros(9, 1) (0:8)'; 1 2; 1 5];
                else
                    sel = [0 1; 0 3; 0 5; 0 7];
                end
                for q = 1:size(sel, 1)
                    s(end+1) = struct('key', sprintf('osc_%d_%d_%d_%d', im + 1, ir + 1, sel(q, 1) + 1, sel(q, 2) + 1), ...
                        'mag', TestRv.MAGS(im + 1), 'dist', TestRv.DISTS(ir + 1), 'kind', 'osc', 'id', sel(q, 1), 'ip', sel(q, 2)); %#ok<AGROW>
                end
            end
            if strncmp(label, 'ena_osc', 7)
                edge = [8.5 20.0; 5.0 3000.0];   % outside the BT tables: M above 8, Rps above 1262 km
                for ie = 1:2
                    for idv = 0:2
                        s(end+1) = struct('key', sprintf('edge_%d_%d', ie, idv), 'mag', edge(ie, 1), 'dist', edge(ie, 2), ...
                            'kind', 'gm', 'id', idv, 'ip', 0); %#ok<AGROW>
                    end
                    s(end+1) = struct('key', sprintf('edge_%d_osc', ie), 'mag', edge(ie, 1), 'dist', edge(ie, 2), ...
                        'kind', 'osc', 'id', 0, 'ip', 4); %#ok<AGROW>
                end
            end
        end
        function [run, perosc] = make_run(p, sp)
            %MAKE_RUN  RunState and oscillator period for a case, set up the way gm_rv_drvr does (rrup = 0).
            if strcmp(sp.kind, 'gm')
                run = smsim.setup_run(p, sp.mag, sp.dist, 'rrup', 0.0, 'iaorins', 1, 'idva', sp.id);
                perosc = 0.0;
            else
                run = smsim.setup_run(p, sp.mag, sp.dist, 'rrup', 0.0, 'iaorins', 2, 'idva', 0, 'damp', TestRv.DAMPS(sp.id + 1));
                perosc = TestRv.PERS(sp.ip + 1);
            end
        end
        function f = fortran(d, key)
            v = TestRef.num(d, key);
            n = min(numel(v), numel(TestRv.NAMES));
            vv = v(1:n);
            nm = TestRv.NAMES(1:n);
            f = cell2struct(num2cell(vv(:)), nm(:), 1);
        end
        function compare(tc, label, sp, f, res)
            if abs(f.gmsim - TestRv.YNULL) < 1e-4   % Fortran leaves stale values after an early ynull return
                tc.assertEqual(single(res.gmsim), single(TestRv.YNULL), sprintf('%s %s: Fortran returns ynull', label, sp.key));
                return
            end
            tc.assertNotEqual(single(res.gmsim), single(TestRv.YNULL), sprintf('%s %s: MATLAB returns ynull', label, sp.key));
            for k = 1:numel(TestRv.CHECKED)
                n = TestRv.CHECKED{k};
                if strcmp(sp.kind, 'gm') && strncmp(n, 'avib', 4), continue, end   % not set for iaorins 1
                got = res.(n); want = f.(n);
                if strcmp(n, 'arias_rv') && ~(strcmp(sp.kind, 'gm') && sp.id == 2)
                    tc.assertEqual(got, 0.0);
                    continue
                end
                TestRef.assertClose(tc, got, want, TestRv.PRINT, 0, sprintf('%s %s %s', label, sp.key, n));
            end
        end
    end
    methods (Test)
        function setup_values(tc, label)
            [p, d] = TestRv.load_case(label);
            S = TestRv.runs(label);
            for i = 1:numel(S)
                sp = S(i);
                f = TestRv.fortran(d, sp.key);
                run = TestRv.make_run(p, sp);
                [ds, dp, ~] = smsim.durex(p, run.scale, run.rmod);
                dx = double(single(ds) + single(dp));   % REAL sum, as get_npts_for_td_calcs and get_motion form it
                got = [run.rmod, run.f_ff, run.scale.fa, run.scale.fb, run.scale.am0, dx, ds, dp];
                want = cellfun(@(n) f.(n), TestRv.SETUP);
                TestRef.assertClose(tc, got, want, TestRv.PRINT, 0, [label ' ' sp.key]);
            end
        end
        function motion_from_moments(tc, label)
            [p, d] = TestRv.load_case(label);
            S = TestRv.runs(label);
            for i = 1:numel(S)
                sp = S(i);
                f = TestRv.fortran(d, sp.key);
                [run, perosc] = TestRv.make_run(p, sp);
                if perosc, run.fosc = 1.0 / perosc; else, run.fosc = 1.0; end
                if run.iaorins > 1, run.idva = 0; end
                res = [];
                out = evalc('res = smsim.motion_from_moments(run, perosc, f.amom0, f.amom1, f.amom2, f.amom4);'); %#ok<NASGU>
                TestRv.compare(tc, label, sp, f, res);
            end
        end
        function gm_rv(tc, label)
            [p, d, fup] = TestRv.load_case(label);
            S = TestRv.runs(label);
            for i = 1:numel(S)
                sp = S(i);
                f = TestRv.fortran(d, sp.key);
                [run, perosc] = TestRv.make_run(p, sp);
                res = []; run2 = [];
                out = evalc('[res, run2] = smsim.gm_rv(run, fup, perosc);'); %#ok<NASGU>
                p = run2.params;   % gsprd_freq overwrites COMMON values, which the next setup_run sees (as the Fortran driver)
                TestRv.compare(tc, label, sp, f, res);
            end
        end
    end
end
