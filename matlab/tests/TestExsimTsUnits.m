classdef TestExsimTsUnits < matlab.unittest.TestCase
    %TESTEXSIMTSUNITS  Time-series, averaging and response routines of EXSIM_DMB against the Fortran originals. Port of
    %   test_ts_units.py. reference/harness/exsim/test_ts_units.for calls the original routines on fixed inputs and
    %   writes reference/data/exsim/ts_units.txt. Routines that EXSIM shares with SMSIM (fork, accsqint, avg_std, dcdt,
    %   rmvtrend, rs_calc, ran1, gasdev) are tested through the EXSIM originals. Tolerance: none, every single array
    %   and scalar equals the Fortran value bit for bit (NaN equals NaN).
    methods (Static)
        function V = vals()
            persistent X
            if isempty(X), X = TestExsimRef.read_values([TestExsimRef.ref() '/ts_units.txt']); end
            V = X;
        end
    end
    methods (Test)
        function window_cases(tc)
            bad = {};
            P = {[1 50 5], [1 333 16], [1 1001 100], [3 120 7]};
            for ic = 1:4
                want = v_(sprintf('window%d', ic)); n = numel(want);
                got = exsim.window((1:n)' - 2, P{ic}(1), P{ic}(2), P{ic}(3));
                bad = [bad, cmp_(got, want, sprintf('window%d', ic))]; %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function wind2_cases(tc)
            bad = {};
            P = {[1 50 5], [1 333 16], [1 1001 100], [3 120 7]};
            T = {[9.6 0.2 0.2], [1.7 0.3 0.1], [33.3 0.2 0.2]};
            for ic = 1:4
                for k = 1:3
                    nm = sprintf('wind2_%d_%d', ic, k);
                    want = v_(nm); n = numel(want);
                    got = exsim.wind2((1:n)' - 2, P{ic}(1), P{ic}(2), P{ic}(3), T{k}(1), T{k}(2), T{k}(3));
                    bad = [bad, cmp_(got, want, nm)]; %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function wind2_scalar(tc)
            a = exsim.wind2(5, 1, 50, 5, 9.6, 0.2, 0.2);
            b = exsim.wind2([5; 6], 1, 50, 5, 9.6, 0.2, 0.2);
            tc.verifyEqual(a, b(1));
            tc.verifyEqual(exsim.window(60, 1, 50, 5), single(0));
        end

        function padding_cases(tc)
            ns = [1 2 3 5 100 1000 4096 40000];
            bad = {};
            for ic = 1:8
                x = ones(70000, 1, 'single');
                [out, nn] = exsim.padding(x, ns(ic));
                if nn ~= scal_(sprintf('padding_n%d', ic)), bad{end+1} = sprintf('padding n%d size', ic); end %#ok<AGROW>
                if double(sum(double(out(1:nn)))) ~= scal_(sprintf('padding_sum%d', ic)), bad{end+1} = sprintf('padding sum%d', ic); end %#ok<AGROW>
                if sum(x) ~= 70000, bad{end+1} = 'input changed'; end %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function makeitcomplex_avg_peak(tc)
            x = exsim.makeitcomplex(single([]), 0);
            tc.verifyEmpty(x);
            want = cx_('makeitcomplex');
            tc.verifyEqual(numel(want), 3000);
            tc.verifyTrue(all(imag(want) == 0));
            got = exsim.makeitcomplex(real(want), 3000);
            tc.verifyClass(got, 'single');
            tc.verifyTrue(isequal(got, want));
            y = v_('peak_in');
            c = complex(real(want), y);
            names = {'avg3000', 'avg1', 'avg2049'}; ns = [3000 1 2049];
            for k = 1:3
                tc.verifyEqual(double(exsim.avg(ns(k), c)), scal_(names{k}), names{k});
            end
            tc.verifyEqual(double(exsim.findpeakvalue(3000, y)), scal_('peak3000'));
            tc.verifyEqual(double(exsim.findpeakvalue(10, zeros(10, 1, 'single'))), 0);
            tc.verifyEqual(scal_('peakzero'), 0);
        end

        function sum4averagefa_cases(tc)
            bad = {};
            V = TestExsimTsUnits.vals();
            for itype = 1:3
                fa_first = TestExsimRef.arr(V.fa_first{itype});
                rng = smsim.Rng(-99);
                accum = zeros(40, 1, 'single'); nn = zeros(40, 1);
                for k = 1:7
                    fa = zeros(40, 1, 'single');
                    for i = 1:40
                        fa(i) = single(20) * (rng.ran1() - single(0.1));
                        if mod(i, 9) == 0, fa(i) = single(-9.999); end
                    end
                    if k == 1 && ~isequal(fa, fa_first), bad{end+1} = sprintf('fa_first %d', itype); end %#ok<AGROW>
                    [accum, nn] = exsim.sum4averagefa(accum, fa, 40, nn, itype);
                end
                if ~isequal(nn, double(vi_(sprintf('nn_fas%d', itype)))), bad{end+1} = sprintf('nn_fas%d', itype); end %#ok<AGROW>
                bad = [bad, cmp_(accum, v_(sprintf('accum_fas%d', itype)), sprintf('accum_fas%d', itype))]; %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function average_y_cases(tc)
            bad = {};
            for itype = 1:3
                rng = smsim.Rng(-55);
                accy = single(0);
                for k = 1:9
                    yy = single(50) * rng.ran1() + single(0.01);
                    accy = exsim.sum4averagey(accy, yy, itype);
                end
                if double(accy) ~= scal_(sprintf('accum_y%d', itype)), bad{end+1} = sprintf('accum_y%d', itype); end %#ok<AGROW>
                if double(exsim.computeaveragey(accy, 9, itype)) ~= scal_(sprintf('average_y%d', itype)), bad{end+1} = sprintf('average_y%d', itype); end %#ok<AGROW>
                if double(exsim.computeaveragey(0, 9, itype)) ~= scal_(sprintf('average_y_zero%d', itype)), bad{end+1} = sprintf('average_y_zero%d', itype); end %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function average_bad_flags(tc)
            [out, err] = stop_(@() exsim.sum4averagey(0, 1, 4));
            tc.verifyEqual(err, 'smsim:FortranStop:Value');
            tc.verifyEqual(out, [smsim.ld_line(' ERROR, iflagpsa_avg not 1, 2, or 3; = ', int32(4)) newline]);
            [out, err] = stop_(@() exsim.computeaveragey(1, 2, 0));
            tc.verifyEqual(err, 'smsim:FortranStop:Value');
            tc.verifyEqual(out, [smsim.ld_line(' ERROR, iflagpsa_avg not 1, 2, or 3; = ', int32(0)) newline]);
            [out, err] = stop_(@() exsim.sum4averagefa(zeros(2, 1, 'single'), ones(2, 1, 'single'), 2, zeros(2, 1), 7));
            tc.verifyEqual(err, 'smsim:FortranStop:Value');
            tc.verifyEqual(out, [smsim.ld_line(' ERROR, iflagfas_avg not 1, 2, or 3; = ', int32(7)) newline]);
        end

        function computefaccn_cases(tc)
            bad = {};
            for ic = 1:4
                x = v_(sprintf('faccn_in%d', ic));
                dt = single(scal_(sprintf('faccn_dt%d', ic)));
                freq = v_(sprintf('faccn_freq%d', ic));
                want = v_(sprintf('faccn_fa%d', ic));
                x0 = x;
                got = exsim.computefaccn(x, numel(x), dt, numel(freq), freq);
                if ~isequal(x, x0), bad{end+1} = sprintf('faccn %d input changed', ic); end %#ok<AGROW>
                if ~isequal(got == single(-9.999), want == single(-9.999)), bad{end+1} = sprintf('faccn %d -9.999 pattern', ic); end %#ok<AGROW>
                ok = want > 0;
                bad = [bad, cmp_(got(ok), want(ok), sprintf('faccn %d', ic))]; %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function computeresponse_cases(tc)
            bad = {};
            V = TestExsimTsUnits.vals();
            for ic = 1:3
                x = v_(sprintf('resp_in%d', ic));
                pr = TestExsimRef.arr(V.(sprintf('resp_pars%d', ic)){1});
                freq = v_(sprintf('resp_freq%d', ic));
                [psa, a] = exsim.computeresponse(x, pr(1), pr(2), pr(3), numel(freq), freq);
                bad = [bad, cmp_(a, v_(sprintf('resp_out%d', ic)), sprintf('resp_out%d (zeroed tail)', ic))]; %#ok<AGROW>
                if nnz(a == 0) <= 100, bad{end+1} = sprintf('resp %d tail not zeroed', ic); end %#ok<AGROW>
                bad = [bad, cmp_(psa, v_(sprintf('resp_psa%d', ic)), sprintf('psa%d', ic))]; %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function acc2v_and_accsqint(tc)
            x = v_('acc_in'); dt = 0.01;
            bad = {};
            flags = [false true];
            for ic = 1:2
                [vel, acc] = exsim.acc2v(x, dt, flags(ic));
                bad = [bad, cmp_(vel, v_(sprintf('acc2v_vel%d', ic)), 'acc2v vel'), cmp_(acc, v_(sprintf('acc2v_acc%d', ic)), 'acc2v acc')]; %#ok<AGROW>
                [o, acc2] = smsim.accsqint(x, dt, flags(ic));
                bad = [bad, cmp_(o, v_(sprintf('accsqint_out%d', ic)), 'accsqint'), cmp_(acc2, v_(sprintf('accsqint_acc%d', ic)), 'accsqint acc')]; %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function rmvtrend_dcdt_avgstd(tc)
            x = v_('acc_in');
            bad = cmp_(smsim.rmvtrend(x), v_('rmvtrend'), 'rmvtrend');
            C = {[1 777 true false], [1 777 false true], [100 600 false true], [50 500 true false]};
            for ic = 1:4
                c = C{ic};
                [~, z] = evalc('smsim.dcdt(x, 0.01, c(1), c(2), logical(c(3)), logical(c(4)))');
                bad = [bad, cmp_(z, v_(sprintf('dcdt%d', ic)), sprintf('dcdt%d', ic))]; %#ok<AGROW>
            end
            rng = smsim.Rng(-4242);
            rng.ran1_array(777);
            V = TestExsimTsUnits.vals();
            for ic = 1:2
                data = single(0.5) + single(10) * rng.ran1_array(50);
                [a, sd] = smsim.avg_std(data, ic);
                want = V.(sprintf('avg_std%d', ic)){1};
                if single(a) ~= TestExsimRef.tok(want{1}) || single(sd) ~= TestExsimRef.tok(want{2})
                    bad{end+1} = sprintf('avg_std%d', ic); %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function dcdt_prints_two_debug_lines(tc)
            x = v_('acc_in');
            out = evalc('smsim.dcdt(x, 0.01, 1, 777, true, false);');
            ln = regexp(strtrim(out), '\n', 'split');
            tc.verifyEqual(numel(ln), 2);
            tc.verifyEqual(strtrim(ln{1}), 'indx1, indx2, avy');
        end

        function get_npw2_cases(tc)
            V = TestExsimTsUnits.vals();
            bad = {};
            for k = 1:numel(V.get_npw2)
                t = V.get_npw2{k};
                n = str2double(t{1}); want = str2double(t{2}); sg = str2double(t{3});
                if exsim.get_npw2(n, sg) ~= want, bad{end+1} = sprintf('get_npw2(%d,%g)', n, sg); end %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function rs_calc_cases(tc)
            V = TestExsimTsUnits.vals();
            bad = {};
            args = [0.02 0 0; 0.02 0.1 -0.2];
            for ic = 1:4
                rng = smsim.Rng(-17 - ic);
                y = single(80) * (rng.ran1_array(600) - single(0.5));
                if ic == 4 && ~isequal(y, v_('rs_calc_in')), bad{end+1} = 'rs_calc_in'; end %#ok<AGROW>
                nm = {sprintf('rs_calc%d', ic), sprintf('rs_calc_ic%d', ic)};
                for q = 1:2
                    t = V.(nm{q}){1};
                    w = cellfun(@str2double, strrep(t, 'E', 'e'));
                    [rd, rv, aa] = smsim.rs_calc(y, w(1), w(2), args(q, 1), args(q, 2), args(q, 3), ic >= 3);
                    got = single([rd rv aa]);
                    if ~isequal(got, single(w(3:5))), bad{end+1} = sprintf('%s: got %s want %s', nm{q}, mat2str(double(got), 9), mat2str(w(3:5), 9)); end %#ok<AGROW>
                end
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function fork_cases(tc)
            bad = {};
            for ic = 1:6
                x = cx_(sprintf('fork_in%d', ic));
                fwd = smsim.fork(x, -1);
                inv = smsim.fork(fwd, +1);
                bad = [bad, cmp_(real(fwd), real(cx_(sprintf('fork_fwd%d', ic))), 'fwd re'), cmp_(imag(fwd), imag(cx_(sprintf('fork_fwd%d', ic))), 'fwd im'), ...
                    cmp_(real(inv), real(cx_(sprintf('fork_inv%d', ic))), 'inv re'), cmp_(imag(inv), imag(cx_(sprintf('fork_inv%d', ic))), 'inv im')]; %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function ran1_gasdev_sequences(tc)
            r = smsim.Rng(-309);
            bad = cmp_(r.ran1_array(3000), v_('ran1'), 'ran1');
            r = smsim.Rng(-309);
            bad = [bad, cmp_(r.gasdev_array(3000), v_('gasdev'), 'gasdev')];
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function mavropapa_cases(tc)
            V = TestExsimTsUnits.vals();
            bad = {};
            for ic = 1:3
                x = v_(sprintf('papa_in%d', ic));
                w = cellfun(@str2double, strrep(V.(sprintf('papa_pars%d', ic)){1}, 'E', 'e'));   % dt amag gama nu t0 peak
                want = v_(sprintf('papa_out%d', ic));
                [out, n] = exsim.mavropapa(x, numel(x), w(3), w(4), w(5), w(2), w(6), w(1));
                if n ~= numel(x), bad{end+1} = sprintf('papa%d n', ic); end %#ok<AGROW>
                bad = [bad, cmp_(out, want, sprintf('mavropapa%d', ic))]; %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end

        function computestochasticwave_cases(tc)
            V = TestExsimTsUnits.vals();
            bad = {};
            for ic = 1:8
                pr = TestExsimRef.arr(V.(sprintf('sw_pars%d', ic)){1});
                ip = cellfun(@str2double, V.(sprintf('sw_ipars%d', ic)){1});
                p = struct('rho', pr(1), 'beta', pr(2), 'prtitn', pr(3), 'rtp', pr(4), 'fs', pr(5), 'fmax', pr(6), ...
                    'akappa', pr(7), 'taper', pr(8), 'dt', pr(9), 'totalMoment', pr(10), 'pi', pr(16), ...
                    'iwind', ip(1), 'nsubs', ip(3));
                rmoment = pr(11); rdist = pr(12); f0m = pr(13); f0l = pr(14); dsub = pr(15);
                iflsf = ip(2); npadl = ip(4); ifft = ip(6);
                want_amp = v_(sprintf('sw_amp%d', ic));
                rng = smsim.Rng(-309 - ic);
                st = exsim.Stages();
                [seism, hij, c4, fc4] = exsim.computestochasticwave(p, rng, npadl, rmoment, rdist, f0m, f0l, dsub, iflsf, ifft, @(f, a1, a2, a3, a4, a5, a6, a7) spectra_(want_amp, f), st);
                h = TestExsimRef.arr(V.(sprintf('sw_hij%d', ic)){1});
                if hij ~= h(1) || c4 ~= h(2) || fc4 ~= h(3), bad{end+1} = sprintf('sw%d hij/c4taper/fc4taper', ic); end %#ok<AGROW>
                bad = [bad, cmp_(seism, v_(sprintf('sw_seism%d', ic)), sprintf('seism%d', ic))]; %#ok<AGROW>
                if isempty(st.get('noise')) || isempty(st.get('scaled')), bad{end+1} = 'stages empty'; end %#ok<AGROW>
            end
            tc.verifyEmpty(bad, strjoin(bad, newline));
        end
    end
end

function a = v_(name)
V = TestExsimTsUnits.vals();
a = TestExsimRef.arr(V.(name){1});
end

function a = vi_(name)
V = TestExsimTsUnits.vals();
a = cellfun(@str2double, V.(name){1})';
end

function s = scal_(name)
a = v_(name);
s = double(a(1));
end

function c = cx_(name)
a = v_(name);
c = complex(a(1:2:end), a(2:2:end));
end

function bad = cmp_(got, want, what)
got = single(got(:)); want = single(want(:));
bad = {};
if numel(got) ~= numel(want)
    bad = {sprintf('%s: %d values, want %d', what, numel(got), numel(want))};
elseif ~isequaln(got, want)
    j = find(~((got == want) | (isnan(got) & isnan(want))), 1);
    bad = {sprintf('%s: first difference at %d: got %.9g, want %.9g', what, j, got(j), want(j))};
end
end

function [out, id] = stop_(f)
id = '';
out = evalc('try, f(); catch ME_, id = ME_.identifier; end');
end

function a = spectra_(want_amp, f)
if numel(f) ~= numel(want_amp), error('TestExsimTsUnits:size', 'frequency count differs'); end
a = want_amp;
end
