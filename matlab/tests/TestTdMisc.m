classdef TestTdMisc < matlab.unittest.TestCase
    %TESTTDMISC  Time-domain routines against the original Fortran, as test_td_misc.py (driver
    %   harness/test_td_misc.for, data td_misc.txt and td_smc_std.smc, td_smc_high.smc): wind_box, wind_exp, mnmax, rmvtrend,
    %   dcdt, acc2vd, accsqint with locate, the oscillator routines rdrvaa, rd_calc, rs_calc and icmpmx for 64 cases,
    %   avg_std, sort2, the ES formatter of smc files and smc_write (whole file).
    %   Tolerance: none. The Fortran driver prints single values with ten digits, so every result must equal the Fortran
    %   single value (0 ulp). The oscillator loops of the port run the Fortran statements in double in their order
    %   (the Python port solved the recursion with scipy.signal.lfilter and agreed to rtol 1e-5 only).
    properties (Constant)
        PERIODS = [0.02 0.05 0.09 0.12 0.5 1.0 5.0 20.0]
        DT = single(0.01)
    end
    properties (TestParameter)
        wbox_k = {1, 2, 3}
        wexp_k = {1, 2, 3}
        flag01 = {0, 1}
        osc = sprintfc_cases()
        smc_case = {'std', 'high'}
    end
    methods (Static)
        function d = D()
            d = TestRef.read_name_values([TestRef.ref() '/td_misc.txt']);
        end
        function v = sv(name)
            v = single(TestRef.num(TestTdMisc.D(), name));
        end
    end
    methods (Test)
        function wind_box_values(tc, wbox_k)
            nt = [0 20 51];
            want = TestTdMisc.sv(sprintf('wbox_%d', wbox_k));
            got = smsim.wind_box((1:230).', 10, 210, nt(wbox_k));
            tc.verifyEqual(max(TestRef.ulps(got, want)), 0);
        end
        function wind_exp_values(tc, wexp_k)
            eps_ = [0.2 0.1 0.05]; eta = [0.05 0.01 0.1];
            t = single(-0.5 + 0.0625 * (0:79)');
            want = TestTdMisc.sv(sprintf('wexp_%d', wexp_k));
            got = smsim.wind_exp(t, 2.0, eps_(wexp_k), eta(wexp_k));
            tc.verifyEqual(max(TestRef.ulps(got, want)), 0);
        end
        function mnmax_and_trend_removal(tc)
            y = TestTdMisc.sv('y');
            v = TestTdMisc.sv('mnmax');
            [lo, hi] = smsim.mnmax(y);
            [lo2, hi2, imin, imax] = smsim.mnmaxidx(y);
            tc.verifyEqual([lo hi lo2 hi2], v(1:4));
            tc.verifyEqual([imin imax], double(v(5:6)));   % Fortran indices are 1-based, as here
            tc.verifyEqual(max(TestRef.ulps(smsim.rmvtrend(y), TestTdMisc.sv('rmvtrend'))), 0);
            % the detrending of dcdt: the least-squares sums are single, as in the Fortran loops
            tc.verifyEqual(max(TestRef.ulps(smsim.dcdt(y, tc.DT, 1, numel(y), false, true), TestTdMisc.sv('dcdt_trend'))), 0);
        end
        function dcdt_mean_prints_debug_lines(tc)
            y = TestTdMisc.sv('y');
            scr = evalc('smsim.dcdt(y, tc.DT, 1, numel(y), true, false);');
            %#ok<*ASGLU>
            tc.verifyTrue(contains(scr, ' indx1, indx2, avy'));
            z = smsim.dcdt(y, tc.DT, 3, 50, true, false);
            tc.verifyEqual(mean(double(z(3:50))), 0, 'AbsTol', 1e-4 * double(max(abs(y))));
            % neither flag: unchanged
            tc.verifyEqual(smsim.dcdt(y, tc.DT, 1, numel(y), false, false), y(:));
        end
        function acc2vd_values(tc, flag01)
            y = TestTdMisc.sv('y');
            [acc, vel, dis] = smsim.acc2vd(y, tc.DT, logical(flag01), 0.3, -0.2);
            tc.verifyEqual(max(TestRef.ulps(acc, TestTdMisc.sv(sprintf('acc2vd_acc_%d', flag01)))), 0);
            tc.verifyEqual(max(TestRef.ulps(vel, TestTdMisc.sv(sprintf('acc2vd_vel_%d', flag01)))), 0);
            tc.verifyEqual(max(TestRef.ulps(dis, TestTdMisc.sv(sprintf('acc2vd_dis_%d', flag01)))), 0);
        end
        function accsqint_and_locate(tc, flag01)
            y = TestTdMisc.sv('y');
            [asq, acc] = smsim.accsqint(y, tc.DT, logical(flag01));
            tc.verifyEqual(max(TestRef.ulps(acc, TestTdMisc.sv(sprintf('accsqint_acc_%d', flag01)))), 0);
            tc.verifyEqual(max(TestRef.ulps(asq, TestTdMisc.sv(sprintf('accsqint_%d', flag01)))), 0);
            amx = asq(end);
            j = [smsim.locate(asq, single(0.05) * amx), smsim.locate(asq, single(0.75) * amx), smsim.locate(asq, single(0.95) * amx)];
            tc.verifyEqual(j, double(TestTdMisc.sv(sprintf('locate_%d', flag01))));
        end
        function oscillator(tc, osc)
            idmp = osc(1); ic = osc(2); ip = osc(3);
            y = TestTdMisc.sv('y').';
            if idmp == 2, damp = 0.05; else, damp = 0.0; end
            if ic == 1, d0 = 0.0; v0 = 0.0; else, d0 = 0.01; v0 = 0.02; end
            v = TestTdMisc.sv(sprintf('osc_%d_%d_%d', idmp, ic, ip));
            omega = v(1);
            tag = sprintf('damp %g ic %d T %g', damp, ic, tc.PERIODS(ip));
            [rd, rv, aa] = smsim.rdrvaa(y, omega, damp, tc.DT, d0, v0);
            tc.verifyEqual([rd rv aa], v(2:4), [tag ' rdrvaa']);
            tc.verifyEqual(smsim.rd_calc(y, omega, damp, tc.DT, d0, v0), v(5), [tag ' rd_calc']);
            [rd, rv, aa] = smsim.rs_calc(y, omega, damp, tc.DT, v0, d0, false);
            tc.verifyEqual([rd rv aa], v(6:8), [tag ' rs_calc']);
            [rd, rv, aa] = smsim.rs_calc(y, omega, damp, tc.DT, v0, d0, true);
            tc.verifyEqual([rd aa], v([9 10]), [tag ' rs_calc straight-line']);
            tc.verifyClass(rv, 'single');
        end
        function icmpmx_direct_peaks(tc)
            % icmpmx is called through rs_calc above for the periods shorter than 10 dt; here it is called directly and
            % the peaks must be those of rs_calc rounded to single
            y = double(TestTdMisc.sv('y'));
            pr = 0.05; w = 2 * pi / pr; d = 0.05;
            z = smsim.icmpmx(y, 0.01, pr, w, d);
            tc.verifyEqual(size(z), [1 3]);
            tc.verifyTrue(all(z > 0));
            [rd, ~, aa] = smsim.rs_calc(single(y), single(w), d, 0.01, 0, 0, true);
            tc.verifyEqual(single(z([1 3])), [rd aa]);
        end
        function avg_std_and_sort2(tc)
            d = TestTdMisc.D();
            v = single(TestRef.num(d, 'avgstd'));
            data = single(TestRef.num(d, 'avgstd_data')).';
            [a1, s1] = smsim.avg_std(data, 1);
            [a2, s2] = smsim.avg_std(data, 2);
            [a3, s3] = smsim.avg_std(data(1), 1);
            tc.verifyEqual(single([a1 s1 a2 s2 a3 s3]), v);
            [arr, brr] = smsim.sort2(single(TestRef.num(d, 'sort2_in')).', single(1:50));
            tc.verifyEqual(arr(:).', single(TestRef.num(d, 'sort2_arr')));
            tc.verifyEqual(double(brr(:)).', TestRef.num(d, 'sort2_brr'));
        end
        function fortran_es_formats(tc)
            cases = {1.688e-6, 10, 4, 1, ' 1.6880E-6'; -4.7891e-7, 10, 4, 1, '-4.7891E-7'; 0.0, 10, 4, 1, ' 0.0000E+0'; ...
                1.7e38, 15, 6, 2, '   1.700000E+38'};
            for i = 1:size(cases, 1)
                tc.verifyEqual(smsim.td_fortran_es(double(single(cases{i, 1})), cases{i, 2}, cases{i, 3}, cases{i, 4}), cases{i, 5});
            end
            tc.verifyEqual(smsim.td_fortran_es(1e-12, 10, 4, 1), repmat('*', 1, 10));   % exponent of two digits does not fit E1
            tc.verifyEqual(smsim.td_fortran_es(NaN, 9, 3, 1), '      NaN');
            tc.verifyEqual(smsim.td_fortran_es(-Inf, 9, 3, 1), '-Infinity');
            tc.verifyEqual(smsim.td_fortran_es(Inf, 5, 3, 1), '  Inf');
            tc.verifyEqual(smsim.td_fortran_es(1, 2, 3, 1), '**');
        end
        function smc_write_identical_to_fortran(tc, smc_case)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            y = TestTdMisc.sv('y').';
            if strcmp(smc_case, 'std'), itype = 1; scale = 1.0; prec = 'standard';
            else, itype = 2; scale = -1.0e-3; prec = 'HIGH'; end
            y = single(scale) * y;
            y(10) = single(5e-10);
            if strcmp(smc_case, 'std'), y(11) = single(-3e-12); y(12) = 0; end
            [ch, ih, rh] = smsim.default_heads();
            ih(17) = 2000; ih(16) = 3;
            rh(2) = single(1.0 / double(single(0.01)));
            out = fullfile(tmp.Folder, 'x.smc');
            evalc('smsim.smc_write(out, y, ch, itype, ih, rh, {''|''; ''| test comment line''; ''|''}, prec);');
            want = TdCmp.splitlines(TdCmp.read([TestRef.ref() '/td_smc_' smc_case '.smc']));
            got = TdCmp.splitlines(TdCmp.read(out));
            tc.assertEqual(numel(got), numel(want));
            bad = find(~strcmp(got(:), want(:)), 3);
            tc.verifyEmpty(bad, sprintf('first differing lines %s', mat2str(bad)));
        end
        function smc_read_round_trip(tc)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            y = TestTdMisc.sv('y').';
            [ch, ih, rh] = smsim.default_heads();
            ih(17) = numel(y); ih(16) = 2;
            rh(2) = single(100);
            out = fullfile(tmp.Folder, 'r.smc');
            evalc('smsim.smc_write(out, y, ch, 1, ih, rh, {''| first''; ''| second''}, ''standard'');');
            [z, ch2, ih2, rh2, com] = smsim.smc_read(out, 0, -1);
            tc.verifyEqual(numel(z), numel(y));
            tc.verifyEqual(ih2(17), numel(y));
            tc.verifyEqual(rh2(2), single(100));
            tc.verifyEqual(strtrim(com{2}), '| second');
            tc.verifyEqual(strtrim(ch2{1}), '1 UNCORRECTED ACCELEROGRAM');
            % the series is stored with five digits
            tc.verifyEqual(double(z), double(y), 'AbsTol', 1e-4 * double(max(abs(y))), 'RelTol', 1e-4);
            % skip and length in seconds
            [z2, ~, ih3] = smsim.smc_read(out, 0.1, 0.2);
            tc.verifyEqual(numel(z2), 20);
            tc.verifyEqual(ih3(17), 20);
            tc.verifyEqual(double(z2), double(z(11:30)));
            [z3, ~, ih4] = smsim.smc_read(out, 0.1, 0);
            tc.verifyEmpty(z3);
            tc.verifyEqual(ih4(17), 0);
            [z4, ~, ih5] = smsim.smc_read(out, 0.5, 1e6);
            tc.verifyEqual(ih5(17), numel(y) - 50);
            tc.verifyEqual(numel(z4), numel(y) - 50);
        end
        function smc_read_unevenly_sampled(tc)
            tmp = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            y = single((1:20)');
            [ch, ih, rh] = smsim.default_heads();   % real_head(2) = real_head(1) = null: unevenly sampled
            ih(17) = 20; ih(16) = 0;
            out = fullfile(tmp.Folder, 'u.smc');
            evalc('smsim.smc_write(out, y, ch, 1, ih, rh, {}, ''standard'');');
            [z, ~, ih2] = smsim.smc_read(out, 0, -1);
            tc.verifyEqual(ih2(17), 2);
            tc.verifyEqual(z, zeros(2, 1, 'single'));
        end
    end
end

function c = sprintfc_cases()
% osc parameter: struct of [idmp ic ip] for the 32 cases, named damp<idmp>_ic<ic>_T<ip>
c = struct();
for a = 1:2
    for b = 1:2
        for p = 1:8
            c.(sprintf('damp%d_ic%d_T%d', a, b, p)) = [a b p];
        end
    end
end
end
