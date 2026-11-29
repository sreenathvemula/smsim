classdef TestFastCore < matlab.unittest.TestCase
    %TESTFASTCORE  The two fixes of the exact core made with the fast code, and the zup_used output of the fast random-vibration code.
    %   * smsim.powf (private/crt_hybrid) broadcasts a column against a row as x .^ y does, and keeps -0, Infinity and NaN
    %     unchanged by the broadcast. Before, powf of a column and a row stopped with an array-size error.
    %   * smsim.rdrvaa and smsim.rs_calc with damping of 1 or more (sqrt(1 - damp^2) of a negative number): MATLAB's sqrt gives a
    %     complex number, Fortran gives NaN. rdrvaa uses NaN (smsim.rdrvaa: realsqrt_nan), so every state is NaN, a NaN is never above
    %     the running peak and the peak stays 0, as in Fortran and in smsim.oscillator.rdrvaa (nanmax with initial 0) and
    %     exsim.rdrvaa_peak. The result is a real single. The fast code (smsim.fast.peak_rd) gives the same value.
    %   * smsim.rv_cl68_fast returns zup_used as Fortran finds it (REAL steps of 0.1 while the REAL integrand is zero): the value
    %     printed as zupusd in the summary and column files of the random-vibration programs.
    properties (TestParameter)
        damping = {1.0, 1.0000001, 1.5, 3.0, 100.0}
    end
    methods (Test)
        function powf_broadcasts_a_column_against_a_row(tc)
            x = single([1; 2.5; 0; 7]);
            y = single([0.5 1 2 -1.5 0]);
            z = smsim.powf(x, y);
            tc.verifyEqual(size(z), [4 5]);
            tc.verifyClass(z, 'single');
            [xx, yy] = ndgrid(x, y);
            tc.verifyEqual(z, smsim.powf(xx, yy));
            for i = 1:4
                for j = 1:5
                    tc.verifyEqual(z(i, j), smsim.powf(x(i), y(j)), sprintf('element (%d,%d)', i, j));
                end
            end
            % a row against a column, a scalar against either, and equal shapes keep their results
            tc.verifyEqual(smsim.powf(y, x), smsim.powf(repmat(y, 4, 1), repmat(x, 1, 5)));
            tc.verifyEqual(size(smsim.powf(single(10), x)), [4 1]);
            tc.verifyEqual(size(smsim.powf(x, single(2))), [4 1]);
            tc.verifyEqual(smsim.powf(x, x), smsim.powf(x, x(:)));
            % values that broadcasting must not change: -0 raised to an odd integer, Infinity, NaN, a negative base
            w = smsim.powf(single([-0; Inf; NaN; -2]), single([3 0.5 -1]));
            tc.verifyEqual(w(1, 1), single(-0));
            tc.verifyEqual(1 / double(w(1, 1)), -Inf);
            tc.verifyEqual(w(1, 3), single(-Inf));   % pow(-0, -1) = -Infinity
            tc.verifyEqual(w(2, 1), single(Inf));
            tc.verifyTrue(isnan(w(3, 2)));
            tc.verifyEqual(w(4, 1), single(-8));
            tc.verifyTrue(isnan(w(4, 2)));   % powf(-2, 0.5) is NaN in C
        end
        function powf_stops_on_incompatible_sizes(tc)
            tc.verifyError(@() smsim.powf(single([1 2 3]), single([1 2])), 'smsim:crt_hybrid:size');
        end
        function rdrvaa_with_damping_of_one_or_more_gives_a_real_zero_peak(tc, damping)
            a = single(sin(0.37 * (1:500)') + 0.2);
            [rd, rv, aa] = smsim.rdrvaa(a, 2 * pi / 0.5, damping, 0.01);
            tc.verifyTrue(isreal(rd) && isreal(rv) && isreal(aa));
            tc.verifyClass(rd, 'single');
            tc.verifyEqual([rd rv aa], single([0 0 0]));
            tc.verifyEqual(smsim.rs_calc(a, 2 * pi / 0.5, damping, 0.01, 0, 0, false), single(0));
            tc.verifyEqual(exsim.rdrvaa_peak(a, 2 * pi / 0.5, damping, 0.01), single(0));
            tc.verifyEqual(smsim.fast.peak_rd(double(a), 0.01, 2 * pi / 0.5, damping), 0);
        end
        function rdrvaa_agrees_with_the_exsim_routine_for_ordinary_input(tc)
            a = single(sin(0.37 * (1:3000)') .* exp(-(1:3000)' / 1500));
            for damp = [0 0.02 0.3 0.9]
                for om = [0.5 3 20 200]
                    tc.verifyEqual(smsim.rdrvaa(a, om, damp, 0.01), exsim.rdrvaa_peak(a, om, damp, 0.01), sprintf('damp %g omega %g', damp, om));
                end
            end
        end
        function rdrvaa_with_zero_omega_or_negative_damping_follows_ieee_arithmetic(tc)
            % omega = 0 divides by zero: NaN states, peak 0. Damping < 0 makes the states grow: a huge but real peak
            a = single(sin(0.37 * (1:200)'));
            tc.verifyEqual(smsim.rdrvaa(a, 0, 0.05, 0.01), exsim.rdrvaa_peak(a, 0, 0.05, 0.01));
            r = smsim.rdrvaa(a, 6, -0.5, 0.01);
            tc.verifyTrue(isreal(r) && r > 0);
            tc.verifyEqual(r, exsim.rdrvaa_peak(a, 6, -0.5, 0.01));
        end
        function rv_cl68_fast_zup_used_is_the_fortran_value(tc)
            % the REAL integrand is exactly zero from z = 4.3 on for the usual (an, xi): zup 10 is lowered by steps of 0.1, then
            % raised one step. smsim.cl68_numrcl_int has the Fortran loop.
            cases = [300 0.7; 20 0.5; 1000 0.9; 50 0.95; 5 0.3];
            for k = 1:size(cases, 1)
                [pf_e, z_e] = smsim.cl68_numrcl_int(cases(k, 1), cases(k, 2), 10.0);
                [pf_f, z_f] = smsim.rv_cl68_fast(cases(k, 1), cases(k, 2), 10.0);
                tc.verifyEqual(z_f, z_e, sprintf('zup_used for an %g, xi %g', cases(k, 1), cases(k, 2)));
                tc.verifyLessThan(abs(pf_f / pf_e - 1), 1e-4, 'the factor');
            end
        end
        function rv_cl68_fast_zup_used_over_a_sweep_of_extrema_and_xi(tc)
            % 300 random (an, xi) pairs: zup_used equals the Fortran loop (REAL integrand with the C-runtime functions)
            rs = RandStream('mt19937ar', 'Seed', 7);
            an = 1.33 + 4000 * rs.rand(1, 300) .^ 3;
            xi = 0.02 + 0.98 * rs.rand(1, 300) .^ 0.3;
            bad = 0;
            for k = 1:numel(an)
                z = single(10); step = single(0.1);
                while smsim.cl68_integrand(z, xi(k), an(k)) == 0.0, z = z - step; end
                want = double(z + step);
                [~, got] = smsim.rv_cl68_fast(an(k), xi(k), 10.0);
                bad = bad + (got ~= want);
            end
            tc.verifyEqual(bad, 0, 'pairs with a different zup_used');
        end
    end
end
