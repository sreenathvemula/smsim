classdef TestF32math < matlab.unittest.TestCase
    %TESTF32MATH  The single-precision math helpers (smsim.powf, expf, logf, log10f, cosf, sinf, atanf, tanhf, coshf,
    %   tanf, sqrtf, ifix, wrap32 and the f32_* rounding functions), as test_f32_exact.py::test_array_c_functions_equal_scalar
    %   and test_extreme_units_coord.py::test_f32math_ieee_results.
    %   Reference: tests/data/crt_ref.bin, written by tests/data/make_crt_ref.py from the C runtime ucrtbase.dll that the
    %   gfortran executables call (20000 random arguments per function and a block of special values). The values of the
    %   whole spectrum chain against gfortran output are in TestSpect.
    %   MATLAB's own single functions are NOT the C runtime: measured on 200000 random arguments they differ from
    %   ucrtbase in 11 percent (powf), 10 percent (expf), 4 percent (logf), 10 percent (log10f), 3 percent (cosf and sinf),
    %   6 percent (tanhf), 25 percent (coshf) and 7 percent (atanf) of the values, by at most 1 ulp (2 ulp for log10f
    %   and tanhf). A last-bit difference changes the sample count, and the step sequence of the adaptive random-vibration
    %   integrals, so they are therefore not used. The
    %   smsim functions equal the C runtime at 0 ulp (measured, 200000 arguments each) because they call it through .NET
    %   MathF, and by rounding a double result only where it is not near a rounding midpoint.
    properties (TestParameter)
        fname = {'powf', 'expf', 'logf', 'log10f', 'cosf', 'sinf', 'atanf', 'tanhf', 'coshf', 'tanf'}
    end
    methods (Static)
        function D = load_ref()
            persistent R
            if isempty(R)
                fid = fopen([fileparts(mfilename('fullpath')) '/data/crt_ref.bin'], 'r');
                v = fread(fid, inf, 'single=>single');
                fclose(fid);
                N = 20000; NS = 17;
                NN = NS * NS;
                R = struct();
                R.powf = struct('x', v(1:N), 'y', v(N + 1:2 * N), 'z', v(2 * N + 1:3 * N), ...
                    'sx', v(3 * N + 1:3 * N + NN), 'sy', v(3 * N + NN + 1:3 * N + 2 * NN), 'sz', v(3 * N + 2 * NN + 1:3 * N + 3 * NN));
                pos = 3 * N + 3 * NN;
                for nm = {'expf', 'logf', 'log10f', 'cosf', 'sinf', 'atanf', 'tanhf', 'coshf', 'tanf'}
                    R.(nm{1}) = struct('x', v(pos + 1:pos + N), 'z', v(pos + N + 1:pos + 2 * N), ...
                        'sx', v(pos + 2 * N + 1:pos + 2 * N + NS), 'sz', v(pos + 2 * N + NS + 1:pos + 2 * N + 2 * NS));
                    pos = pos + 2 * N + 2 * NS;
                end
            end
            D = R;
        end
        function n = maxulp()
            n = double(~smsim.crt_available());
        end
    end
    methods (Test)
        function c_runtime_is_available(tc)
            % The port needs .NET Core for the exact C runtime functions; without it the tests allow 1 ulp.
            tc.verifyTrue(smsim.crt_available() || ~isempty(getenv('SMSIM_NO_CRT')) || ~ispc, 'C runtime functions not reachable');
        end
        function c_function_equals_c_runtime(tc, fname)
            D = TestF32math.load_ref();
            r = D.(fname);
            f = str2func(['smsim.' fname]);
            if strcmp(fname, 'powf')
                got = f(r.x, r.y); sp = f(r.sx, r.sy);
            else
                got = f(r.x); sp = f(r.sx);
            end
            TestRef.assertUlp(tc, got, r.z, TestF32math.maxulp(), [fname ' random arguments']);
            TestRef.assertUlp(tc, sp, r.sz, TestF32math.maxulp(), [fname ' special values']);
            % the scalar call equals the array call element by element
            k = [1 7 100 5000];
            for i = k
                if strcmp(fname, 'powf'), s = f(r.x(i), r.y(i)); else, s = f(r.x(i)); end
                tc.verifyEqual(s, got(i));
            end
        end
        function sqrtf_is_correctly_rounded_and_nan_for_negative(tc)
            tc.verifyEqual(smsim.sqrtf(single(4)), single(2));
            tc.verifyTrue(isnan(smsim.sqrtf(single(-1))));
            tc.verifyEqual(smsim.sqrtf(single(2)), single(sqrt(2)));
            tc.verifyTrue(isreal(smsim.sqrtf(single(-1))));
        end
        function ieee_results_for_arguments_outside_the_domain(tc)
            % Values gfortran gives for REAL arguments outside the domain (checked with a small Fortran program).
            tc.verifyTrue(isnan(smsim.f32_sqrt(-1.0)) && isnan(smsim.f32_log10(-1.0)) && smsim.f32_log10(0.0) == -Inf);
            tc.verifyTrue(smsim.f32_exp(1000.0) == Inf && smsim.f32_exp(-1000.0) == 0.0);
            tc.verifyTrue(isnan(smsim.f32_power(-8.0, 1.0 / 3.0)) && smsim.f32_power(0.0, -1.0) == Inf && smsim.f32_power(-8.0, 2.0) == 64.0);
            tc.verifyTrue(isnan(smsim.f32_sin(Inf)) && isnan(smsim.f32_acos(2.0)));
            tc.verifyEqual([smsim.ifix(NaN) smsim.ifix(1e10) smsim.ifix(-3.99)], [-2147483648 -2147483648 -3]);
            tc.verifyEqual(smsim.wrap32(2147483648), -2147483648);
            tc.verifyEqual(smsim.wrap32(-2147483649), 2147483647);
        end
        function f32_pi_is_four_atan_one(tc)
            tc.verifyEqual(smsim.f32_pi(), single(3.14159274101257324));
        end
        function real_range_and_pick_real(tc)
            tc.verifyEqual(smsim.real_range_vec([1e39 -1e39 1e-46 -1e-46 1.5 NaN]), [Inf -Inf 0 0 1.5 NaN]);
            tc.verifyTrue(1 / smsim.real_range_vec(-1e-46) < 0);   % the sign of zero is kept
            tc.verifyEqual(smsim.pick_real(single([1 Inf 1e-40]), [1.0000001 5 7]), [1.0000001 Inf double(single(1e-40))]);
            tc.verifyEqual(smsim.choose32(single([1 NaN]), [2 3], [false false]), [2 NaN]);
        end
    end
end
