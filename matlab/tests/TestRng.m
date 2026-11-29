classdef TestRng < matlab.unittest.TestCase
    %TESTRNG  smsim.Rng (ran1, gasdev) and smsim.iseed_from_seed against the original functions
    %   (reference/harness/test_rng.for), as test_rng.py. ran1 is exact. gasdev calls the C runtime logf through
    %   smsim.logf, so it is exact too (0 ulp, measured). Without the C runtime (smsim.crt_available false) it
    %   differs by at most 2 ulp in about 0.1 percent of the values, and the test allows that.
    properties (TestParameter)
        k = {1, 2, 3}
    end
    properties (Constant)
        SEEDS = [123.0 987.0 42.9]   % seed 3 checks truncation of a fractional seed
    end
    methods (Static)
        function [iseed, ran, gas, mixed] = load_ref(k)
            txt = fileread(sprintf('%s/rng_%d.txt', TestRef.ref(), k));
            ln = regexp(txt, '\r?\n', 'split');
            sections = struct();
            cur = '';
            iseed = [];
            for i = 1:numel(ln)
                s = strtrim(ln{i});
                if isempty(s), continue, end
                if strncmp(s, '# iseed', 7)
                    iseed = str2double(s(8:end));
                elseif s(1) == '#'
                    cur = strtrim(s(2:end));
                    sections.(cur) = zeros(0, 1);
                else
                    sections.(cur)(end+1, 1) = str2double(s);
                end
            end
            ran = single(sections.ran1); gas = single(sections.gasdev); mixed = single(sections.mixed);
        end
        function check_gasdev(tc, got, want)
            u = TestRef.ulps(got, want);
            if smsim.crt_available()
                tc.verifyEqual(max(u), 0);
            else
                tc.verifyLessThanOrEqual(max(u), 2);
                tc.verifyLessThan(mean(u > 0), 0.005);
            end
        end
    end
    methods (Test)
        function iseed_from_seed(tc, k)
            [iseed] = TestRng.load_ref(k);
            tc.verifyEqual(smsim.iseed_from_seed(TestRng.SEEDS(k)), iseed);
        end
        function ran1_exact(tc, k)
            [iseed, ran] = TestRng.load_ref(k);
            tc.verifyEqual(numel(ran), 20000);
            got = smsim.Rng(iseed).ran1_array(numel(ran));
            tc.verifyEqual(got, ran);
        end
        function gasdev_within_2_ulp(tc, k)
            [iseed, ~, gas] = TestRng.load_ref(k);
            tc.verifyEqual(numel(gas), 20000);
            got = smsim.Rng(iseed).gasdev_array(numel(gas));
            TestRng.check_gasdev(tc, got, gas);
        end
        function gasdev_then_ran1_share_state(tc, k)
            % 1001 gasdev calls leave one Gaussian pending (gset); ran1 then continues the same stream.
            [iseed, ~, ~, mixed] = TestRng.load_ref(k);
            r = smsim.Rng(iseed);
            g = r.gasdev_array(1001);
            u = r.ran1_array(500);
            TestRng.check_gasdev(tc, g, mixed(1:1001));
            tc.verifyEqual(u, mixed(1002:end));   % ran1 stays exact
        end
    end
    methods (Test)
        function clock_seed_is_negative(tc)
            tc.verifyEqual(smsim.iseed_from_seed(-999.0, 5551234), -5551234);
            tc.verifyLessThan(smsim.iseed_from_seed(-999.0), 0);
        end
        function out_of_range_seed_gives_int_min(tc)
            tc.verifyEqual(smsim.iseed_from_seed(1e12), -2147483648);
            tc.verifyEqual(smsim.iseed_from_seed(NaN), -2147483648);
        end
    end
end
