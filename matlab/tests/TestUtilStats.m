classdef TestUtilStats < matlab.unittest.TestCase
    %TESTUTILSTATS  mnmax, mnmaxidx, avg_std and sort2 on the synthetic series of the Fortran driver
    %   harness/test_td_misc.for (reference/data/td_misc.txt), as test_td_misc.py::test_mnmax_and_trend_removal (the
    %   mnmax part) and test_avg_std_and_sort2. mnmax and sort2 exact, avg_std rtol 1e-5 as in Python.
    methods (Static)
        function D = data()
            persistent X
            if isempty(X), X = TestRef.read_name_values([TestRef.ref() '/td_misc.txt']); end
            D = X;
        end
    end
    methods (Test)
        function mnmax_and_mnmaxidx(tc)
            D = TestUtilStats.data();
            y = single(TestRef.num(D, 'y'));
            v = TestRef.num(D, 'mnmax');
            [lo, hi] = smsim.mnmax(y);
            [lo2, hi2, imin, imax] = smsim.mnmaxidx(y);
            tc.verifyEqual([lo hi lo2 hi2], single(v(1:4)));
            tc.verifyEqual([imin imax], v(5:6));   % Fortran indices are 1-based and so are ours
        end
        function mnmax_nan_handling(tc)
            [lo, hi] = smsim.mnmax(single([NaN 1 2]));   % a NaN start value is returned for both
            tc.verifyTrue(isnan(lo) && isnan(hi));
            [lo, hi] = smsim.mnmax(single([3 NaN 1 5 2]));   % later NaN values are skipped
            tc.verifyEqual([lo hi], single([1 5]));
            [lo, hi, il, ih] = smsim.mnmaxidx(single([3 NaN 1 5 2]), 2, 5, 1);   % start at index 2, which is a NaN
            tc.verifyTrue(isnan(lo) && isnan(hi) && il == 2 && ih == 2);
            [lo, hi, il, ih] = smsim.mnmaxidx(single([3 7 1 5 2]), 1, 5, 2);
            tc.verifyEqual([lo hi il ih], single([1 3 3 1]));
        end
        function avg_std_and_sort2(tc)
            D = TestUtilStats.data();
            v = TestRef.num(D, 'avgstd');
            data = single(TestRef.num(D, 'avgstd_data'));
            [a, s] = smsim.avg_std(data, 1);
            TestRef.assertClose(tc, [a s], v(1:2), 1e-5, 0, 'avg_std 1');
            [a, s] = smsim.avg_std(data, 2);
            TestRef.assertClose(tc, [a s], v(3:4), 1e-5, 0, 'avg_std 2');
            [a, s] = smsim.avg_std(data(1), 1);
            TestRef.assertClose(tc, [a s], v(5:6), 1e-5, 0, 'avg_std one value');
            [arr, brr] = smsim.sort2(single(TestRef.num(D, 'sort2_in')), single(1:50));
            TestRef.assertClose(tc, arr, TestRef.num(D, 'sort2_arr'), 1e-5, 0, 'sort2 keys');
            tc.verifyEqual(double(brr(:))', TestRef.num(D, 'sort2_brr'));
        end
    end
end
