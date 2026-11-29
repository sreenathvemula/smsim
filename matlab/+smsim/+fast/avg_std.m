function [avg, sd] = avg_std(x, itype)
%AVG_STD  Mean and sample standard deviation (itype 1) or geometric mean and factor (itype 2) down the columns of x, double.
%   The double counterpart of smsim.avg_std (no single-precision sums). itype 2 is 10^mean(log10 x) and 10^std(log10 x).
%   A single row gives sd 0 (the exact function does the same for n = 1).
if itype == 1, v = x; else, v = log10(x); end
n = size(v, 1);
avg = mean(v, 1);
if n > 1, sd = std(v, 0, 1); else, sd = zeros(size(avg)); end
if itype == 2
    avg = 10 .^ avg;
    sd = 10 .^ sd;
end
end
