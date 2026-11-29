function [avg, sd] = avg_std(data, itype, n)
%AVG_STD  Mean and spread of data, summed in single precision. Ports avg_std (after Numerical Recipes avevar).
%   itype 1: arithmetic mean and standard deviation. itype 2: geometric mean 10**mean(log10 x) and the factor
%   10**std(log10 x), by which the mean is multiplied and divided for plus and minus one standard deviation.
%   The variance uses the corrected two-pass formula (Press et al. 14.1.8). Returns doubles that hold the singles.
d = single(data(:));
if nargin < 3 || isempty(n), n = numel(d); end
if n <= 0   % the sums are empty and the divisions are by 0 or a negative count
    avg0 = single(0) / single(n);
    if n ~= 1, var0 = (single(0) - single(0) / single(n)) / single(n - 1); else, var0 = single(0); end
    if itype == 1
        avg = double(avg0); sd = double(sqrt(var0));
    else
        avg = double(smsim.powf(single(10), avg0)); sd = double(smsim.powf(single(10), sqrt(var0)));
    end
    return
end
if itype == 1, x = d; else, x = smsim.log10f(d); end
cs = cumsum(x);
av = cs(end) / single(n);
s = x - av;
cs = cumsum(s);
ep = cs(end);
cs = cumsum(s .* s);
vr = cs(end);
if n == 1
    vr = single(0);
else
    vr = (vr - ep * ep / single(n)) / single(n - 1);
end
if itype == 1
    avg = double(av);
    sd = double(sqrt(vr));
else
    avg = double(smsim.powf(single(10), av));
    sd = double(smsim.powf(single(10), sqrt(vr)));
end
end
