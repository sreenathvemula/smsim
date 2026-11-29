function d = delta_gma_nov2011(f, r)
%DELTA_GMA_NOV2011  Correction term of Atkinson's November 2011 spreading (option 1). Ports delta_gma_nov2011.
%   f scalar or array (Hz), r in km; d has the size of f.
f = double(f);
b = zeros(size(f));
mid = f > 1 & f < 3.162;
b(f <= 1) = -0.6;
b(f >= 3.162) = -0.1;
b(mid) = -0.6 + log10(f(mid));
b(isnan(f)) = NaN;
x = 0.7 * exp(b * (r - 1));
m = min(0.7, x);
m(isnan(x)) = NaN;
d = 0.7 - m;
end
