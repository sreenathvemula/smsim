function out = four1(data, isign)
%FOUR1  Complex FFT of nn points held as interleaved single (re, im) pairs, no normalisation. Ports four1.
%   out = smsim.four1(data, isign) with isign +1 or -1 and nn = numel(data)/2 a power of two. The twiddle factors
%   come from the double recurrence of the Numerical Recipes routine, rounded to single, and each butterfly forms
%   its products in single in the order of the Fortran statements. Returns a single column.
data = single(data(:));
nn = numel(data) / 2;
if nn < 1 || nn ~= floor(nn) || bitand(nn, nn - 1) ~= 0
    error('smsim:four1:size', 'four1 needs a power-of-two number of complex points');
end
perm = smsim.td_bitrev(nn) + 1;
re = data(1:2:end); im = data(2:2:end);
re = re(perm); im = im(perm);
h = 1;
while h < nn
    [wr, wi] = twiddle(h, isign);
    nb = nn / (2 * h);
    re3 = reshape(re, h, 2, nb);
    im3 = reshape(im, h, 2, nb);
    lo_r = re3(:, 1, :); hi_r = re3(:, 2, :);
    lo_i = im3(:, 1, :); hi_i = im3(:, 2, :);
    tempr = wr .* hi_r - wi .* hi_i;
    tempi = wr .* hi_i + wi .* hi_r;
    re3(:, 2, :) = lo_r - tempr;
    im3(:, 2, :) = lo_i - tempi;
    re3(:, 1, :) = lo_r + tempr;
    im3(:, 1, :) = lo_i + tempi;
    re = reshape(re3, [], 1); im = reshape(im3, [], 1);
    h = h * 2;
end
out = zeros(2 * nn, 1, 'single');
out(1:2:end) = re;
out(2:2:end) = im;
end

function [wr32, wi32] = twiddle(h, isign)
% single (wr, wi) of the h butterflies of one stage, from the double recurrence of four1 (mmax = 2h in array units).
theta = 6.28318530717959 / (isign * 2 * h);
wpr = -2.0 * sin(0.5 * theta) ^ 2;
wpi = sin(theta);
wr = 1.0; wi = 0.0;
w = zeros(2, h);
for k = 1:h
    w(1, k) = wr; w(2, k) = wi;
    wtemp = wr;
    wr = wr * wpr - wi * wpi + wr;
    wi = wi * wpr + wtemp * wpi + wi;
end
wr32 = single(w(1, :)).';
wi32 = single(w(2, :)).';
end
