function d = realft(data, isign)
%REALFT  FFT of a real series of n single values (n a power of two, n >= 4). Ports realft (Numerical Recipes).
%   d = smsim.realft(data, isign). isign +1: forward transform into the packed spectrum, bin k (k = 1 ... n/2 - 1,
%   frequency k/(n dt)) at d(2k+1), d(2k+2) (real, imaginary), the real DC value in d(1) and the real Nyquist value in
%   d(2); this is the conjugate of the usual FFT. isign -1: the unnormalised inverse, realft(realft(x, 1), -1) = (n/2) x.
%   Returns a single column. The twiddle recurrence is in double and the butterflies in single, as in Fortran.
d = single(data(:));
n = numel(d);
c1 = single(0.5);
if isign == 1
    c2 = single(-0.5);
    d = smsim.four1(d, +1);
else
    c2 = single(0.5);
end
if n >= 8
    theta = 3.141592653589793 / (n / 2);
    if isign ~= 1, theta = -theta; end
    wpr = -2.0 * sin(0.5 * theta) ^ 2;
    wpi = sin(theta);
    wr = 1.0 + wpr; wi = wpi;
    m = n / 4 - 1;
    w = zeros(2, m);
    for k = 1:m
        w(1, k) = wr; w(2, k) = wi;
        wtemp = wr;
        wr = wr * wpr - wi * wpi + wr;
        wi = wi * wpr + wtemp * wpi + wi;
    end
    wrs = single(w(1, :)).'; wis = single(w(2, :)).';
    i = (2:n / 4).';
    i1 = 2 * i - 1; i2 = i1 + 1; i3 = n + 3 - i2; i4 = i3 + 1;
    a1 = d(i1); a2 = d(i2); a3 = d(i3); a4 = d(i4);
    h1r = c1 * (a1 + a3);
    h1i = c1 * (a2 - a4);
    h2r = -c2 * (a2 + a4);
    h2i = c2 * (a1 - a3);
    d(i1) = h1r + wrs .* h2r - wis .* h2i;
    d(i2) = h1i + wrs .* h2i + wis .* h2r;
    d(i3) = h1r - wrs .* h2r + wis .* h2i;
    d(i4) = -h1i + wrs .* h2i + wis .* h2r;
end
if isign == 1
    h1r = d(1);
    d(1) = h1r + d(2);
    d(2) = h1r - d(2);
else
    h1r = d(1);
    d(1) = c1 * (h1r + d(2));
    d(2) = c1 * (h1r - d(2));
    d = smsim.four1(d, -1);
end
end
