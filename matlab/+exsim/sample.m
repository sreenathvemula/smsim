function fa = sample(x, npts, df, nfreq, freq) %#ok<INUSL>
%SAMPLE  Sample the amplitude spectrum x at freq(1:nfreq) (Hz): root of the mean square of five values around each frequency. Ports sample.
%   x(k) is the amplitude at (k-1)*df. For each frequency itarg = int(freq/df) + 1 is the 1-based bin. A frequency
%   with itarg < 4 gives -9.999. Otherwise fa = sqrt(sum over bins itarg-2 ... itarg+2 of 0.2 x^2), or -9.999 if
%   that sum is 0. npts is not used (it only dimensions the Fortran array): a bin beyond numel(x) is an error (Fortran
%   reads whatever follows the array). Returns a single column of length nfreq.
F = @single;
x = F(x(:));
freq = F(freq(:));
freq = freq(1:nfreq);
fa = zeros(nfreq, 1, 'single');
itarg = smsim.ifix(freq / F(df)) + 1;
ok = itarg >= 4;
fa(~ok) = F(-9.999);
t = itarg(ok);
s = zeros(size(t), 'single');
for ii = -2:2
    xv = x(t + ii);
    s = F(0.2) * xv .* xv + s;
end
v = smsim.sqrtf(s);
v(s == 0) = F(-9.999);
fa(ok) = v;
end
