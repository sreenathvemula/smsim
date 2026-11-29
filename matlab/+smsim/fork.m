function y = fork(cx, signi)
%FORK  Scaled complex FFT of cx (power-of-2 length lx), returned as a single complex column. Ports FORK.
%   y(k) = sqrt(1/lx) * sum_j cx(j) exp(2 pi i signi (j-1)(k-1)/lx). With signi = -1 and a real series y the value
%   dt*sqrt(lx)*y(k) is the Fourier amplitude at (k-1)/(lx dt). The twiddle factors are the correctly rounded single
%   cosine and sine of the single argument (what the Fortran cexp returns), and the complex products are formed from
%   separate single products.
cx = single(cx(:));
lx = numel(cx);
if bitand(lx, lx - 1) ~= 0
    error('smsim:fork:size', 'fork needs a power-of-2 length');
end
pi_ = smsim.f32_pi();
sc = sqrt(single(1) / single(lx));
perm = smsim.td_bitrev(lx) + 1;
xr = real(cx(perm)) * sc;
xi = imag(cx(perm)) * sc;
l = 1;
while l < lx
    istep = 2 * l;
    temp = pi_ * single(signi) / single(l);
    m = single((0:l - 1).');
    arg = single(1) * temp * m;
    arg64 = double(arg);
    c = single(cos(arg64));
    sn = single(sin(arg64));
    nb = lx / istep;
    xr3 = reshape(xr, l, 2, nb); xi3 = reshape(xi, l, 2, nb);
    ar = xr3(:, 1, :); ai = xi3(:, 1, :); br = xr3(:, 2, :); bi = xi3(:, 2, :);
    tr = c .* br - sn .* bi;
    ti = c .* bi + sn .* br;
    xr3(:, 2, :) = ar - tr; xi3(:, 2, :) = ai - ti;
    xr3(:, 1, :) = ar + tr; xi3(:, 1, :) = ai + ti;
    xr = reshape(xr3, [], 1); xi = reshape(xi3, [], 1);
    l = istep;
end
y = complex(xr, xi);
end
