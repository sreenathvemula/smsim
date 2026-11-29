function [pf, zup] = rv_cl68_fast(an, xi, zup)
%RV_CL68_FAST  Rms-to-peak factor of eq. 6.8 of Cartwright and Longuet-Higgins in double precision (vectorised Gauss-Legendre
%   on 0..zup, 10 panels of 16 points: 2e-11 relative from 400 panels, 3e-14 from 40). Same quantity as smsim.cl68_numrcl_int;
%   zup is lowered in single steps of 0.1 while the single-precision integrand is exactly zero, as in Fortran (the value
%   printed as zupusd). Returns [factor, zup_used].
% zup_used as Fortran finds it: lowered in REAL steps of 0.1 while the REAL integrand (as smsim.cl68_integrand, C-runtime expf and
% logf) is exactly 0, then raised one step. The integrand of all candidate limits is evaluated at once.
F = @single;
step = F(0.1);
zs = zeros(1, 201, 'single'); zs(1) = F(zup);
for k = 2:201, zs(k) = zs(k - 1) - step; end
% The REAL integrand is zero where xi*exp(-z^2) is below half a unit of the last place of 1 (2^-25): a double estimate decides
% every candidate that is not within a factor of 2 of that threshold, and the C-runtime evaluation decides the others.
xd = double(xi) * exp(-(double(zs) .^ 2));
thr = 2 ^ -25;
if all(isfinite(xd))
    nz = xd > 2 * thr;
    amb = find(~(xd >= 0 & xd < thr / 2) & ~(xd > 2 * thr));   % neither clearly zero nor clearly not zero
else
    nz = false(size(zs)); amb = 1:numel(zs);   % overflow or NaN: the C-runtime evaluation of every candidate
end
if ~isempty(amb)
    za = zs(amb);
    nz(amb) = F(2.0) * (F(1.0) - smsim.expf(F(an) * smsim.logf(F(1.0) - F(xi) * smsim.expf(-(za .* za))))) ~= 0.0;   % cl68_integrand
end
first = find(nz, 1);
if isempty(first)
    error('smsim:cl68_numrcl_int:noEnd', 'cl68_numrcl_int: the integrand is 0 for every z; the Fortran loop never ends');
end
zup = double(zs(first) + step);
f = @(z) 2 * (1 - exp(an .* log(1 - xi .* exp(-z .^ 2))));
[x, w] = gl16();
np = 10;
e = linspace(0, zup, np + 1);
a = e(1:end-1); b = e(2:end);
z = (a + b) / 2 + (b - a) / 2 .* x(:);
wt = (b - a) / 2 .* w(:);
pf = sum(wt(:) .* f(z(:))) / sqrt(2);
end

function [x, w] = gl16()
persistent cx cw
if ~isempty(cx), x = cx; w = cw; return, end
n = 16; k = 1:n - 1;
J = diag(k ./ sqrt(4 * k .^ 2 - 1), 1); J = J + J';
[V, D] = eig(J); [x, i] = sort(diag(D)); w = 2 * V(1, i)' .^ 2;
cx = x; cw = w;
end
