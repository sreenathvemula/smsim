function [pf, zup] = rv_cl68_batch(an, xi, zup)
%RV_CL68_BATCH  smsim.rv_cl68_fast for many (an, xi) pairs (column vectors) with one upper limit zup: the rms-to-peak factor of
%   eq. 6.8 of Cartwright and Longuet-Higgins by double-precision Gauss-Legendre quadrature (10 panels of 16 points on 0..zup
%   of each element) and zup_used, the limit that Fortran finds by lowering zup in REAL steps of 0.1 while the REAL integrand is
%   zero. [pf, zup_used] = smsim.rv_cl68_batch(an, xi, zup). Errors as rv_cl68_fast when the integrand is zero everywhere.
F = @single;
an = an(:); xi = xi(:);
n = numel(an);
step = F(0.1);
zs = zeros(201, 1, 'single'); zs(1) = F(zup);
for k = 2:201, zs(k) = zs(k - 1) - step; end
xd = double(xi.') .* exp(-(double(zs) .^ 2));        % 201 x n
thr = 2 ^ -25;
fin = all(isfinite(xd), 1);
nz = xd > 2 * thr;
amb = ~(xd >= 0 & xd < thr / 2) & ~(xd > 2 * thr);   % neither clearly zero nor clearly not zero
nz(:, ~fin) = false;
amb(:, ~fin) = true;
[ka, ia] = find(amb);
if ~isempty(ka)
    za = zs(ka); a = F(an(ia)); x = F(xi(ia));
    nz(sub2ind(size(nz), ka, ia)) = F(2.0) * (F(1.0) - smsim.expf(a .* smsim.logf(F(1.0) - x .* smsim.expf(-(za .* za))))) ~= 0.0;
end
[anyz, first] = max(nz, [], 1);
if ~all(anyz)
    error('smsim:cl68_numrcl_int:noEnd', 'cl68_numrcl_int: the integrand is 0 for every z; the Fortran loop never ends');
end
zup = double(zs(first(:)) + step);
[u, wu] = unit_nodes();
z = u * zup.';                                        % 160 x n
f = 2 * (1 - exp(an.' .* log(1 - xi.' .* exp(-z .^ 2))));
pf = (wu.' * f).' .* zup / sqrt(2);
end

function [u, w] = unit_nodes()
persistent cu cw
if ~isempty(cu), u = cu; w = cw; return, end
n = 16; k = 1:n - 1;
J = diag(k ./ sqrt(4 * k .^ 2 - 1), 1); J = J + J';
[V, D] = eig(J); [x, i] = sort(diag(D)); g = 2 * V(1, i)' .^ 2;
np = 10;
e = linspace(0, 1, np + 1);
a = e(1:end - 1); b = e(2:end);
u = reshape((a + b) / 2 + (b - a) / 2 .* x(:), [], 1);
w = reshape((b - a) / 2 .* g(:), [], 1);
cu = u; cw = w;
end
