function y = rv_powi(x, n)
%RV_POWI  x**n for a REAL x and a variable INTEGER n >= 0, as libgcc __powisf2 does it (repeated squaring in REAL).
%   Used for w**imom in the integrand of the spectral moments. Returns a single.
x = single(x);
if mod(n, 2), y = x; else, y = single(1.0); end
n = floor(n / 2);
while n > 0
    x = x * x;
    if mod(n, 2), y = y * x; end
    n = floor(n / 2);
end
end
