function j = locate(xx, x)
%LOCATE  Index j (1-based) of the lower knot of the interval of xx (ascending or descending) that holds x.
%   Ports the Numerical Recipes routine locate (bisection, the same comparisons as Fortran, so NaN and unsorted
%   tables give what Fortran gives). For xx(1) < x < xx(end) in an ascending table the result is the number of knots
%   <= x. x == xx(1) gives 1 and x == xx(end) gives numel(xx) - 1. Values outside the table give 0 or numel(xx),
%   as in Fortran. x may be an array (j has its size).
xx = double(xx(:));
n = numel(xx);
xa = double(x);
ascnd = xx(end) >= xx(1);
jl = zeros(size(xa));
ju = repmat(n + 1, size(xa));
while true
    active = (ju - jl) > 1;
    if ~any(active(:)), break, end
    jm = floor((ju + jl) / 2);
    xk = xx(max(1, min(n, jm)));
    xk = reshape(xk, size(xa));
    ge = xa >= xk;
    up = active & (ge == ascnd);
    jl(up) = jm(up);
    down = active & ~up;
    ju(down) = jm(down);
end
j = jl;
j(xa == xx(end)) = n - 1;
j(xa == xx(1)) = 1;
end
