function y = yintrf(x, xin, yin)
%YINTRF  Straight-line interpolation of (xin, yin) at x, single; constant outside xin. Ports yintrf (EXSIM version).
%   xin ascending or descending (n = numel(xin)). Fortran sets incrs = .true. and changes it only if xin(n) < xin(1), so a
%   NaN table counts as increasing. The EXSIM main program passes tables of 500 values of which n are used, so a read
%   of yin(n+1) or xin(n+1) gives zeros: this does the same, and uses 0 for a read of index 0, which Fortran leaves
%   undefined. (smsim.yintrf has tables of exactly n values.)
F = @single;
xin = F(xin(:)); yin = F(yin(:)); x = F(x);
n = numel(xin);
incrs = ~(xin(n) < xin(1));
if incrs
    if x <= xin(1), y = yin(1); return, end
    if x >= xin(n), y = yin(n); return, end
else
    if x >= xin(1), y = yin(1); return, end
    if x <= xin(n), y = yin(n); return, end
end
j = smsim.locate(xin, x);
y = F(at_(yin, j, n) + (x - at_(xin, j, n)) * (at_(yin, j + 1, n) - at_(yin, j, n)) / (at_(xin, j + 1, n) - at_(xin, j, n)));
end

function v = at_(a, i, n)
if i >= 1 && i <= n, v = a(i); else, v = single(0); end
end
