function y = yintrf(x, xin, yin)
%YINTRF  Straight-line interpolation of (xin, yin) at x; xin ascending or descending. Ports yintrf (n = numel(xin)).
%   Constant outside the range of xin. REAL arithmetic in the Fortran order. Returns a double that holds a single.
F = @single;
xin = F(xin(:)); yin = F(yin(:)); x = F(x);
n = numel(xin);
if ~(xin(n) < xin(1))      % Fortran: if (.not. (xin(n) < xin(1))); differs from >= for NaN
    if x <= xin(1), y = double(yin(1)); return, end
    if x >= xin(n), y = double(yin(n)); return, end
else
    if x >= xin(1), y = double(yin(1)); return, end
    if x <= xin(n), y = double(yin(n)); return, end
end
j = smsim.locate_d(xin, x);
y = double(yin(j) + (x - xin(j)) * (yin(j + 1) - yin(j)) / (xin(j + 1) - xin(j)));
end
