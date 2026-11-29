function out = real_range_vec(x)
%REAL_RANGE_VEC  Double values limited to the REAL range: infinite above 3.4e38, 0 below 1e-45, otherwise unchanged.
%   NaN and the sign of zero are kept. Used where Fortran stores a result in a REAL, so that overflow and underflow
%   behave as in Fortran while the digits of normal numbers are kept. Ports f32math.real_range_vec (and real_range).
fmax32 = double(realmax('single'));
x = double(x);
out = x;
big = abs(x) > fmax32;
out(big) = sign(x(big)) .* Inf;
small = abs(out) < 1.0e-45;
out(small) = 0 .* sign(x(small));
% sign of zero: copysign(0, x)
neg = small & (x < 0 | (x == 0 & 1 ./ x < 0));
out(neg) = -0;
end
