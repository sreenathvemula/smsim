function n = ifix(x)
%IFIX  INT(x) of a REAL or double: truncation toward zero, returned as a double that holds an integer.
%   NaN, infinity and values outside the 32-bit range give -2147483648, which the x86 conversion instruction returns
%   for gfortran. Arrays accepted. Ports f32math.ifix.
x = double(x);
n = fix(x);
bad = isnan(x) | isinf(x) | x >= 2147483648 | x <= -2147483649;
n(bad) = -2147483648;
end
