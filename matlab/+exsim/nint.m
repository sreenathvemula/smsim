function n = nint(x)
%NINT  NINT of a REAL: the nearest integer, halves away from zero (exact on the single value), as a double.
%   NaN, Infinity and values outside the 32-bit range give -2147483648, as the x86 conversion does. Ports nint.
x = double(single(x));
n = where_(x >= 0, floor(x + 0.5), -floor(-x + 0.5));
bad = isnan(x) | isinf(x) | n >= 2147483648 | n <= -2147483649;
n(bad) = -2147483648;
end

function r = where_(c, a, b)
r = b;
r(c) = a(c);
end
