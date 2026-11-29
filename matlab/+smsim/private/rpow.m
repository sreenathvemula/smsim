function z = rpow(x, y)
%RPOW  x.^y with NaN, not a complex value, for a negative base and a non-integer exponent (numpy float64 behaviour).
z = x .^ y;
if ~isreal(z)
    bad = imag(z) ~= 0;
    z = real(z);
    z(bad) = NaN;
end
end
