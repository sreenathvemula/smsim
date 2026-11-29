function z = pw(x, y)
%PW  (fast, double precision) x.^y in double precision with NaN (not a complex number) for a negative base and a non-integer exponent, as C pow.
z = x .^ y;
if ~isreal(z)
    b = imag(z) ~= 0;
    z = real(z);
    z(b) = NaN;
end
end
