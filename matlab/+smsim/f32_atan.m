function z = f32_atan(x)
%F32_ATAN  atan of a REAL: the double result rounded once to single (arrays accepted).
%   Ports f32math.atan (the older rounding functions; the C runtime versions are atanf of this package).
x = double(single(x));
z = single(real_or_nan(atan(x)));
end

function z = real_or_nan(z)
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end
