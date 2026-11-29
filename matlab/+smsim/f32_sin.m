function z = f32_sin(x)
%F32_SIN  sin of a REAL: the double result rounded once to single (arrays accepted).
%   Ports f32math.sin (the older rounding functions; the C runtime versions are sinf of this package).
x = double(single(x));
z = single(real_or_nan(sin(x)));
end

function z = real_or_nan(z)
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end
