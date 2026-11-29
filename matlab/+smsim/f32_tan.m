function z = f32_tan(x)
%F32_TAN  tan of a REAL: the double result rounded once to single (arrays accepted).
%   Ports f32math.tan (the older rounding functions; the C runtime versions are tanf of this package).
x = double(single(x));
z = single(real_or_nan(tan(x)));
end

function z = real_or_nan(z)
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end
