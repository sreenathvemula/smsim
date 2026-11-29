function z = f32_cos(x)
%F32_COS  cos of a REAL: the double result rounded once to single (arrays accepted).
%   Ports f32math.cos (the older rounding functions; the C runtime versions are cosf of this package).
x = double(single(x));
z = single(real_or_nan(cos(x)));
end

function z = real_or_nan(z)
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end
