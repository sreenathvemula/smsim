function z = f32_exp(x)
%F32_EXP  exp of a REAL: the double result rounded once to single (arrays accepted).
%   Ports f32math.exp (the older rounding functions; the C runtime versions are expf of this package).
x = double(single(x));
z = single(real_or_nan(exp(x)));
end

function z = real_or_nan(z)
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end
