function z = f32_log10(x)
%F32_LOG10  log10 of a REAL: the double result rounded once to single (arrays accepted).
%   Ports f32math.log10 (the older rounding functions; the C runtime versions are log10f of this package).
x = double(single(x));
z = single(real_or_nan(log10(x)));
end

function z = real_or_nan(z)
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end
