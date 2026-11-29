function z = f32_power(x, y)
%F32_POWER  x**y of two REALs: the double result rounded once to single; NaN for a negative base with a
%   non-integer exponent (the C runtime powf of this package is smsim.powf). Ports f32math.power.
x = double(single(x)); y = double(single(y));
z = x .^ y;
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
z = single(z);
end
