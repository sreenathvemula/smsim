function z = rlog10(x)
%RLOG10  log10 with NaN, not a complex value, for negative x (numpy float64 behaviour).
z = log10(x);
if ~isreal(z), bad = imag(z) ~= 0; z = real(z); z(bad) = NaN; end
end
