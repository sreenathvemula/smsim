function r = anint10(amag)
%ANINT10  anint(amag*10)/10. in REAL: round to one decimal, halves away from zero, single.
x = single(single(amag) * single(10));
r = single(floor(abs(double(x)) + 0.5)) * single(sign(x));
r = single(r / single(10));
end
