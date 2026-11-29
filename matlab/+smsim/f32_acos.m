function z = f32_acos(x)
%F32_ACOS  acos of a REAL: the double result rounded once to single; NaN outside [-1, 1]. Ports f32math.acos.
x = double(single(x));
z = single(acos(x));
z(abs(x) > 1) = NaN;
z = real(z);
end
