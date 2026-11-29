function z = f32_sqrt(x)
%F32_SQRT  sqrt of a REAL: the double result rounded once to single; NaN for x < 0. Ports f32math.sqrt.
x = double(single(x));
z = single(sqrt(max(x, 0)));
z(x < 0) = NaN;
end
