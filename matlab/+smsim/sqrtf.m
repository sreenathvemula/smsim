function z = sqrtf(x)
%SQRTF  sqrt of a REAL (the correctly rounded result, as in the C runtime and the SSE instruction); NaN for x < 0.
%   Ports f32math.sqrtf.
x = single(x);
z = sqrt(max(x, single(0)));
z(x < 0) = NaN;
z(isnan(x)) = NaN;
end
