function z = coshf(x)
%COSHF  cosh of a REAL as the C runtime coshf returns it (single; arrays accepted, one C call per element).
%   Ports f32math.coshf.
z = smsim.crt_call('coshf', x);
if ~smsim.crt_available(), z = single(cosh(double(single(x)))); end
end
