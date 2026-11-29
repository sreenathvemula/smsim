function z = tanf(x)
%TANF  tan of a REAL as the C runtime tanf returns it (single; arrays accepted, one C call per element).
%   Ports f32math.tanf.
z = smsim.crt_call('tanf', x);
if ~smsim.crt_available(), z = single(tan(double(single(x)))); end
end
