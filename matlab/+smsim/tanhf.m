function z = tanhf(x)
%TANHF  tanh of a REAL as the C runtime tanhf returns it (single; arrays accepted, one C call per element).
%   Ports f32math.tanhf.
z = smsim.crt_call('tanhf', x);
if ~smsim.crt_available(), z = single(tanh(double(single(x)))); end
end
