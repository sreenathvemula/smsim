function z = logf(x)
%LOGF  natural logarithm of a REAL as the C runtime logf returns it (single; arrays accepted).
%   Ports f32math.logf and its array version vlogf. gfortran compiles the intrinsic to logf of ucrtbase.dll.
z = crt_hybrid('logf', 0.2, x);
end
