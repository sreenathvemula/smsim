function z = expf(x)
%EXPF  exp of a REAL as the C runtime expf returns it (single; arrays accepted).
%   Ports f32math.expf and its array version vexpf. gfortran compiles the intrinsic to expf of ucrtbase.dll.
z = crt_hybrid('expf', 0.02, x);
end
