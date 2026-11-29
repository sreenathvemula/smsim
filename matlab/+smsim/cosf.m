function z = cosf(x)
%COSF  cos of a REAL as the C runtime cosf returns it (single; arrays accepted).
%   Ports f32math.cosf and its array version vcosf. gfortran compiles the intrinsic to cosf of ucrtbase.dll.
z = crt_hybrid('cosf', 0.2, x);
end
