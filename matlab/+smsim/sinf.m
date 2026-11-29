function z = sinf(x)
%SINF  sin of a REAL as the C runtime sinf returns it (single; arrays accepted).
%   Ports f32math.sinf and its array version vsinf. gfortran compiles the intrinsic to sinf of ucrtbase.dll.
z = crt_hybrid('sinf', 0.2, x);
end
