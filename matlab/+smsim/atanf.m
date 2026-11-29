function z = atanf(x)
%ATANF  atan of a REAL as the C runtime atanf returns it (single; arrays accepted).
%   Ports f32math.atanf and its array version vatanf. gfortran compiles the intrinsic to atanf of ucrtbase.dll.
z = crt_hybrid('atanf', 0.02, x);
end
