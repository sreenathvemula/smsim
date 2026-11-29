function z = log10f(x)
%LOG10F  log10 of a REAL as the C runtime log10f returns it (single; arrays accepted).
%   Ports f32math.log10f and its array version vlog10f. gfortran compiles the intrinsic to log10f of ucrtbase.dll.
z = crt_hybrid('log10f', 0.2, x);
end
