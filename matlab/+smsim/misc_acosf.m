function z = misc_acosf(x)
%MISC_ACOSF  acos of a REAL as the C runtime acosf returns it (single, NaN outside [-1, 1]).
%   gfortran compiles acos of a REAL to acosf of ucrtbase.dll. Called through System.MathF like smsim.crt_call, one
%   call per element. Without the C runtime the double result is rounded once to single.
%   Helper of the reff routines. Not a port of a Fortran routine.
x = single(x);
z = single(real(acos(double(x))));
z(abs(x) > 1) = NaN;
if smsim.crt_available()
    for k = 1:numel(x), z(k) = System.MathF.Acos(x(k)); end
end
end
