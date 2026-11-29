function z = misc_atan2f(y, x)
%MISC_ATAN2F  atan2(y, x) of two REALs as the C runtime atan2f returns it (single; same-size arrays or scalars).
%   gfortran compiles atan2 of REALs to atan2f of ucrtbase.dll. Called through System.MathF like smsim.crt_call, one
%   call per element. Without the C runtime (smsim.crt_available false) the double result is rounded once to single.
%   Helper of the reff and finite-fault routines. Not a port of a Fortran routine.
y = single(y); x = single(x);
if isscalar(y) && ~isscalar(x), y = repmat(y, size(x)); end
if isscalar(x) && ~isscalar(y), x = repmat(x, size(y)); end
z = single(atan2(double(y), double(x)));
if smsim.crt_available()
    for k = 1:numel(y), z(k) = System.MathF.Atan2(y(k), x(k)); end
end
end
