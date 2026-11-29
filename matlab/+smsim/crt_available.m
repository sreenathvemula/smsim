function tf = crt_available()
%CRT_AVAILABLE  True if the C runtime single-precision functions can be called (Windows, .NET Core, no SMSIM_NO_CRT).
%   Without them powf, expf, logf, ... round a double result once to single and differ from the Fortran exe
%   by one ulp for about one argument in a thousand. Ports the CRT_AVAILABLE flag of f32math.py.
persistent ok
if isempty(ok)
    ok = false;
    if isempty(getenv('SMSIM_NO_CRT')) && ispc
        try
            dotnetenv('core');
            ok = System.MathF.Pow(single(2), single(3)) == single(8);
        catch
            ok = false;
        end
    end
end
tf = ok;
end
