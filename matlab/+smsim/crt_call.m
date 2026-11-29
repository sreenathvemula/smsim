function z = crt_call(name, x, y)
%CRT_CALL  Single-precision C runtime function evaluated element by element, as the Fortran exe calls it.
%   z = crt_call('powf', x, y) or crt_call('expf', x). name is one of powf, expf, logf, log10f, cosf, sinf, tanf,
%   tanhf, coshf, atanf. The functions are those of the Windows C runtime (ucrtbase.dll) that gfortran links, reached
%   through System.MathF of .NET (dotnetenv('core')), which calls them. Returns single, same size as x.
%   One call costs about 20 microseconds, so use powf, expf ... of this package (they call it only where needed).
%   Returns NaN where the backend is unavailable (check smsim.crt_available first). Not a port of a Fortran routine.
if nargin < 3, y = []; end
x = single(x);
if ~isempty(y), y = single(y); if isscalar(x), x = repmat(x, size(y)); end, if isscalar(y), y = repmat(y, size(x)); end, end
z = nan(size(x), 'single');
if ~smsim.crt_available(), return, end
switch name
    case 'powf'
        for k = 1:numel(x), z(k) = System.MathF.Pow(x(k), y(k)); end
    case 'expf'
        for k = 1:numel(x), z(k) = System.MathF.Exp(x(k)); end
    case 'logf'
        for k = 1:numel(x), z(k) = System.MathF.Log(x(k)); end
    case 'log10f'
        for k = 1:numel(x), z(k) = System.MathF.Log10(x(k)); end
    case 'cosf'
        for k = 1:numel(x), z(k) = System.MathF.Cos(x(k)); end
    case 'sinf'
        for k = 1:numel(x), z(k) = System.MathF.Sin(x(k)); end
    case 'tanf'
        for k = 1:numel(x), z(k) = System.MathF.Tan(x(k)); end
    case 'tanhf'
        for k = 1:numel(x), z(k) = System.MathF.Tanh(x(k)); end
    case 'coshf'
        for k = 1:numel(x), z(k) = System.MathF.Cosh(x(k)); end
    case 'atanf'
        for k = 1:numel(x), z(k) = System.MathF.Atan(x(k)); end
    otherwise
        error('smsim:crt_call:name', 'unknown C runtime function %s', name);
end
end
