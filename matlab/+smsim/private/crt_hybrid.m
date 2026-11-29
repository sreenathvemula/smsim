function z32 = crt_hybrid(name, margin, x, y)
%CRT_HYBRID  C runtime single-precision function on arrays: a double result rounded once, and the C library only
%   for the elements within margin*spacing of a rounding midpoint and for results that are not normal numbers.
%   The C functions err by at most 0.5005 ulp (powf, expf, atanf) or 0.57 ulp (logf, log10f, cosf, sinf) from the
%   exact value, so away from a midpoint they return the correctly rounded value. Result: single, size of x.
%   Port of f32math._vec.
x = single(x);
two = nargin > 3;
if two
    y = single(y);
    if ~isequal(size(x), size(y))   % implicit expansion as in x .^ y: a scalar, or a column against a row, and so on
        nd = max(ndims(x), ndims(y));
        sx = [size(x), ones(1, nd - ndims(x))];
        sy = [size(y), ones(1, nd - ndims(y))];
        if any(sx ~= sy & sx ~= 1 & sy ~= 1)
            error('smsim:crt_hybrid:size', 'Arrays have incompatible sizes for this operation.');
        end
        sz = max(sx, sy);
        x = repmat(x, sz ./ max(sx, 1));   % repmat copies values, so -0, Inf and NaN stay as they are
        y = repmat(y, sz ./ max(sy, 1));
    end
end
shape = size(x);
xd = double(x(:));
switch name
    case 'powf', z = realonly(xd .^ double(y(:)));
    case 'expf', z = exp(xd);
    case 'logf', z = realonly(log(xd));
    case 'log10f', z = realonly(log10(xd));
    case 'cosf', z = cos(xd);
    case 'sinf', z = sin(xd);
    case 'atanf', z = atan(xd);
    otherwise, error('smsim:crt_hybrid:name', 'unknown function %s', name);
end
z32 = single(z);
if smsim.crt_available()
    a = abs(z);
    a32 = double(abs(z32));
    sp_hi = double(eps(single(a32)));
    [m, ~] = log2(a32);
    sp_lo = sp_hi .* (1 - 0.5 * (m == 0.5));
    dist = min(abs(a - (a32 + sp_hi / 2)), abs(a - (a32 - sp_lo / 2)));
    spacing = min(sp_hi, sp_lo);
    bad = ~(isfinite(z) & a >= double(realmin('single'))) | ~(dist >= margin * spacing);
    idx = find(bad);
    if ~isempty(idx)
        if two
            z32(idx) = smsim.crt_call(name, x(idx), y(idx));
        else
            z32(idx) = smsim.crt_call(name, x(idx));
        end
    end
end
z32 = reshape(z32, shape);
end

function z = realonly(z)
% NaN where the double result is complex (negative base, negative argument of a logarithm), as in C.
if ~isreal(z)
    bad = imag(z) ~= 0;
    z = real(z);
    z(bad) = NaN;
end
end
