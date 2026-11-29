function s = es_d(w, d, x)
%ES_D  Fortran ESw.d of a DOUBLE PRECISION value (no rounding to single precision). Ports fortran_io.es_d.
%   NaN and Infinity are written as gfortran writes them in a field of width w.
x = double(x);
if isnan(x)
    if w >= 3, s = [repmat(' ', 1, w - 3) 'NaN']; else, s = repmat('*', 1, w); end
    return
elseif isinf(x)
    neg = x < 0;
    if w >= 8 + neg
        s = 'Infinity';
    elseif w >= 3 + neg
        s = 'Inf';
    else
        s = repmat('*', 1, w);
        return
    end
    if neg, s = ['-' s]; end
    s = [repmat(' ', 1, w - numel(s)) s];
    return
end
t = sprintf('%.*e', d, x);
k = find(t == 'e', 1);
nd = numel(t) - k - 1;   % exponent digits: sprintf writes at least two, three from 100 on
if nd <= 2, s = [t(1:k-1) 'E' t(k+1:end)]; else, s = [t(1:k-1) t(k+1:end)]; end   % Fortran drops the E of a three-digit exponent
if numel(s) <= w, s = [repmat(' ', 1, w - numel(s)) s]; else, s = repmat('*', 1, w); end
end
