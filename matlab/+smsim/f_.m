function s = f_(w, d, x)
%F_  Fortran Fw.d of a REAL. A leading zero is dropped only when the field is otherwise too narrow.
%   NaN and Infinity are right-justified, a field that is too narrow gives asterisks. Ports fortran_io.f_ (gfortran 16).
x = double(single(x));
if isnan(x) || isinf(x)
    s = smsim.es_d(w, 0, x);
    return
end
s = sprintf('%.*f', d, x);
if numel(s) > w && strncmp(s, '0.', 2)
    s = s(2:end);
elseif numel(s) > w && strncmp(s, '-0.', 3)
    s = ['-' s(3:end)];
end
if numel(s) <= w, s = [repmat(' ', 1, w - numel(s)) s]; else, s = repmat('*', 1, w); end
end
