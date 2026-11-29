function s = i_(w, x, minw)
%I_  Fortran Iw or Iw.m of an integer. Ports fortran_io.i_.
s = sprintf('%d', round(double(x)));
if nargin > 2 && ~isempty(minw)
    neg = s(1) == '-';
    digits = s;
    if neg, digits = s(2:end); end
    if numel(digits) < minw, digits = [repmat('0', 1, minw - numel(digits)) digits]; end
    s = digits;
    if neg, s = ['-' s]; end
end
if numel(s) <= w, s = [repmat(' ', 1, w - numel(s)) s]; else, s = repmat('*', 1, w); end
end
