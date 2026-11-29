function s = e_(w, d, x)
%E_  Fortran Ew.d of a REAL (no scale factor): 0.ddd...E+ee with d digits after the point. Ports fortran_io.e_.
x = double(single(x));
if isnan(x) || isinf(x), s = smsim.es_d(w, d, x); return, end
if x == 0
    mant = ['0.' repmat('0', 1, d)];
    ex = 0;
else
    t = sprintf('%.*e', d - 1, abs(x));
    k = find(t == 'e', 1);
    mant = ['0.' strrep(t(1:k-1), '.', '')];
    ex = str2double(t(k+1:end)) + 1;
end
sg = '';
if x < 0, sg = '-'; end
if abs(ex) > 99, s = [sg mant sprintf('%+04d', ex)]; else, s = [sg mant 'E' sprintf('%+03d', ex)]; end
if numel(s) <= w, s = [repmat(' ', 1, w - numel(s)) s]; else, s = repmat('*', 1, w); end
end
