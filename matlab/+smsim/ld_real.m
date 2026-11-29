function s = ld_real(x)
%LD_REAL  List-directed REAL item as gfortran writes it (nine significant digits), with its leading blank.
%   0.1 <= |x| < 1e9 and 0 use the F form, right-justified in 12 characters and followed by four blanks so that it
%   lines up with the E form. Other values use d.dddddddddE+ee right-justified in 16 characters. NaN and Infinity
%   are right-justified in 16 characters. Ports fortran_io.ld_real.
xf = double(single(x));
if isnan(xf), s = [' ' rjust('NaN', 16)]; return, end
if isinf(xf)
    if xf < 0, s = [' ' rjust('-Infinity', 16)]; else, s = [' ' rjust('Infinity', 16)]; end
    return
end
if xf == 0
    body = '0.00000000';
    if 1 / xf < 0, body = ['-' body]; end
    s = [' ' rjust(body, 12) '    '];
    return
end
t = sprintf('%.8e', abs(xf));
k = find(t == 'e', 1);
mant = t(1:k-1);
dg = double(t(k+2:end)) - 48;   % exponent digits: sprintf writes two, or three from 100 on
if numel(dg) == 2, e10 = dg(1) * 10 + dg(2); else, e10 = dg(1) * 100 + dg(2) * 10 + dg(3); end
if t(k+1) == '-', e10 = -e10; end
sg = '';
if xf < 0, sg = '-'; end
if e10 >= -1 && e10 < 9
    dec = 9 - (e10 + 1);
    body = [sg sprintf('%.*f', dec, abs(xf))];
    if dec == 0, body = [body '.']; end
    s = [' ' rjust(body, 12) '    '];
    return
end
if abs(e10) < 100, body = [sg mant 'E' sprintf('%+03d', e10)]; else, body = [sg mant sprintf('%+04d', e10)]; end
s = [' ' rjust(body, 16)];
end
