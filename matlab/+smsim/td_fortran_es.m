function s = td_fortran_es(x, width, decimals, exp_digits)
%TD_FORTRAN_ES  Format x as Fortran ES<width>.<decimals>E<exp_digits>: d.ddd...E+ee, right-justified. Ports smcio.fortran_es.
%   s = smsim.td_fortran_es(x, width, decimals, exp_digits) with exp_digits 2 by default. With exp_digits 1 the
%   exponent has one digit ('E-7') and a larger exponent gives asterisks, as in Fortran. It prints the same characters
%   for 1PE<width>.<decimals>E1. NaN and Infinity are right-justified as gfortran writes them. x is used as given
%   (a double holding a single prints its decimal expansion; round to the value the Fortran REAL holds before the call).
if nargin < 4, exp_digits = 2; end
x = double(x);
if isnan(x)
    if width >= 3, s = [repmat(' ', 1, width - 3) 'NaN']; else, s = repmat('*', 1, width); end
    return
end
if isinf(x)
    neg = x < 0;
    if width >= 8 + neg
        t = 'Infinity'; if neg, t = '-Infinity'; end
    elseif width >= 3 + neg
        t = 'Inf'; if neg, t = '-Inf'; end
    else
        s = repmat('*', 1, width); return
    end
    s = [repmat(' ', 1, width - numel(t)) t];
    return
end
txt = sprintf('%.*E', decimals, x);
k = find(txt == 'E', 1);
mant = txt(1:k - 1);
sg = txt(k + 1);
digits = regexprep(txt(k + 2:end), '^0+', '');
if isempty(digits), digits = '0'; end
if exp_digits == 1
    if numel(digits) > 1
        s = repmat('*', 1, width); return
    end
    t = [mant 'E' sg digits];
else
    t = [mant 'E' sg repmat('0', 1, max(0, exp_digits - numel(digits))) digits];
end
if numel(t) <= width
    s = [repmat(' ', 1, width - numel(t)) t];
else
    s = repmat('*', 1, width);
end
end
