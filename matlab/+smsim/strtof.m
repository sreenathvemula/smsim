function v = strtof(text)
%STRTOF  Nearest single to the decimal string text (Fortran exponent letters d and q accepted).
%   The conversion is exact: a double that lands on the midpoint of two singles is compared with the decimal
%   digits, so it does not suffer the double rounding of single(str2double(text)). Ports fortran_io.strtof.
t = lower(strtrim(char(text)));
t = strrep(strrep(t, 'd', 'e'), 'q', 'e');
head = regexp(t, '^([+-]?)(\d*\.?\d*)', 'tokens', 'once', 'emptymatch');
if isempty(head)
    error('smsim:strtof:bad', 'bad real %s', text);
end
sg = head{1};
mant = head{2};
rest = t(numel(sg) + numel(mant) + 1:end);
if isempty(rest)
    ex = '0';
elseif ~isempty(regexp(rest, '^e[+-]?\d+$', 'once'))
    ex = rest(2:end);
elseif ~isempty(regexp(rest, '^[+-]\d+$', 'once'))
    ex = rest;
else
    error('smsim:strtof:bad', 'bad real %s', text);
end
if strcmp(mant, '') || strcmp(mant, '.')
    if strcmp(sg, '-'), v = single(-0); else, v = single(0); end
    return
end
exn = str2double(ex);
if abs(exn) > 400
    v = single(str2double([sg mant 'e' ex]));
    return
end
d = str2double([sg mant 'e' sprintf('%d', exn)]);
g = single(d);
v = g;
if ~isfinite(g), return, end
gd = double(g);
if gd == d, return, end
% d is not a single. It matters only if d is exactly the midpoint of two singles (then d may have come
% from a decimal slightly above or below it).
b = typecast(g, 'int32');
if (d > gd) == (gd > 0), b2 = b + 1; else, b2 = b - 1; end
n = typecast(b2, 'single');
m = (gd + double(n)) / 2;
if d ~= m, return, end
c = cmp_decimal(mant, exn, abs(m));
if c == 0, return, end
lo = min(abs(gd), abs(double(n)));
hi = max(abs(gd), abs(double(n)));
if c > 0, r = hi; else, r = lo; end
if strcmp(sg, '-'), r = -r; end
v = single(r);
end

function c = cmp_decimal(mant, exn, m)
% Compare the decimal mant*10^exn (mant digits with an optional point) with the double m > 0: -1, 0 or 1.
[dv, ev] = digits_of(mant, exn);
s = sprintf('%.320e', m);
k = find(s == 'e', 1);
[dm, em] = digits_of(s(1:k-1), str2double(s(k+1:end)));
if ev ~= em
    c = sign(ev - em);
    return
end
n = max(numel(dv), numel(dm));
dv(end+1:n) = '0';
dm(end+1:n) = '0';
c = 0;
for i = 1:n
    if dv(i) ~= dm(i), c = sign(double(dv(i)) - double(dm(i))); return, end
end
end

function [dig, e] = digits_of(mant, exn)
k = find(mant == '.', 1);
if isempty(k), ip = mant; fp = ''; else, ip = mant(1:k-1); fp = mant(k+1:end); end
full = [ip fp];
p = find(full ~= '0', 1);
if isempty(p), dig = '0'; e = 0; return, end
e = numel(ip) - p + exn;
dig = full(p:end);
q = find(dig ~= '0', 1, 'last');
dig = dig(1:q);
end
