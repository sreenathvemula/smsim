function t = upstr(text)
%UPSTR  Convert a-z to A-Z (characters outside a-z are unchanged). Ports upstr (smsim_util_subs.for).
t = char(text);
m = t >= 'a' & t <= 'z';
t(m) = char(double(t(m)) - 32);
end
