function s = hicut(s, nd, fcut, delt, n, icaus)
%HICUT  Butterworth high-cut (low-pass) filter of order 2*n applied to s(1:nd). Ports hicut.
%   s = smsim.hicut(s, nd, fcut, delt, n, icaus). See smsim.locut for the arguments and the pad; here
%   npad = int(3 n/(fcut delt)) with fcut*delt formed in single.
s = single(s(:));
if fcut <= 0, return, end
fcut = single(fcut); delt = single(delt);
pi_ = 4.0 * atan(1.0);
w1 = 2.0 * pi_ * double(fcut);
dd = double(delt);
w1 = 2.0 * tan(w1 * dd / 2.0) / dd;
fact = zeros(1, n); b1 = fact; b2 = fact;
for k = 1:n
    sn = sin(pi_ * (2 * k - 1) / (4 * n));
    fact(k) = 1.0 / ((2.0 / (w1 * dd)) ^ 2 + 4.0 * sn / (w1 * dd) + 1.0);
    b1(k) = 2.0 * (1.0 - (2.0 / (w1 * dd)) ^ 2) * fact(k);
    b2(k) = ((2.0 / (w1 * dd)) ^ 2 - 4.0 * sn / (w1 * dd) + 1.0) * fact(k);
end
np2 = nd;
if icaus ~= 1
    npad = smsim.ifix(3.0 * n / double(fcut * delt));
    np2 = nd + npad;
    s = smsim.td_pad_check(s, nd, np2);
end
s = smsim.td_run_sections(s, np2, fact, b1, b2, 2, icaus);
end
