function s = locut(s, nd, fcut, delt, nroll, icaus)
%LOCUT  Butterworth low-cut (high-pass) filter of order 2*nroll applied to s(1:nd). Ports locut.
%   s = smsim.locut(s, nd, fcut, delt, nroll, icaus) returns s (single column) filtered. fcut <= 0 returns s unchanged.
%   icaus 1 is causal. Otherwise the filter runs forward and backward and npad = int(3 nroll/(fcut delt)) zeros are
%   added after sample nd, so s needs nd + npad elements (error smsim:tdfilter:short if it is shorter). The sections
%   run in double with the series stored in single after each section, as the real*8 Fortran sections do.
s = single(s(:));
if fcut <= 0, return, end
fcut = single(fcut); delt = single(delt);
pi_ = 4.0 * atan(1.0);
w1 = 2.0 * pi_ * double(fcut);
dd = double(delt);
w1 = 2.0 * tan(w1 * dd / 2.0) / dd;
fact = zeros(1, nroll); b1 = fact; b2 = fact;
for k = 1:nroll
    sn = sin(pi_ * (2 * k - 1) / (4 * nroll));
    fact(k) = 1.0 / (1.0 + sn * w1 * dd + (w1 * dd / 2.0) ^ 2);
    b1(k) = ((w1 * dd) ^ 2 / 2.0 - 2.0) * fact(k);
    b2(k) = (1.0 - sn * w1 * dd + (w1 * dd / 2.0) ^ 2) * fact(k);
end
np2 = nd;
if icaus ~= 1
    npad = smsim.ifix(single(3) * single(nroll) / (fcut * delt));
    np2 = nd + npad;
    s = smsim.td_pad_check(s, nd, np2);
end
s = smsim.td_run_sections(s, np2, fact, b1, b2, 1, icaus);
end
