function s = band(s, nd, f1, f2, delt, nroll, icaus)
%BAND  Butterworth band-pass filter of order 2*nroll between f1 and f2 (Hz) applied to s(1:nd). Ports band (W. B. Joyner).
%   s = smsim.band(s, nd, f1, f2, delt, nroll, icaus). Returns s unchanged if f1 = 0 or f1 >= f2. See smsim.locut for
%   the pad: here npad = max(int(3 nroll/(f1 delt)), int(6 nroll/((f2 - f1) delt))) with the Fortran comparison of the
%   REAL value, and the truncation to an integer after it.
s = single(s(:));
if f1 == 0 || f1 >= f2, return, end
f1 = single(f1); f2 = single(f2); delt32 = single(delt);
dd = double(delt32);
pi_ = 4.0 * atan(1.0);
w1 = 2.0 * pi_ * double(f1);
w1 = 2.0 * tan(w1 * dd / 2.0) / dd;
w2 = 2.0 * pi_ * double(f2);
w2 = 2.0 * tan(w2 * dd / 2.0) / dd;
fact = zeros(1, 2 * nroll); b1 = fact; b2 = fact;
for k = 1:nroll
    pre = -sin(pi_ * (2 * k - 1) / (4 * nroll));
    pim = cos(pi_ * (2 * k - 1) / (4 * nroll));
    argre = (pre ^ 2 - pim ^ 2) * (w2 - w1) ^ 2 / 4.0 - w1 * w2;
    argim = 2.0 * pre * pim * (w2 - w1) ^ 2 / 4.0;
    rho = (argre ^ 2 + argim ^ 2) ^ (1.0 / 4.0);
    theta = pi_ + atan2(argim, argre) / 2.0;
    for i = 1:2
        sjre = pre * (w2 - w1) / 2.0 + (-1) ^ i * rho * (-sin(theta - pi_ / 2.0));
        sjim = pim * (w2 - w1) / 2.0 + (-1) ^ i * rho * cos(theta - pi_ / 2.0);
        bj = -2.0 * sjre;
        cj = sjre ^ 2 + sjim ^ 2;
        con = 1.0 / (2.0 / dd + bj + cj * dd / 2.0);
        idx = 2 * k + i - 2;
        fact(idx) = (w2 - w1) * con;
        b1(idx) = (cj * dd - 4.0 / dd) * con;
        b2(idx) = (2.0 / dd - bj + cj * dd / 2.0) * con;
    end
end
np2 = nd;
if icaus ~= 1
    npad_r = single(3) * single(nroll) / (f1 * delt32);
    alt = single(6) * single(nroll) / ((f2 - f1) * delt32);
    if npad_r < alt, npad_r = alt; end
    npad = smsim.ifix(npad_r);
    np2 = nd + npad;
    s = smsim.td_pad_check(s, nd, np2);
end
s = smsim.td_run_sections(s, np2, fact, b1, b2, 3, icaus);
end
