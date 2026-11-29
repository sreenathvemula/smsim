function s = notch(s, nd, fr, delt, d, icaus)
%NOTCH  Notch filter at fr (Hz) with width parameter d, in single precision, applied to s(1:nd). Ports notch (W. B. Joyner).
%   s = smsim.notch(s, nd, fr, delt, d, icaus). fr < 0 returns s unchanged. icaus ~= 1 filters forward and backward
%   after npad = int(3 pi/d) zeros (see smsim.locut for the array length).
s = single(s(:));
pi_ = smsim.f32_pi();
if fr < 0, return, end
fr = single(fr); delt = single(delt); d = single(d);
r = single(1) + d;
w = pi_ * fr * delt * single(2);
cosw = smsim.cosf(w);
fact = (single(1) + single(2) * cosw / r + single(1) / (r * r)) / (single(2) * (single(1) + cosw));
a1 = single(-2) * cosw;
b1 = single(-2) * cosw / r;
b2 = single(1) / (r * r);
np2 = nd;
if icaus ~= 1
    npad = smsim.ifix(single(3) * pi_ / d);
    np2 = nd + npad;
    s = smsim.td_pad_check(s, nd, np2);
end
for pass = 1:(1 + (icaus ~= 1))
    x1 = single(0); x2 = single(0); y1 = single(0); y2 = single(0);
    for j = 1:np2
        if pass == 2, idx = np2 - j + 1; else, idx = j; end
        xp = s(idx);
        yp = fact * (xp + a1 * x1 + x2) - b1 * y1 - b2 * y2;
        s(idx) = yp;
        y2 = y1; y1 = yp; x2 = x1; x1 = xp;
    end
end
end
