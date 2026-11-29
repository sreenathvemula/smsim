function ss = qromb(func, a, b)
%QROMB  Romberg integral of func from a to b in REAL arithmetic (EPS = 1e-6, JMAX = 20, K = 5). Ports qromb.
%   ss = smsim.qromb(func, a, b). func(x) takes a single scalar and returns a REAL. Too many steps prints the Fortran
%   message and stops. Returns a double that holds the single.
F = @single;
EPS = F(1.0e-6); JMAX = 20; K = 5; KM = K - 1;
h = zeros(1, JMAX + 1, 'single');
s = zeros(1, JMAX + 1, 'single');
h(1) = F(1.0);
for j = 1:JMAX
    s(j) = F(smsim.trapzd(func, a, b, s(j), j));
    if j >= K
        [ssv, dss] = smsim.polint(h(j - KM:j - KM + K - 1), s(j - KM:j - KM + K - 1), 0.0);
        ssv = F(ssv); dss = F(dss);
        if abs(dss) <= EPS * abs(ssv)
            ss = double(ssv);
            return
        end
    end
    s(j + 1) = s(j);
    h(j + 1) = F(0.25) * h(j);
end
smsim.error(' Too many steps in qromb');
end
