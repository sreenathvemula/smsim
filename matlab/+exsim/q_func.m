function q = q_func(f, qr1, fr1, s1q, qt1, ft1, stq, ft2, qr2, fr2, s2q)
%Q_FUNC  Quality factor Q at frequency f (scalar or array), single; 9999 where f = 0. Ports q_func.
%   Q = qr1 (f/fr1)**s1q for f <= ft1, qr2 (f/fr2)**s2q for f >= ft2, qt1 (f/ft1)**stq between.
F = @single;
f = F(f);
qr1 = F(qr1); fr1 = F(fr1); s1q = F(s1q); qt1 = F(qt1); ft1 = F(ft1); stq = F(stq);
ft2 = F(ft2); qr2 = F(qr2); fr2 = F(fr2); s2q = F(s2q);
low = qr1 * smsim.powf(f / fr1, s1q);
high = qr2 * smsim.powf(f / fr2, s2q);
q = qt1 * smsim.powf(f / ft1, stq);
m = f >= ft2;
q(m) = high(m);
m = f <= ft1;
q(m) = low(m);
q(f == 0) = F(9999);
end
