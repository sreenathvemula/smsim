function q = q_f(s, f)
%Q_F  Q(f) of the setup struct s of smsim.q_f_setup: 9999 for f = 0. Ports q_f (REAL arithmetic). Returns a double
%   that holds a single.
f = single(f);
if f == 0
    q = 9999;
elseif f <= s.ft1
    q = double(s.qr1 * smsim.powf(f / s.fr1, s.s1));
elseif f >= s.ft2
    q = double(s.qr2 * smsim.powf(f / s.fr2, s.s2));
else
    q = double(s.qt1 * smsim.powf(f / s.ft1, s.st));
end
end
