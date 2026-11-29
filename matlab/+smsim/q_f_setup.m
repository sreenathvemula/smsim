function s = q_f_setup(fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q)
%Q_F_SETUP  Entry q_f_setup of q_f: the SAVE variables of Q(f) = qr1 (f/fr1)^s1 below ft1, qr2 (f/fr2)^s2 above ft2.
%   Returns a struct for smsim.q_f(s, f) holding the parameters and the transition values qt1, qt2 and st
%   (REAL arithmetic with powf and log10f of the C runtime). Ports q_f (reff_included_subprograms.for, ff_subprograms.for).
F = @single;
s = struct('fr1', F(fr1), 'qr1', F(qr1), 's1', F(s1), 'ft1', F(ft1), 'ft2', F(ft2), 'fr2', F(fr2), ...
    'qr2', F(qr2), 's2', F(s2), 'c_q', F(c_q));
s.qt1 = s.qr1 * smsim.powf(s.ft1 / s.fr1, s.s1);
s.qt2 = s.qr2 * smsim.powf(s.ft2 / s.fr2, s.s2);
s.st = F(0);
if s.ft1 ~= s.ft2
    s.st = smsim.log10f(s.qt2 / s.qt1) / smsim.log10f(s.ft2 / s.ft1);
end
end
