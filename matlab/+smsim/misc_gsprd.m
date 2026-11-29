function g = misc_gsprd(s, r, withq)
%MISC_GSPRD  Shared body of gsprd_f (withq false) and gsprd_q_f (withq true): single result at distance r (km, single).
%   s is the setup struct of smsim.gsprd_f_setup (and smsim.gsprd_q_f_setup for withq). Helper, not a Fortran routine.
n = s.n;
rlow = s.rlow; a_s = s.a_s; b_s = s.b_s; m_s = s.m_s; amag = s.amag;
geff = zeros(n, 1, 'single');
geff(1) = s.r_ref / rlow(1);
for i = 2:n
    slope = a_s(i - 1) + b_s(i - 1) * (amag - m_s(i - 1));
    geff(i) = geff(i - 1) * smsim.powf(rlow(i) / rlow(i - 1), slope);
end
if r <= rlow(1)
    j = 1;
elseif r >= rlow(n)
    j = n;
else
    j = smsim.locate(rlow, r);
end
slope = a_s(j) + b_s(j) * (amag - m_s(j));
g = geff(j) * smsim.powf(r / rlow(j), slope);
if withq
    akappaq = r / (s.c_q * s.q_fq);
    dimin = smsim.expf(-smsim.f32_pi() * akappaq * s.fq);
    g = g * dimin;
end
end
