function d = find_subfault_distance(R, h, fault_strike, fi2, fault_dip, dl, dw, i, j)
%FIND_SUBFAULT_DISTANCE  Distance (km) from the centre of subfault (i, j) (1-based) to the site, single. Ports findSubfaultDistance.
%   i and j may be arrays of the same size (or one a scalar). The squares are powf(t, 2.0), as in the Fortran (t**2.).
F = @single;
R = F(R); h = F(h); fault_strike = F(fault_strike); fi2 = F(fi2); fault_dip = F(fault_dip); dl = F(dl); dw = F(dw);
d2r = smsim.f32_pi() / F(180);
a90 = d2r * (F(90) - fault_dip);
phi2 = d2r * (fi2 - fault_strike);
two = F(2); one = F(1);
t1 = R * smsim.cosf(phi2) - (two * F(i) - one) * dl / two;
t2 = R * smsim.sinf(phi2) - (two * F(j) - one) * dw / two * smsim.sinf(a90);
t3 = -h - (two * F(j) - one) * dw / two * smsim.cosf(a90);
d = smsim.sqrtf(smsim.powf(t1, two) + smsim.powf(t2, two) + smsim.powf(t3, two));
end
