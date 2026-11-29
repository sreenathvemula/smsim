function d = findsubfaultdistance(r, h, fault_strike, fi2, fault_dip, dl, dw, i, j)
%FINDSUBFAULTDISTANCE  Distance (km) from the centre of subfault (i, j) (1-based) to the site. Ports findSubfaultDistance
%   (reff.for). r (km) and fi2 (degrees) are the distance and azimuth of the site from the fault origin, h the depth
%   of the upper edge, dl, dw the subfault size. REAL arithmetic with sinf, cosf and powf (t**2.) of the C runtime.
%   Returns a double that holds a single.
F = @single;
r = F(r); h = F(h); fault_strike = F(fault_strike); fi2 = F(fi2); fault_dip = F(fault_dip);
dl = F(dl); dw = F(dw);
d2r = smsim.f32_pi() / F(180);
a90_faultdip_radians = d2r * (F(90) - fault_dip);
phi2_strike_radians = d2r * (fi2 - fault_strike);
two = F(2);
t1 = r * smsim.cosf(phi2_strike_radians) - (two * F(i) - F(1)) * dl / two;
t2 = r * smsim.sinf(phi2_strike_radians) - (two * F(j) - F(1)) * dw / two * smsim.sinf(a90_faultdip_radians);
t3 = -h - (two * F(j) - F(1)) * dw / two * smsim.cosf(a90_faultdip_radians);
d = double(smsim.sqrtf(smsim.powf(t1, two) + smsim.powf(t2, two) + smsim.powf(t3, two)));
end
