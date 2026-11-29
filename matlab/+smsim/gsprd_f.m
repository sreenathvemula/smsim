function g = gsprd_f(s, r)
%GSPRD_F  Geometrical spreading at distance r (km) for the setup struct s of smsim.gsprd_f_setup. Ports gsprd_f.
%   Piecewise power law: slope a_s + b_s (amag - m_s) in each segment, continuous at the knots rlow, equal to
%   r_ref/rlow(1) at rlow(1). REAL arithmetic with powf of the C runtime. Returns a double that holds a single.
g = double(smsim.misc_gsprd(s, single(r), false));
end
