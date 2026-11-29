function gs = const_am0_gsprd(p, am0, amag, rmod, rrup)
%CONST_AM0_GSPRD  Frequency-independent amplitude factor: const*am0*gsprd. Ports const_am0_gsprd.
%   p is a Params struct, am0 comes from spect_scale. i_gsprd_option 0 uses gsprd_sub, 6 and 7 use the Stafford
%   forms (7 uses rrup), 1 to 5 set gsprd = 1 because spect_amp applies gsprd_freq. REAL arithmetic in the order
%   of the Fortran statements. Returns the struct gs with fields const (prtitn*rtp*fs*1e-20/(4 pi rho beta^3 r_ref)),
%   freq_indep_factor (const*am0*gsprd), gsprd and slope (doubles that hold the singles).
F = @single;
c = smsim.constants();
pi_ = F(c.PI);
beta = F(p.beta);
const = F(p.prtitn) * F(p.rtp) * F(p.fs) * F(1.0e-20) / (F(4) * pi_ * F(p.rho) * (beta * beta * beta) * F(p.r_ref));
opt = p.i_gsprd_option;
if opt == 0
    [slope, gsprd] = smsim.gsprd_sub(rmod, p.r_ref, p.rlow, p.a_s, p.b_s, p.m_s, amag);
elseif opt == 6
    gsprd = smsim.gsprd_generalized_stafford(rmod, p.r_ref, p.g1_gsprd, p.rt_gsprd, p.g2_gsprd, p.xi_gsprd);
    slope = 0;   % Fortran leaves slope unchanged here
elseif opt == 7
    gsprd = smsim.gsprd_optimal_stafford(rmod, rrup, p.r_ref, p.g1_gsprd, p.rt_gsprd, p.g2_gsprd);
    slope = 0;
else
    gsprd = 1;
    slope = 0;
end
gs = struct('const', double(const), 'freq_indep_factor', double(const * F(am0) * F(gsprd)), ...
    'gsprd', double(gsprd), 'slope', double(slope));
end
