function g = gsprd_f_params(p)
%GSPRD_F_PARAMS  Spreading setup (smsim.gsprd_f_setup) with the table, reference distance and magnitude of the parameter struct p.
%   Evaluate with exsim.gsprd(g, r). Ports the entry gsprd_f_setup of gsprd_f.
g = smsim.gsprd_f_setup(p.r_ref, p.nsprd_segs, p.rlow, p.a_s, p.b_s, p.m_s, p.amag);
end
