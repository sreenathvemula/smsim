function gsprd = gsprd_func(rmod, r_ref, rlow, a_s, b_s, m_s, amag)
%GSPRD_FUNC  Piecewise power-law geometrical spreading (gsprd only). Ports gsprd_func; see smsim.gsprd_sub.
[~, gsprd] = smsim.gsprd_sub(rmod, r_ref, rlow, a_s, b_s, m_s, amag);
end
