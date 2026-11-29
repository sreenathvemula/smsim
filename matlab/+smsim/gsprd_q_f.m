function g = gsprd_q_f(s, r)
%GSPRD_Q_F  Spreading times exp(-pi rmod fq/(c_q q_fq)) at distance r (km), setup struct s of smsim.gsprd_q_f_setup.
%   Ports gsprd_q_f. Returns a double that holds a single.
g = double(smsim.misc_gsprd(s, single(r), true));
end
