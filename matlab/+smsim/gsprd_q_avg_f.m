function g = gsprd_q_avg_f(s, r)
%GSPRD_Q_AVG_F  gsprd_q_f(r) - gsprdq_avg for the setup struct s of smsim.gsprd_q_avg_f_setup. Ports gsprd_q_avg_f.
%   Returns a double that holds a single.
g = double(smsim.misc_gsprd(s, single(r), true) - s.gsprdq_avg);
end
