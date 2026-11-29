function s = gsprd_q_avg_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq, gsprdq_avg)
%GSPRD_Q_AVG_F_SETUP  Entry gsprd_q_avg_f_setup of gsprd_q_avg_f: gsprd_q_f(r) minus gsprdq_avg, the function whose
%   root zbrent finds. Returns a struct for smsim.gsprd_q_avg_f(s, r). Ports gsprd_q_avg_f
%   (reff_included_subprograms.for, ff_subprograms.for).
s = smsim.gsprd_q_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq);
s.gsprdq_avg = single(gsprdq_avg);
end
