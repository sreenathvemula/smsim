function s = gsprd_q_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag, q_fq, c_q, fq)
%GSPRD_Q_F_SETUP  Entry gsprd_q_f_setup of gsprd_q_f: spreading times the anelastic factor exp(-pi rmod fq/(c_q q_fq)).
%   Returns a struct for smsim.gsprd_q_f(s, r). Ports gsprd_q_f (reff_included_subprograms.for, ff_subprograms.for).
s = smsim.gsprd_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag);
s.q_fq = single(q_fq); s.c_q = single(c_q); s.fq = single(fq);
end
