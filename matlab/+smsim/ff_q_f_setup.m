function s = ff_q_f_setup(fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q)
%FF_Q_F_SETUP  Entry q_f_setup of q_f in ff_subprograms.for. Same code as smsim.q_f_setup (only blanks, tabs and the
%   end-of-file character of the source differ), so this calls it. Evaluate with smsim.q_f.
s = smsim.q_f_setup(fr1, qr1, s1, ft1, ft2, fr2, qr2, s2, c_q);
end
