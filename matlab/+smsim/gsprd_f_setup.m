function s = gsprd_f_setup(r_ref, nsprd_segs, rlow, a_s, b_s, m_s, amag)
%GSPRD_F_SETUP  Entry gsprd_f_setup of gsprd_f: stores the piecewise power-law spreading parameters (km, REAL).
%   Returns a struct for smsim.gsprd_f(s, r). The number of segments is not limited to the 10 of the Fortran arrays.
%   Ports gsprd_f (reff_included_subprograms.for, ff_subprograms.for).
F = @single;
n = double(nsprd_segs);
s = struct('r_ref', F(r_ref), 'n', n, 'rlow', F(rlow(1:n)), 'a_s', F(a_s(1:n)), 'b_s', F(b_s(1:n)), ...
    'm_s', F(m_s(1:n)), 'amag', F(amag), 'q_fq', [], 'c_q', [], 'fq', [], 'gsprdq_avg', []);
s.rlow = s.rlow(:); s.a_s = s.a_s(:); s.b_s = s.b_s(:); s.m_s = s.m_s(:);
end
