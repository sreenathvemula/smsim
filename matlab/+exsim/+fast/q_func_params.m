function q = q_func_params(f, p)
%Q_FUNC_PARAMS  (fast, double precision) q_func with the Q parameters of the parameter struct p (as sourceSpectra passes them from COMMON).
q = exsim.fast.q_func(f, p.qr1, p.fr1, p.s1q, p.qt1, p.ft1, p.stq, p.ft2, p.qr2, p.fr2, p.s2q);
end
