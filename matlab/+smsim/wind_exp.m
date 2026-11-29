function w = wind_exp(t, te, eps_w, eta_w)
%WIND_EXP  Exponential (Sargoni and Hart 1974) window at time t (s, scalar or array; 0 for t < 0). Ports wind_exp.
%   te is the window time scale (s). The coefficients are recomputed on every call (Fortran keeps them with new_mr),
%   which gives the same values. Single result.
[a, b, c] = smsim.wind_exp_coeffs(eps_w, eta_w);
t = single(t);
ratio = t ./ single(te);
w = a .* smsim.powf(ratio, b) .* smsim.expf(-c .* ratio);
w(t < 0) = single(0);
w = single(w);
end
