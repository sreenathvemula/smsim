function [a, b, c] = wind_exp_coeffs(eps_w, eta_w)
%WIND_EXP_COEFFS  Shape coefficients (a, b, c) of w(t) = a (t/te)^b exp(-c t/te) (Boore, BSSA 1983, p. 1869).
%   eps_w is the fraction of the duration at which the window peaks, eta_w the fraction of the peak amplitude at the
%   end of the window. a makes the peak 1. Ports the new_mr block of wind_exp (single, C-runtime logf, expf, powf).
eps = single(eps_w); eta = single(eta_w);
b = -eps * smsim.logf(eta) / (single(1) + eps * (smsim.logf(eps) - single(1)));
c = b / eps;
a = smsim.powf(smsim.expf(single(1)) / eps, b);
end
