function [na, pf] = rv_pf_fast(anz, q, tol)
%RV_PF_FAST  Mean peak factor of DK80 eq. 2 in double precision, vectorised: the sum of PF_DK80eq2PDF (a = i*da,
%   i = 2..na-2, amax = 6, na = 10, 20, 40, ... until (pf - pf_previous)/pf_previous < tol). Same algorithm as
%   smsim.pf_dk80eq2pdf without single-precision emulation. Stops with smsim:pf_dk80eq2pdf:noConvergence past na = 2^22.
na = 10; pf1 = rie(anz, q, na);
while true
    na = 2 * na; pf = rie(anz, q, na);
    if (pf - pf1) / pf1 < tol, return, end
    pf1 = pf;
    if na > 2^22, error('smsim:pf_dk80eq2pdf:noConvergence', 'no convergence'); end
end
end

function s = rie(anz, q, na)
da = 6 / na; a = (2:na - 2) * da;
sp = sqrt(pi / 2); qe = q ^ 1.2;
e1 = exp(-0.5 * a .^ 2); e2 = exp(-sp * qe * a);
A = 1 - e1; B = 1 - e2; C = A ./ e1; E = exp(-anz * B ./ C);
dEda = -anz * E .* (C .* (sp * qe * e2) - B .* (a ./ e1)) ./ C .^ 2;
s = sum(a .* (A .* dEda + E .* (a .* e1))) * da;
end
