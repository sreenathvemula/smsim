function [na, pf] = pf_dk80eq2pdf(anz, q, tol)
%PF_DK80EQ2PDF  Mean peak factor of DK80 eq. 2 and the final number of grid points. Ports PF_DK80eq2PDF.
%   [na, pf] = smsim.pf_dk80eq2pdf(anz, q, tol). Sums a*pdf(a)*da over a = i*da, i = 2..na-2, for amax = 6 and
%   na = 10, 20, 40, ... until the relative change (pf - pf_previous)/pf_previous (signed, as in Fortran) is below tol.
%   REAL arithmetic, the sum accumulated one term at a time. Fortran keeps a(10000) and pdf(10000), so it aborts when
%   na passes 10000 (a NaN or infinite integral never converges); here the loop stops with
%   smsim:pf_dk80eq2pdf:noConvergence when na passes 2^22.
F = @single;
na = 10;
pf1 = riemann(anz, q, na);
tol = F(tol);
while true
    na = 2 * na;
    pf = riemann(anz, q, na);
    if (pf - pf1) / pf1 < tol
        pf = double(pf);
        return
    end
    pf1 = pf;
    if na > 2^22
        error('smsim:pf_dk80eq2pdf:noConvergence', ...
            'pf_dk80eq2pdf: no convergence up to na = %d (Fortran aborts past 10000 points)', na);
    end
end
end

function s = riemann(anz, q, na)
F = @single;
da = F(6.0) / F(na);
a = F(2:na - 2) * da;
terms = F(smsim.dk80eq2pdf(a, q, anz));
terms = a .* terms;
s = F(0.0);
for i = 1:numel(terms), s = s + terms(i); end
s = s * da;
end
