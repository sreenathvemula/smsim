function [pf, zup] = cl68_numrcl_int(an, xi, zup)
%CL68_NUMRCL_INT  Rms-to-peak factor from numerical integration of eq. 6.8 of Cartwright and Longuet-Higgins. Ports it.
%   [pf, zup_used] = smsim.cl68_numrcl_int(an, xi, zup). an is the number of extrema, xi = m2/sqrt(m0 m4), zup the
%   upper limit of the integral (10 in the params files). zup is lowered in steps of 0.1 until the integrand is not
%   zero, then raised one step, so that the integrand is not zero (by underflow) over most of the range. Fortran changes
%   its argument, here the new value is returned. REAL arithmetic as in Fortran, qromb with EPS 1e-6.
%   The Fortran loop never ends when the integrand is 0 for every z (xi = 0): here it stops with
%   smsim:cl68_numrcl_int:noEnd after 100000 steps.
F = @single;
step = F(0.1);
zup = F(zup);
func = @(z) smsim.cl68_integrand(z, xi, an);
nloop = 0;
while func(zup) == 0.0
    zup = zup - step;
    nloop = nloop + 1;
    if nloop > 100000
        error('smsim:cl68_numrcl_int:noEnd', 'cl68_numrcl_int: the integrand is 0 for every z; the Fortran loop never ends');
    end
end
zup = zup + step;
result = F(smsim.qromb(func, F(0.0), zup));
pf = double(result / F(sqrt(F(2.0))));
zup = double(zup);
end
