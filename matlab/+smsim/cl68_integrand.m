function y = cl68_integrand(z, xi, an)
%CL68_INTEGRAND  2*(1 - (1 - xi*exp(-z^2))^an) of eq. 6.8 of Cartwright and Longuet-Higgins (1956), in the Mueller form.
%   Ports cl68_integrand. REAL arithmetic with expf and logf of the C runtime: y = an*log(1 - xi*exp(-z^2)),
%   2*(1 - exp(y)). Returns a double that holds the single.
F = @single;
z = F(z); xi = F(xi); an = F(an);
t = an * smsim.logf(F(1.0) - xi * smsim.expf(-(z * z)));
y = double(F(2.0) * (F(1.0) - smsim.expf(t)));
end
