function y = high_cut(f, akappa, fmax, pi_)
%HIGH_CUT  High-frequency diminution at f (Hz, single array), single.
%   smsim.expf(-pi kappa f) if fmax = 0, 1/sqrt(1 + (f/fmax)**8) if kappa = 0, the product otherwise. A zero fmax with kappa = 0, as the
%   Fortran divides by it, gives 0 or NaN (at f = 0). Shared by sourceSpectra and computeStochasticWave.
F = @single;
one = F(1);
f = F(f); akappa = F(akappa); fmax = F(fmax); pi_ = F(pi_);
if akappa == 0
    y = one ./ smsim.sqrtf(one + smsim.powf(f ./ fmax, F(8)));
elseif fmax == 0
    y = smsim.expf(-pi_ * akappa * f);
else
    y = one ./ smsim.sqrtf(one + smsim.powf(f ./ fmax, F(8))) .* smsim.expf(-pi_ * akappa * f);
end
y = F(y);
end
