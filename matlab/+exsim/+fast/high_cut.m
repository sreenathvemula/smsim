function y = high_cut(f, akappa, fmax, pi_)
%HIGH_CUT  (fast, double precision) High-frequency diminution at f (Hz, single array), single.
%    exp(-pi kappa f) if fmax = 0, 1/sqrt(1 + (f/fmax)**8) if kappa = 0, the product otherwise. A zero fmax with kappa = 0, as the
%    Fortran divides by it, gives 0 or NaN (at f = 0). Shared by sourceSpectra and computeStochasticWave.
F = @double;
one = F(1);
f = F(f); akappa = F(akappa); fmax = F(fmax); pi_ = F(pi_);
if akappa == 0
    y = one ./ exsim.fast.sq(one + exsim.fast.pw(f ./ fmax, F(8)));
elseif fmax == 0
    y = exp(-pi_ * akappa * f);
else
    y = one ./ exsim.fast.sq(one + exsim.fast.pw(f ./ fmax, F(8))) .* exp(-pi_ * akappa * f);
end
y = F(y);
end
