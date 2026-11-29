function v = cubic(per)
%CUBIC  c0 + c1 x + c2 x^2 + c3 x^3 with x = log10(per/0.1), in REAL. Ports cubic. Returns a double.
F = @single;
per = F(per);
c0 = F(-0.21172); c1 = F(0.06619); c2 = F(-1.35085); c3 = F(0.79809);
x = smsim.log10f(per / F(0.1));
v = double(c0 + c1 * x + c2 * (x * x) + c3 * (x * x * x));
end
