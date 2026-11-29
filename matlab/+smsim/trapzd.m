function s = trapzd(func, a, b, s, n)
%TRAPZD  n-th refinement of the extended trapezoidal rule for func on [a, b], in REAL arithmetic. Ports trapzd.
%   s = smsim.trapzd(func, a, b, s, n). func(x) takes a single scalar and returns a REAL; s is the estimate of the
%   previous level (ignored for n = 1). n = 1 is the two-point rule. Returns a double that holds the single.
F = @single;
a = F(a); b = F(b); s = F(s);
if n == 1
    s = F(0.5) * (b - a) * (F(func(a)) + F(func(b)));
else
    it = 2 ^ (n - 2);
    tnm = F(it);
    del = (b - a) / tnm;
    x = a + F(0.5) * del;
    total = F(0.0);
    for j = 1:it
        total = total + F(func(x));
        x = x + del;
    end
    s = F(0.5) * (s + (b - a) * total / tnm);
end
s = double(s);
end
