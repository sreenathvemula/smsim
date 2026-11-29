function s = midpnt(func, a, b, s, n)
%MIDPNT  n-th refinement of the extended midpoint rule for func on [a, b], in REAL arithmetic. Ports midpnt.
%   s = smsim.midpnt(func, a, b, s, n). func(x) takes a single scalar and returns a REAL; s is the estimate of the
%   previous level (ignored for n = 1). Returns a double that holds the single.
F = @single;
a = F(a); b = F(b); s = F(s);
if n == 1
    s = (b - a) * F(func(F(0.5) * (a + b)));
else
    it = 3 ^ (n - 2);
    tnm = F(it);
    del = (b - a) / (F(3.0) * tnm);
    ddel = del + del;
    x = a + F(0.5) * del;
    total = F(0.0);
    for j = 1:it
        total = total + F(func(x));
        x = x + ddel;
        total = total + F(func(x));
        x = x + del;
    end
    s = (s + (b - a) * total / tnm) / F(3.0);
end
s = double(s);
end
