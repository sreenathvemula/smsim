function [y, dy] = polint(xa, ya, x)
%POLINT  Value y at x of the polynomial through (xa, ya) and its error estimate dy, in REAL arithmetic. Ports polint.
%   [y, dy] = smsim.polint(xa, ya, x). Neville's algorithm. A zero denominator prints the Fortran message and stops.
F = @single;
xa = F(xa(:)'); ya = F(ya(:)'); x = F(x);
n = numel(xa);
c = ya; d = ya;
ns = 1;
dif = abs(x - xa(1));
for i = 1:n
    dift = abs(x - xa(i));
    if dift < dif
        ns = i;
        dif = dift;
    end
end
y = ya(ns);
ns = ns - 1;
dy = F(0.0);
for m = 1:n - 1
    for i = 1:n - m
        ho = xa(i) - x;
        hp = xa(i + m) - x;
        w = c(i + 1) - d(i);
        den = ho - hp;
        if den == 0.0, smsim.error(' denominator = 0 in polint'); end
        den = w / den;
        d(i) = hp * den;
        c(i) = ho * den;
    end
    if 2 * ns < n - m
        dy = c(ns + 1);
    else
        dy = d(ns);
        ns = ns - 1;
    end
    y = y + dy;
end
y = double(y); dy = double(dy);
end
