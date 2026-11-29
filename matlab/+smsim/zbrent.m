function b = zbrent(func, x1, x2, tol)
%ZBRENT  Root of func between x1 and x2 by Brent's method (Numerical Recipes), REAL arithmetic. Ports zbrent
%   (reff_included_subprograms.for). func takes a single and returns a single or double. The result is a double that
%   holds a single. Fortran PAUSEs when the root is not bracketed and after 100 iterations (smsim.fpause, which
%   prints PAUSE and throws smsim:FortranStop:Runtime).
F = @single;
ITMAX = 100;
EPS = F(3.0e-8);
a = F(x1); b = F(x2); tol = F(tol);
fa = F(func(a)); fb = F(func(b));
if (fa > 0 && fb > 0) || (fa < 0 && fb < 0)
    smsim.fpause('root must be bracketed for zbrent');
end
c = b; fc = fb;
d = F(0); e = F(0);
for iter = 1:ITMAX
    if (fb > 0 && fc > 0) || (fb < 0 && fc < 0)
        c = a; fc = fa;
        d = b - a;
        e = d;
    end
    if abs(fc) < abs(fb)
        a = b; b = c; c = a;
        fa = fb; fb = fc; fc = fa;
    end
    tol1 = F(2.0) * EPS * abs(b) + F(0.5) * tol;
    xm = F(0.5) * (c - b);
    if abs(xm) <= tol1 || fb == 0
        b = double(b);
        return
    end
    if abs(e) >= tol1 && abs(fa) > abs(fb)
        s = fb / fa;
        if a == c
            p = F(2.0) * xm * s;
            q = F(1.0) - s;
        else
            q = fa / fc;
            r = fb / fc;
            p = s * (F(2.0) * xm * q * (q - r) - (b - a) * (r - F(1.0)));
            q = (q - F(1.0)) * (r - F(1.0)) * (s - F(1.0));
        end
        if p > 0, q = -q; end
        p = abs(p);
        u = F(3.0) * xm * q - abs(tol1 * q);
        v = abs(e * q);
        if v < u, mn = v; else, mn = u; end     % min(u, v) as Fortran
        if F(2.0) * p < mn
            e = d;
            d = p / q;
        else
            d = xm;
            e = d;
        end
    else
        d = xm;
        e = d;
    end
    a = b;
    fa = fb;
    if abs(d) > tol1
        b = b + d;
    else
        b = b + sign_of(tol1, xm);
    end
    fb = F(func(b));
end
smsim.fpause('zbrent exceeding maximum iterations');
end

function r = sign_of(a, b)
% Fortran sign(a, b): |a| with the sign of b (the sign bit, so -0 counts as negative).
if b < 0 || (b == 0 && 1 / double(b) < 0), r = -abs(a); else, r = abs(a); end
end
