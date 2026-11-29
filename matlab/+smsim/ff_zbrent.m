function b = ff_zbrent(func, x1, x2, tol)
%FF_ZBRENT  zbrent of ff_subprograms.for: the arithmetic of smsim.zbrent, other endings. Ports zbrent (ff_subprograms.for).
%   An unbracketed root writes ' root must be bracketed for zbrent; STOPPING EXECUTION' and stops (smsim:FortranStop:Runtime).
%   After 100 iterations it writes ' zbrent exceeding maximum iterations' and returns the current b (04/28/15 change).
F = @single;
ITMAX = 100;
EPS = F(3.0e-8);
a = F(x1); b = F(x2); tol = F(tol);
fa = F(func(a)); fb = F(func(b));
if (fa > 0 && fb > 0) || (fa < 0 && fb < 0)
    smsim.fstop(smsim.ld_line(' root must be bracketed for zbrent; STOPPING EXECUTION'), 'runtime');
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
        if v < u, mn = v; else, mn = u; end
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
fprintf('%s\n', smsim.ld_line(' zbrent exceeding maximum iterations'));
b = double(b);
end

function r = sign_of(a, b)
if b < 0 || (b == 0 && 1 / double(b) < 0), r = -abs(a); else, r = abs(a); end
end
