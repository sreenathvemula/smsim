function [y, x, hdid, hnext] = rkqs(derivs, y, dydx, x, htry, eps, yscal)
%RKQS  One Runge-Kutta step with error control. Returns [y_new, x_new, hdid, hnext] (single). Ports rkqs.
%   derivs(x, y) returns the single vector dy/dx. REAL arithmetic in the Fortran order, with powf of the C runtime for
%   errmax**PGROW and errmax**PSHRNK. A step size that underflows prints the Fortran message and stops.
F = @single;
safety = F(0.9); pgrow = F(-0.2); pshrnk = F(-0.25); errcon = F(1.89e-4);
y = F(y(:)'); dydx = F(dydx(:)'); yscal = F(yscal(:)'); x = F(x); eps = F(eps);
h = F(htry);
while true
    [ytemp, yerr] = smsim.rkck(derivs, y, dydx, x, h);
    errmax = F(0.0);
    v = abs(yerr ./ yscal);
    for i = 1:numel(v)
        if v(i) > errmax, errmax = v(i); end   % MAX(errmax, v) as gfortran compiles it: a NaN in v is ignored
    end
    errmax = errmax / eps;   % eps = 0 gives Infinity or NaN, as in Fortran
    if errmax > 1.0
        htemp = safety * h * smsim.powf(errmax, pshrnk);
        hn = abs(htemp);
        h01 = F(0.1) * abs(h);
        if hn > h01, m = hn; else, m = h01; end
        if h < 0 || (h == 0 && 1 / double(h) < 0), h = -m; else, h = m; end   % sign(m, h)
        if x + h == x
            smsim.error(' stepsize underflow in rkqs');
        end
    else
        if errmax > errcon
            hnext = safety * h * smsim.powf(errmax, pgrow);
        else
            hnext = F(5.0) * h;
        end
        hdid = h;
        x = x + h;
        y = ytemp;
        return
    end
end
end
