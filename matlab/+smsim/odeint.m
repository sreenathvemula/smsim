function [y, nok, nbad] = odeint(derivs, ystart, x1, x2, eps, h1, hmin)
%ODEINT  Integrate dy/dx = derivs(x, y) from x1 to x2 with adaptive Runge-Kutta steps. Ports odeint.
%   [y, nok, nbad] = smsim.odeint(derivs, ystart, x1, x2, eps, h1, hmin). derivs(x, y) returns the single vector dy/dx.
%   REAL arithmetic in the order of the Fortran statements (MAXSTP = 10000, TINY = 1e-30). A step size below hmin or
%   more than MAXSTP steps prints the Fortran message and stops. y is single. If the trace hook is set
%   (smsim.rv_hook) every accepted step is recorded.
F = @single;
maxstp = 10000; tiny = F(1.0e-30);
x1 = F(x1); x2 = F(x2); eps = F(eps); hmin = F(hmin);
x = x1;
h = abs(F(h1));
if x2 - x1 < 0, h = -h; end
nok = 0; nbad = 0;
y = F(ystart(:)');
hook = smsim.rv_hook();
for nstp = 1:maxstp
    dydx = F(derivs(x, y)); dydx = dydx(:)';
    yscal = abs(y) + abs(h * dydx) + tiny;
    if (x + h - x2) * (x + h - x1) > 0.0
        h = x2 - x;
    end
    [y, x, hdid, hnext] = smsim.rkqs(derivs, y, dydx, x, h, eps, yscal);
    if ~isempty(hook), hook.step(hdid, hnext, x, y(1)); end
    if hdid == h
        nok = nok + 1;
    else
        nbad = nbad + 1;
    end
    if (x - x2) * (x2 - x1) >= 0.0
        return
    end
    if abs(hnext) < hmin
        smsim.error(' stepsize smaller than minimum in odeint');
    end
    h = hnext;
end
smsim.error(' too many steps in odeint');
end
