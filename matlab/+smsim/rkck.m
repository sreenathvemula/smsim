function [yout, yerr] = rkck(derivs, y, dydx, x, h)
%RKCK  One Cash-Karp Runge-Kutta step of size h from x. Returns [yout, yerr] (single). Ports rkck.
%   derivs(x, y) returns the single vector dy/dx. REAL arithmetic in the order of the Fortran statements, with the
%   Parameter constants folded in REAL as the compiler does, so the result equals the Fortran value bit for bit when
%   derivs does.
F = @single;
a2 = F(0.2); a3 = F(0.3); a4 = F(0.6); a5 = F(1.0); a6 = F(0.875);
b21 = F(0.2);
b31 = F(3.0) / F(40.0); b32 = F(9.0) / F(40.0);
b41 = F(0.3); b42 = F(-0.9); b43 = F(1.2);
b51 = F(-11.0) / F(54.0); b52 = F(2.5); b53 = F(-70.0) / F(27.0); b54 = F(35.0) / F(27.0);
b61 = F(1631.0) / F(55296.0); b62 = F(175.0) / F(512.0); b63 = F(575.0) / F(13824.0);
b64 = F(44275.0) / F(110592.0); b65 = F(253.0) / F(4096.0);
c1 = F(37.0) / F(378.0); c3 = F(250.0) / F(621.0); c4 = F(125.0) / F(594.0); c6 = F(512.0) / F(1771.0);
dc1 = c1 - F(2825.0) / F(27648.0);
dc3 = c3 - F(18575.0) / F(48384.0);
dc4 = c4 - F(13525.0) / F(55296.0);
dc5 = F(-277.0) / F(14336.0);
dc6 = c6 - F(0.25);
y = F(y(:)'); dydx = F(dydx(:)'); x = F(x); h = F(h);
ytemp = y + b21 * h * dydx;
ak2 = F(derivs(x + a2 * h, ytemp)); ak2 = ak2(:)';
ytemp = y + h * (b31 * dydx + b32 * ak2);
ak3 = F(derivs(x + a3 * h, ytemp)); ak3 = ak3(:)';
ytemp = y + h * (b41 * dydx + b42 * ak2 + b43 * ak3);
ak4 = F(derivs(x + a4 * h, ytemp)); ak4 = ak4(:)';
ytemp = y + h * (b51 * dydx + b52 * ak2 + b53 * ak3 + b54 * ak4);
ak5 = F(derivs(x + a5 * h, ytemp)); ak5 = ak5(:)';
ytemp = y + h * (b61 * dydx + b62 * ak2 + b63 * ak3 + b64 * ak4 + b65 * ak5);
ak6 = F(derivs(x + a6 * h, ytemp)); ak6 = ak6(:)';
yout = y + h * (c1 * dydx + c3 * ak3 + c4 * ak4 + c6 * ak6);
yerr = h * (dc1 * dydx + dc3 * ak3 + dc4 * ak4 + dc5 * ak5 + dc6 * ak6);
end
