function h = rv_hook(obj)
%RV_HOOK  Optional trace hook of the random-vibration integration (not a Fortran routine; off by default).
%   smsim.rv_hook(obj) installs obj (a handle object, or [] to remove it) and smsim.rv_hook() returns it. The hook
%   stands for the instrumented copy of the Fortran source that writes every integrand value and step. When set,
%   smsim.amom_rv calls obj.amom_begin(i, run, fup, eps_int) and obj.amom_end(i, result), smsim.derivs's caller in
%   amom_rv calls obj.deriv(f, a, val) once per integrand evaluation (a = the REAL spectrum A(f), val the
%   integrand), and smsim.odeint calls obj.step(hdid, hnext, x, y1) after each accepted step.
persistent current
if nargin > 0, current = obj; end
h = current;
end
