function m = amom_rv(i, run, fup, eps_int)
%AMOM_RV  Spectral moment of order i: 2 * integral from 0 to fup of A(f)^2 (2 pi f)^i df. Ports amom_rv.
%   m = smsim.amom_rv(i, run, fup, eps_int). run is the struct of smsim.setup_run with iaorins, idva, fosc and damp set.
%   smsim.odeint integrates in REAL arithmetic from 0 to fup with the starting step 0.1 and hmin = 0, as Fortran does.
%   Returns a double that holds the single. See smsim.rv_hook for the trace hook.
F = @single;
hook = smsim.rv_hook();
if smsim.Spect32.supported(run)
    spect = smsim.Spect32(run);
else
    spect = [];
end
if isempty(hook)
    d = @(x, yy) smsim.derivs(x, yy, run, i, spect);
else
    hook.amom_begin(i, run, fup, eps_int);
    d = @(x, yy) traced(hook, x, yy, run, i, spect);
end
y = smsim.odeint(d, 0.0, 0.0, fup, eps_int, 0.1, 0.0);
m = double(F(2.0) * y(1));
if ~isempty(hook), hook.amom_end(i, m); end
end

function val = traced(hook, x, yy, run, i, spect)
[val, a] = smsim.derivs(x, yy, run, i, spect);
hook.deriv(x, a, val);
end
