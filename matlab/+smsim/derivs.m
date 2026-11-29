function [dydf, a] = derivs(freq, y, run, imom, spect) %#ok<INUSL>
%DERIVS  Integrand of the moment of order imom at frequency freq: A^2 * w^imom. Ports derivs.
%   [dydf, a] = smsim.derivs(freq, y, run, imom, spect). REAL arithmetic in the order of the Fortran statements
%   (smsim.Spect32 for the spectrum A, a*a*w**imom with w**imom as libgcc's __powisf2). spect is a smsim.Spect32 for
%   run (built if not given). dydf is the single value (a 1-element vector, as odeint wants), a the single spectrum
%   A(f). A run with an option that stops the Fortran program (numsource, itype_hcfilt or i_gsprd_option out of range)
%   takes smsim.spect_amp, which raises the stop; then the products are in double limited to the REAL range.
F = @single;
c = smsim.constants();
if nargin < 5 || isempty(spect)
    if ~smsim.Spect32.supported(run)
        f = 0.001;
        if freq ~= 0.0, f = double(freq); end
        a = smsim.spect_amp(f, run);
        w = c.TWOPI * f;
        aa = smsim.real_range(a * a);
        if imom == 0, dydf = aa; else, dydf = smsim.real_range(aa * w ^ imom); end
        dydf = F(dydf); a = F(a);
        return
    end
    spect = smsim.Spect32(run);
end
if freq == 0.0, f = F(0.001); else, f = F(freq); end
w = F(c.TWOPI) * f;
a = spect.eval(f);
if imom == 0
    dydf = a * a;
else
    dydf = a * a * smsim.rv_powi(w, imom);
end
dydf = F(dydf);
end
