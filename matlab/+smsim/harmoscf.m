function out = harmoscf(f, fosc, damp, idva)
%HARMOSCF  Displacement response of a damped oscillator to acceleration (idva 2) or displacement (idva 0).
%   Returns 0 for idva = 1. Ports harmoscf. Multiplying by the acceleration spectrum gives the oscillator
%   displacement spectrum. f scalar or array (Hz), double. Evaluated in double; where the single-precision value
%   is not a normal number (f*f overflows above 1.8e19 Hz, inf/inf is NaN) the single value is used.
c = smsim.constants();
f = double(f);
if idva == 0
    dum = (c.TWOPI * f) .^ 2 ./ c.TWOPI ^ 2;
elseif idva == 2
    dum = 1.0 ./ c.TWOPI ^ 2;
else
    dum = 0.0;
end
out64 = dum ./ sqrt((fosc * fosc - f .* f) .^ 2 + (2.0 * f * fosc * damp) .^ 2);
r = @single;
f32 = r(f); fo = r(fosc); dm = r(damp);
tp = r(c.TWOPI);
if idva == 0
    d32 = (tp * f32) .* (tp * f32) ./ (tp * tp);
elseif idva == 2
    d32 = r(1.0) ./ (tp * tp);
else
    d32 = r(0.0);
end
a = fo * fo - f32 .* f32;
b = ((r(2.0) * f32) * fo) * dm;
out32 = d32 ./ sqrt(a .* a + b .* b);
if isscalar(out32) && ~isscalar(f), out32 = repmat(out32, size(f)); end
if isscalar(out64) && ~isscalar(f), out64 = repmat(out64, size(f)); end
out = smsim.pick_real(out32, out64);
end
