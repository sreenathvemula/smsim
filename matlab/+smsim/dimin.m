function out = dimin(f, p, amag, rmod, rrup)
%DIMIN  Diminution of high frequencies: exp(-pi*(kappa + akappaq)*f), divided by sqrt(1 + (f/fm)^8) if fm /= 0.
%   akappaq = rmod/(c_q*Q(f)), or rrup/(c_q*Q(f)) when p.fr1 == -1 (Stafford). Ports dimin. f scalar or array (Hz).
%   Evaluated in double. Where the exponent is large (|arg| >= 30, a value below 1e-13) the rounding of the REAL
%   exponent (6e-8 of its size) matters for the result, so the REAL value is used there (as in the Python port).
%   The REAL-exact value used inside spect_amp is smsim.Spect32.
f = double(f);
c = smsim.constants();
if p.fr1 == -1.0, dist = rrup; else, dist = rmod; end
qv = smsim.q(f, p, amag);
akappaq = dist ./ (p.c_q * qv);
out = exp(-c.PI * (smsim.kappa_f(amag, p) + akappaq) .* f);
if p.fm ~= 0.0
    out = out ./ sqrt(1.0 + rpow(f / p.fm, 8.0));
end
r = @single;
f32 = r(f);
akq32 = r(dist) ./ (r(p.c_q) * r(qv));
kap32 = r(p.akappa) + r(p.dkappadmag) * (r(amag) - r(p.amagkref));
arg32 = (-r(c.PI)) * (kap32 + akq32) .* f32;
out32 = r(exp(double(arg32)));
if p.fm ~= 0.0
    out32 = out32 ./ sqrt(r(1.0) + r(rpow(double(f32 ./ r(p.fm)), 8.0)));
end
out = smsim.choose32(out32, out, abs(arg32) >= 30.0);
end
