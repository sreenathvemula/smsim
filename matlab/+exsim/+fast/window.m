function w = window(i, nstart, nstop, ntaper)
%WINDOW  (fast, double precision) Cosine-tapered box window of unit height at the 1-based sample index i (scalar or array), single. Ports window.
%    0 outside nstart ... nstop, 1 from nstart + ntaper to nstop - ntaper, a half-cosine ramp in the two tapers. Differs
%    from smsim.wind_box only in pi (the literal 3.141593 here, 4 atan(1) there).
F = @double;
w = zeros(size(i), 'double');
inside = (i >= nstart) & (i <= nstop);
w(inside) = 1;
ramp = inside & ~((i >= nstart + ntaper) & (i <= nstop - ntaper));
if any(ramp(:))
    dum1 = F(nstop + nstart) / F(2);
    dum2 = F(nstop - nstart - ntaper) / F(2);
    arg = F(3.141593) * (abs(F(i(ramp)) - dum1) - dum2) / F(ntaper);
    w(ramp) = F(0.5) * (F(1) - sin(arg));
end
end
