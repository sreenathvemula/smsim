function d = durpath(rmod, p)
%DURPATH  Path duration (s) at point-source distance rmod (km). Ports durpath.
%   Constant dur(1) up to rdur(1), linear between knots, and dur(end) + (rmod - rdur(end))*slast beyond the last
%   knot. REAL arithmetic: a one-ulp difference in dursource + durpath can change ifix(tw/dt) by one sample.
%   Returns a double that holds the single; NaN for a NaN rmod.
F = @single;
rdur = p.rdur(:); dur = p.dur(:);
if isnan(rmod), d = NaN; return, end
rm = F(rmod);
if rm <= F(rdur(1)), d = double(F(dur(1))); return, end
if rm >= F(rdur(end)), d = double(F(dur(end)) + (rm - F(rdur(end))) * F(p.slast)); return, end
j = smsim.locate(rdur, rmod);
d = double(F(dur(j)) + (rm - F(rdur(j))) * (F(dur(j + 1)) - F(dur(j))) / (F(rdur(j + 1)) - F(rdur(j))));
end
