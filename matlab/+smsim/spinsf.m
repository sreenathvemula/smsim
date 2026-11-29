function a = spinsf(f, pp, pg, s, hp, hg)
%SPINSF  Frequency response of the WWSSN short-period instrument, which the transducer inductance shapes.
%   f: frequency (Hz); pp, pg: free periods (s) of transducer and galvanometer; s: squared coupling factor;
%   hp, hg: damping. Circuit values are those of the WWSSN short-period instrument (r1 = 152.5, r2 = 170, r3 = 18
%   ohm, l = 6.8 henry). Ports spinsf (Burdick and Mellmann). REAL arithmetic; returns a double.
F = @single;
f = F(f); pp = F(pp); pg = F(pg); s = F(s); hp = F(hp); hg = F(hg);
r1 = F(152.5); r2 = F(170.0); r3 = F(18.0); ell = F(6.8);
twopi = F(6.28318531);
fn1 = twopi / pp;
fn2 = twopi / pg;
fk1 = hp * fn1;
fk2 = hg * fn2;
w = twopi * f;
w2 = w * w;
q2 = r1 * r2 + r2 * r3 + r3 * r1;
u = ell * (r2 + r3) * w / q2;
fa = F(1.0) / sqrt(F(1.0) + u * u);
fa2 = fa * fa;
fa4 = fa2 * fa2;
cplr2 = s * fa4 * (F(1.0) - u * u);
cpli2 = s * fa4 * F(2.0) * u;
es = fk1 * fa2;
eg = fk2 * fa2 * (F(1.0) + (ell * w * u) / (r1 + r3));
ws2 = fn1 * fn1 + F(2.0) * fk1 * w * u * fa2;
wg2 = fn2 * fn2 + F(2.0) * fk2 * w * fa2 * w * ell * (r3 * r3) / (q2 * (r1 + r3));
aim = (ws2 - w2) * (wg2 - w2) + (cplr2 - F(4.0) * es * eg) * w2;
are = F(2.0) * es * w * (wg2 - w2) + F(2.0) * eg * w * (ws2 - w2) - cpli2 * w2;
a = double((w * w * w) * fa / sqrt(are * are + aim * aim));
end
