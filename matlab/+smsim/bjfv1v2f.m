function v = bjfv1v2f(per, v1, v2)
%BJFV1V2F  Factor that converts response spectra for Vs30 = v1 to Vs30 = v2 (PRV(v2)/PRV(v1)). Ports BJFV1V2F.
%   Boore, Joyner and Fumal. The value for per = 0.1 s holds for shorter periods and the value for 2 s for longer
%   ones; per = 0 (PGA) has its own coefficient. v1 or v2 equal to 0 gives 1. REAL arithmetic; returns a double.
F = @single;
per = F(per); v1 = F(v1); v2 = F(v2);
if v1 == 0 || v2 == 0, v = 1; return, end
velfact = smsim.log10f(v2 / v1);
if per < F(0.1)
    if per == 0
        ex = velfact * F(-0.371);
    else
        ex = velfact * F(smsim.cubic(0.1));
    end
elseif per > F(2)
    ex = velfact * F(smsim.cubic(2.0));
else
    ex = velfact * F(smsim.cubic(per));
end
v = double(smsim.powf(F(10), ex));
end
