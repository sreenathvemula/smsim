function z = icmpmx(ug, dt_in, pr, w, d)
%ICMPMX  Peak SD, RV, AA of an oscillator of period pr (s), circular frequency w and damping d, with the acceleration
%   sampled finer than ug by a straight-line interpolation. Ports icmpmx (Youngs and Idriss), in double.
%   z = smsim.icmpmx(ug, dt_in, pr, w, d) returns [SD RV AA] (doubles). ug (cm/s^2) has kug + 1 samples at spacing dt_in
%   (s). Each interval is divided into ns sub-steps, with ns chosen so that the sub-step is at most pr/10. The loops
%   follow the Fortran statements.
ug = double(ug(:));
kug = numel(ug) - 1;
z = [0 0 0];
x1 = [0 0 0];
v = 1.0 - d * d; if v < 0, v = NaN; end
wd = sqrt(v) * w;
w2 = w * w;
w3 = w2 * w;
f2 = 1.0 / w2;
f3 = d * w;
f4 = 1.0 / wd;
f5 = f3 * f4;
f6 = 2.0 * f3;
ns = smsim.ifix(10.0 * dt_in / pr - double(single(0.01))) + 1;
dt = dt_in / double(single(ns));
for k = 1:kug
    f1 = 2.0 * d / w3 / dt;
    e = exp(-f3 * dt);
    g1 = e * sin(wd * dt);
    g2 = e * cos(wd * dt);
    h1 = wd * g2 - f3 * g1;
    h2 = wd * g1 + f3 * g2;
    dug = (ug(k + 1) - ug(k)) / double(single(ns));
    g = ug(k);
    z1 = f2 * dug;
    z3 = f1 * dug;
    z4 = z1 / dt;
    for is = 1:ns
        z2 = f2 * g;
        b = x1(1) + z2 - z3;
        a = f4 * x1(2) + f5 * b + f4 * z4;
        x21 = a * g1 + b * g2 + z3 - z2 - z1;
        x22 = a * h1 - b * h2 - z4;
        x23 = -f6 * x22 - w2 * x21;
        x2 = [x21 x22 x23];
        c = abs(x2);
        big = c > z;
        z(big) = c(big);
        x1 = x2;
        g = g + dug;
    end
end
end
