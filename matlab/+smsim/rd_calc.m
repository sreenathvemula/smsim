function rd = rd_calc(acc, omega, damp, dt, d0, v0)
%RD_CALC  Peak relative displacement of an oscillator (single). Ports rd_calc.
%   rd = smsim.rd_calc(acc, omega, damp, dt, d0, v0). Same recurrence as smsim.rdrvaa, but the Fortran routine starts
%   from y = -d0, ydot = -v0 (rdrvaa uses +d0, +v0), so the two differ when d0 or v0 is not zero.
if nargin < 5, d0 = 0; end
if nargin < 6, v0 = 0; end
a = double(acc(:));
om = double(single(omega)); dp = double(single(damp)); dtd = double(single(dt));
omt = om * dtd;
d2 = 1.0 - dp * dp; if d2 < 0, d2 = NaN; else, d2 = sqrt(d2); end
bom = dp * om;
omd = om * d2;
om2 = om * om;
omdt = omd * dtd;
c1 = 1.0 / om2;
c2 = 2.0 * dp / (om2 * omt);
c3 = c1 + c2;
c4 = 1.0 / (om * omt);
ss = sin(omdt);
cc = cos(omdt);
bomt = dp * omt;
ee = exp(-bomt);
ss = ss * ee;
cc = cc * ee;
s1 = ss / omd;
s2 = s1 * bom;
s3 = s2 + cc;
a11 = s3; a12 = s1; a21 = -om2 * s1; a22 = cc - s2;
s4 = c4 * (1.0 - s3);
s5 = s1 * c4 + c2;
b11 = s3 * c3 - s5;
b12 = -c2 * s3 + s5 - c1;
b21 = -s1 + s4;
b22 = -s4;
rd = single(0); rdd = 0;
y = -double(single(d0));
ydot = -double(single(v0));
n1 = numel(a) - 1;
for i = 1:n1
    ai = a(i); aj = a(i + 1);
    y1 = a11 * y + a12 * ydot + b11 * ai + b12 * aj;
    ydot = a21 * y + a22 * ydot + b21 * ai + b22 * aj;
    y = y1;
    z = abs(y);
    if z > rdd, rd = single(z); rdd = double(rd); end
end
end
