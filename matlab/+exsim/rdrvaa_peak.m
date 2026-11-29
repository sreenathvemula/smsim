function rd = rdrvaa_peak(acc, omega, damp, dt)
%RDRVAA_PEAK  Peak relative displacement of an oscillator for zero initial state (single). The rd of rdrvaa.
%   rd = exsim.rdrvaa_peak(acc, omega, damp, dt). The coefficients and the sample loop are those of rdrvaa in double
%   precision with IEEE arithmetic: the square root of a negative number is NaN (MATLAB's sqrt would give a complex
%   number), 0/0 is NaN and x/0 is Infinity, as in the compiled Fortran. A NaN state is never above the peak so far
%   and an Infinity is. rd is REAL in Fortran, so later tests compare with the rounded peak. smsim.rdrvaa gives the same
%   value for ordinary input. Used by exsim.computeresponse.
a = double(acc(:));
om = double(single(omega)); dp = double(single(damp)); dtd = double(single(dt));
arg = 1.0 - dp * dp;
if arg < 0, d2 = NaN; else, d2 = sqrt(arg); end
bom = dp * om;
omd = om * d2;
om2 = om * om;
c1 = 1.0 / om2;
omt = om * dtd;
omdt = omd * dtd;
c2 = 2.0 * dp / (om2 * omt);
c3 = c1 + c2;
c4 = 1.0 / (om * omt);
ee = exp(-(dp * omt));
ss = sin(omdt) * ee;
cc = cos(omdt) * ee;
s1 = ss / omd;
s2 = s1 * bom;
s3 = s2 + cc;
s4 = c4 * (1.0 - s3);
s5 = s1 * c4 + c2;
a11 = s3; a12 = s1; a21 = -om2 * s1; a22 = cc - s2;
b11 = s3 * c3 - s5; b12 = -c2 * s3 + s5 - c1; b21 = -s1 + s4; b22 = -s4;
y = 0; ydot = 0;
rd = single(0); rdd = 0;
for i = 1:numel(a) - 1
    ai = a(i); aj = a(i + 1);
    y1 = a11 * y + a12 * ydot + b11 * ai + b12 * aj;
    ydot = a21 * y + a22 * ydot + b21 * ai + b22 * aj;
    y = y1;
    z = abs(y);
    if z > rdd, rd = single(z); rdd = double(rd); end
end
end
