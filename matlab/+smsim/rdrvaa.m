function [rd, rv, aa] = rdrvaa(acc, omega, damp, dt, d0, v0)
%RDRVAA  Peak relative displacement, relative velocity and absolute acceleration of an oscillator (single). Ports rdrvaa.
%   [rd, rv, aa] = smsim.rdrvaa(acc, omega, damp, dt, d0, v0) with acc in cm/s^2 sampled at dt (s), omega = 2*pi/period
%   (rad/s), damp the fractional damping, d0 and v0 the initial displacement and velocity (default 0). Nigam and Jennings
%   (1969): in each interval the acceleration is a straight line, so the state at sample i + 1 follows from the state at
%   i by a 2 x 2 matrix plus terms in acc(i) and acc(i + 1). The loop is in double, in the order of the Fortran statements.
%   The peak is taken over the states after samples 1 ... n - 1 (not the initial state). NaN values are ignored.
if nargin < 5, d0 = 0; end
if nargin < 6, v0 = 0; end
a = double(acc(:));
c = coeffs(omega, damp, dt);
[rd, rv, aa] = run_loop(a, c, double(single(d0)), double(single(v0)));
end

function c = coeffs(omega, damp, dt)
om = double(single(omega)); dp = double(single(damp)); dtd = double(single(dt));
d2 = realsqrt_nan(1.0 - dp * dp);
bom = dp * om;
omd = om * d2;
om2 = om * om;
c1 = 1.0 / om2;
omt = om * dtd;
omdt = omd * dtd;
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
s4 = c4 * (1.0 - s3);
s5 = s1 * c4 + c2;
c = [s3, s1, -om2 * s1, cc - s2, s3 * c3 - s5, -c2 * s3 + s5 - c1, -s1 + s4, -s4, om2, 2.0 * bom];
end

function [rd, rv, aa] = run_loop(a, c, y, ydot)
a11 = c(1); a12 = c(2); a21 = c(3); a22 = c(4); b11 = c(5); b12 = c(6); b21 = c(7); b22 = c(8); om2 = c(9); d3 = c(10);
rd = single(0); rv = single(0); aa = single(0);
rdd = 0; rvd = 0; aad = 0;
n1 = numel(a) - 1;
for i = 1:n1
    ai = a(i); aj = a(i + 1);
    y1 = a11 * y + a12 * ydot + b11 * ai + b12 * aj;
    ydot = a21 * y + a22 * ydot + b21 * ai + b22 * aj;
    y = y1;
    z = abs(y);
    if z > rdd, rd = single(z); rdd = double(rd); end
    z1 = abs(ydot);
    if z1 > rvd, rv = single(z1); rvd = double(rv); end
    ra = -d3 * ydot - om2 * y1;
    z2 = abs(ra);
    if z2 > aad, aa = single(z2); aad = double(aa); end
end
end

function y = realsqrt_nan(x)
% sqrt that gives NaN, not a complex number, for x < 0 (as Fortran)
if x < 0, y = NaN; else, y = sqrt(x); end
end
