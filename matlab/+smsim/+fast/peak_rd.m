function rd = peak_rd(acc, dt, omega, damp)
%PEAK_RD  Peak relative displacement (cm) of oscillators with angular frequencies omega for every column of acc (double).
%   rd = smsim.fast.peak_rd(acc, dt, omega, damp) with acc (n by nsims) in cm/s^2 at spacing dt (s), omega (rad/s, vector of
%   nper values) and damp the fractional damping. rd is nsims by nper. The oscillator starts at rest and the peak is taken
%   over the states after samples 1 ... n - 1, as smsim.rdrvaa does (Nigam and Jennings 1969: the acceleration is a straight
%   line between samples, so the state at sample k + 1 follows from the state at k by a 2 by 2 matrix A and terms in
%   acc(k) and acc(k + 1)).
%   The recurrence is a linear filter. With tr = trace(A) and dt = det(A) it is the transfer function
%   (b12 + c1 z^-1 + c0 z^-2) / (1 - tr z^-1 + det z^-2) on the whole record, minus the free response of the initial state
%   B2 acc(1) that the filter form carries (the filter has not started at rest at sample 1, the oscillator has).
%   MATLAB's filter applies it to all columns at once, so the loop is over the periods only.
%   omega, damp and dt are rounded to single first, as smsim.rdrvaa does: the peak of a lightly damped oscillator depends on
%   the frequency at the 1e-7 level.
%   Oscillators for which the filter form is not accurate or not defined (omega dt < 1e-4, damp outside 0 ... 1, non-finite
%   coefficients) are run by smsim.rdrvaa, which also gives its result for damping of 1 and above (the NaN states are
%   ignored, the peak is 0). Port of smsim.fast.td.peak_rd (Python, numba loop) with filter instead of the compiled loop.
% the Fortran oscillator parameters are REAL (rdrvaa rounds omega, damp and dt to single)
omega = double(single(omega(:))).';
damp = double(single(damp));
dt = double(single(dt));
nper = numel(omega);
nsims = size(acc, 2);
rd = zeros(nsims, nper);
for j = 1:nper
    c = coefficients(omega(j), damp, dt);
    ok = all(isfinite(c)) && damp >= 0 && damp < 1 && omega(j) * dt >= 1e-4 && omega(j) > 0;
    if ok
        a11 = c(1); a12 = c(2); a21 = c(3); a22 = c(4); b11 = c(5); b12 = c(6); b21 = c(7); b22 = c(8);
        tr = a11 + a22;
        dtm = a11 * a22 - a12 * a21;
        num = [b12, b11 - a22 * b12 + a12 * b22, -a22 * b11 + a12 * b21];
        den = [1, -tr, dtm];
        o = filter(num, den, acc, [], 1);
        g0 = b12; g1 = a11 * b12 + a12 * b22;
        imp = zeros(size(acc, 1), 1); imp(1) = 1;
        g = filter([g0, g1 - tr * g0], den, imp);
        y = o - g * acc(1, :);
        rd(:, j) = max(abs(y(2:end, :)), [], 1).';
    else
        for i = 1:nsims
            rd(i, j) = double(smsim.rdrvaa(acc(:, i), omega(j), damp, dt, 0, 0));
        end
    end
end
end

function c = coefficients(omega, damp, dt)
% a11 a12 a21 a22 b11 b12 b21 b22 of smsim.rdrvaa in double (the same expressions)
d2 = sqrt(1.0 - damp * damp);
if ~isreal(d2), d2 = NaN; end
bom = damp * omega;
omd = omega * d2;
om2 = omega * omega;
c1 = 1.0 / om2;
omt = omega * dt;
omdt = omd * dt;
c2 = 2.0 * damp / (om2 * omt);
c3 = c1 + c2;
c4 = 1.0 / (omega * omt);
ee = exp(-damp * omt);
ss = sin(omdt) * ee;
cc = cos(omdt) * ee;
s1 = ss / omd;
s2 = s1 * bom;
s3 = s2 + cc;
s4 = c4 * (1.0 - s3);
s5 = s1 * c4 + c2;
c = [s3, s1, -om2 * s1, cc - s2, s3 * c3 - s5, -c2 * s3 + s5 - c1, -s1 + s4, -s4];
end
