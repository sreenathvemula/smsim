function [psa, a] = computeresponse(a, dt, dur, damp, nfreq, freq)
%COMPUTERESPONSE  (fast, double precision) Peak pseudo-acceleration (cm/s^2, single column) of damped oscillators at freq(1:nfreq) (Hz) for the series a. Ports computeResponse.
%    [psa, a] = exsim.fast.computeresponse(a, dt, dur, damp, nfreq, freq). damp is the percent of critical damping. The peak
%    relative displacement comes from exsim.rdrvaa_peak (the rd of rdrvaa, zero initial displacement and velocity, no straight-line
%    interpolation), and psa = sd*omega*omega. Side effect, as in Fortran: samples n + 1 ... ntime of a are set to zero, with
%    n = int(dur/dt) and ntime = int((dur + 5)/dt). The main program calls it with dur = (npts - 1) dt - 5, so the last 5
%    seconds of the series are zeroed (the FAS computed afterwards from the same array sees the zeros). The changed
%    series is the second output.
F = @double;
dt = F(dt); dur = F(dur); damp = F(damp);
pi_ = smsim.f32_pi();
damp_fraction = damp * F(0.01);
maxtim = dur + F(5);
n = smsim.ifix(single(dur) / single(dt));   % counts follow the single arithmetic of Fortran
ntime = smsim.ifix((single(dur) + single(5)) / single(dt));
a = F(a(:));
[i1, i2] = pyslice_(n, ntime, numel(a));   % Python slice a[n:ntime]: a negative index counts from the end
a(i1 + 1:i2) = 0;
psa = zeros(nfreq, 1, 'double');
acc = a(1:max(min(ntime, numel(a)), 0));
for k = 1:nfreq
    omega = F(2) * pi_ * F(freq(k));
    sd = exsim.fast.rdrvaa_peak(acc, omega, damp_fraction, dt);
    psa(k) = F(F(F(sd) * omega) * omega);
end
end

function [i1, i2] = pyslice_(n, m, len)
% Start and stop (0-based, stop exclusive) of the slice a[n:m] of an array of length len.
if n < 0, i1 = max(n + len, 0); else, i1 = min(n, len); end
if m < 0, i2 = max(m + len, 0); else, i2 = min(m, len); end
i2 = max(i2, i1);
end
