function [out, n] = mavropapa(total_wave, npts, papa_gama, papa_nu, papa_t0, amag, papa_peak, dt)
%MAVROPAPA  (fast, double precision) Add the Mavroeidis and Papageorgiou (2003) velocity pulse to total_wave(1:npts), single. Ports MavroPapa.
%    [out, n] = exsim.fast.mavropapa(total_wave, npts, gama, nu, t0, amag, peak, dt). The amplitude of the stochastic spectrum
%    is replaced by | |A_stochastic| - |A_pulse| |, its phase is kept, the result is transformed back and the pulse is
%    added. Returns the new series (padded to a power of two, n samples). Arrays are sized from the input, so the Fortran
%    limit of 70000 samples does not apply. The Fortran loop that makes the spectrum Hermitian also writes element
%    npts + 1, which is not used afterwards and is not kept. The peak of total_wave that Fortran computes at the start is
%    not used and is not computed.
F = @double;
pi_ = smsim.f32_pi();
n = npts;
pulse = exsim.fast.pulse_series(n, papa_gama, papa_nu, papa_t0, amag, papa_peak, dt);

[wave, n] = exsim.fast.padding(total_wave, n);
ctotal = exsim.fast.fork_fast(exsim.fast.makeitcomplex(wave, n), -1);

[pulse, n] = exsim.fast.padding(pulse, n);
cpulse = exsim.fast.fork_fast(exsim.fast.makeitcomplex(pulse, n), -1);

% keep the phase of the stochastic spectrum, amplitude ||A| - |A_pulse||
re = real(ctotal);
im = imag(ctotal);
ph = atan(im ./ re);
phase = ph;
m = ~(re >= 0);
phase(m) = ph(m) + pi_;
amp = abs(exsim.fast.cabs(ctotal) - exsim.fast.cabs(cpulse));
x = F(amp .* cos(phase));
y = F(amp .* sin(phase));
ctemp = complex(x, y);
% element n/2+1 times (1, 0), then the upper half is the conjugate of the lower half
half = floor(n / 2);
a = ctemp(half + 1);
ctemp(half + 1) = complex(real(a) * F(1) - imag(a) * F(0), real(a) * F(0) + imag(a) * F(1));
k = (1:half - 1)';
ctemp(n - k + 1) = conj(ctemp(k + 1));
ctemp(half + 1) = conj(ctemp(half + 1));
cres = exsim.fast.fork_fast(ctemp, 1);
out = F(real(cres) + pulse(1:n));
end
