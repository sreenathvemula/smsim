function pulse = pulse_series(n, papa_gama, papa_nu, papa_t0, amag, papa_peak, dt)
%PULSE_SERIES  (fast, double precision) The velocity-pulse acceleration series of MavroPapa on n samples (single column): its time-domain part.
%    Mavroeidis and Papageorgiou (2003) pulse of period Tp = 10**(-2.9 + 0.5 amag), frequency Fp = 1/Tp, zero outside
%    t0 -+ gama/(2 Fp). papa_nu enters the sine and cosine as in the Fortran, without conversion from degrees.
F = @double;
pi_ = smsim.f32_pi();
two = F(2);
gama = F(papa_gama); nu = F(papa_nu); t0 = F(papa_t0); peak = F(papa_peak); dt = F(dt);
tp = exsim.fast.pw(F(10), F(-2.9) + F(0.5) * F(amag));   % 10**(-2.9+0.5*aMag), REAL exponent
fp = F(1) / tp;
t = F((0:n - 1)') * dt;   % (i-1)*dt
pulse = zeros(n, 1, 'double');
inside = (t >= (t0 - gama / two / fp)) & (t <= (t0 + gama / two / fp));
tt = t(inside);
arg1 = two * pi_ * fp * (tt - t0);
c1 = peak * pi_ * fp / gama;
c2 = sin(arg1 / gama) .* cos(arg1 + nu);
c3 = gama * sin(arg1 + nu);
c4 = F(1) + cos(arg1 / gama);
pulse(inside) = F(c1 * (c2 + c3 .* c4));
end
