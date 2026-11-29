function psv = peak_psv(acc, dt, per, damp)
%PEAK_PSV  Pseudo-velocity omega * peak relative displacement (cm/s), nsims by nper, for periods per (s) and every column of acc.
%   psv = smsim.fast.peak_psv(acc, dt, per, damp), acc n by nsims (cm/s^2) at spacing dt. See smsim.fast.peak_rd.
omega = double(single(2 * pi) ./ single(per(:)).');   % single division, as gm_td: omega = twopi / per in REAL
psv = smsim.fast.peak_rd(acc, dt, omega, damp) .* omega;
end
