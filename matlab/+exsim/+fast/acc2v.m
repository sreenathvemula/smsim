function [vel, acc] = acc2v(acc, dt, rmv_trnd)
%ACC2V  (fast, double precision) Velocity from acceleration, straight lines between samples, accumulated in double, as a single column. Ports acc2v.
%    [vel, acc] = exsim.fast.acc2v(acc, dt, rmv_trnd). vel(1) = 0. acc is returned with the straight line through its first and
%    last points removed if rmv_trnd (Fortran replaces it in place).
if nargin < 3, rmv_trnd = false; end
acc = double(acc(:));
if rmv_trnd, acc = smsim.rmvtrend(acc); end
ddt_2 = 0.5 * double(double(dt));
a = double(acc);
vel = zeros(numel(a), 1, 'double');
if numel(a) > 1
    vel(2:end) = double(cumsum((a(1:end-1) + a(2:end)) * ddt_2));
end
end
